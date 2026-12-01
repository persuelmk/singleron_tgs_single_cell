#!/usr/bin/env python3
"""Chunk-parallel Stage1: pigz stream → FASTQ chunks → workers → merge.

Pipeline (matches production intent):
  pigz -dc input.fastq.gz
        ↓  one streaming decompress
  cut on complete 4-line FASTQ records
        ↓  default 20k reads / chunk (plain .fq, no re-gzip)
  as each chunk closes → submit worker immediately (overlap split∥run)
  8–16 concurrent chunk workers (each runs tgs_barcode_stage1)
        ↓  inside worker: window→full | edlib seed | local C-SW | barcode match
  independent part outputs
        ↓
  merge by chunk index (skip duplicate TSV headers; never binary-concat .tsv.gz)

Subcommands: split | run | merge | all

Example:
  python -m singleron_tgs_single_cell.stage1_chunks all \\
    --tgs in.fq.gz --barcodes wl.txt --config cfg.json \\
    --work-dir /tmp/stage1_chunks --output-prefix /tmp/stage1_merged \\
    --chunk-reads 20000 --jobs 16 --limit 0
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import Future, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Callable

RESUME_SCHEMA = 1


def _which(*names: str) -> str | None:
  for name in names:
    path = shutil.which(name)
    if path:
      return path
  return None


def _file_identity(path: str | Path) -> dict:
  p = Path(path)
  if not p.is_file():
    return {"path": str(p), "missing": True}
  st = p.stat()
  return {
    "path": str(p.resolve()),
    "size": st.st_size,
    "mtime_ns": st.st_mtime_ns,
  }


def _code_identity() -> dict:
  here = Path(__file__).resolve().parent
  files = [
    Path(__file__),
    here / "tgs_barcode_stage1.py",
    here / "sw_backend.py",
    here / "_sw_linear.c",
    here / "fastq_io.py",
  ]
  return {f.name: _file_identity(f) for f in files}


def _sha256_payload(payload: dict) -> str:
  return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()


def _split_signature(args: argparse.Namespace) -> str:
  return _sha256_payload(
    {
      "resume_schema": RESUME_SCHEMA,
      "phase": "split",
      "tgs": _file_identity(args.tgs),
      "chunk_reads": max(1, int(args.chunk_reads)),
      "limit": int(args.limit) if args.limit and args.limit > 0 else 0,
      "chunk_format": str(getattr(args, "chunk_format", "plain")).lower(),
      "gzip_level": int(args.gzip_level),
      "code": _code_identity(),
    }
  )


def _run_signature(args: argparse.Namespace, manifest: dict) -> str:
  return _sha256_payload(
    {
      "resume_schema": RESUME_SCHEMA,
      "phase": "run",
      "manifest_signature": manifest.get("signature"),
      "manifest_n_chunks": manifest.get("n_chunks"),
      "manifest_n_reads": manifest.get("n_reads"),
      "barcodes": _file_identity(args.barcodes),
      "config": _file_identity(args.config),
      "params": {
        "search_mode": args.search_mode,
        "window": int(args.window),
        "linker_method": args.linker_method,
        "seed_local_pad": int(args.seed_local_pad),
        "sw_impl": args.sw_impl,
        "seed_impl": args.seed_impl,
        "worker_processes": int(args.worker_processes),
        "chunksize": int(args.chunksize),
        "emit_downstream": bool(args.emit_downstream),
        "gzip_level": int(args.gzip_level),
        "sample_name": args.sample_name,
      },
      "code": _code_identity(),
    }
  )


def _open_chunk_write(path: Path, *, compress: bool, compresslevel: int = 1):
  """Write a FASTQ chunk as plain text or gzip."""
  if not compress:
    return open(path, "w", encoding="utf-8", buffering=1024 * 1024)
  try:
    from .gzip_io import open_gzip_text

    return open_gzip_text(str(path), "wt", compresslevel=compresslevel)
  except Exception:
    import gzip

    return gzip.open(path, "wt", compresslevel=compresslevel, encoding="utf-8")


def _decompress_cmd(path: str) -> list[str]:
  """Prefer pigz for decompress of the source FASTQ."""
  pigz = _which("pigz")
  if pigz:
    # Note: pigz rejects -p 0; omit -p to use default (#CPUs).
    return [pigz, "-dc", path]
  return ["gzip", "-dc", path]


def _required_part_paths(part_dir: Path, idx: int, *, emit_downstream: bool) -> list[Path]:
  pref = part_dir / f"chunk_{idx:05d}"
  required = [
    Path(str(pref) + ".done"),
    Path(str(pref) + ".unique_best.tsv"),
    Path(str(pref) + ".tsv.gz"),
    Path(str(pref) + ".summary.json"),
  ]
  if emit_downstream:
    required.extend(
      [
        Path(str(pref) + ".barcode_tags.tsv"),
        Path(str(pref) + ".trim.tsv"),
        Path(str(pref) + ".trimmed.fq.gz"),
      ]
    )
  return required


def _can_reuse_split(args: argparse.Namespace) -> bool:
  """True when --resume and a complete matching manifest already exists."""
  if not args.resume:
    return False
  manifest_path = Path(args.work_dir) / "manifest.json"
  if not manifest_path.is_file():
    return False
  old = json.loads(manifest_path.read_text(encoding="utf-8"))
  if old.get("signature") != _split_signature(args):
    return False
  missing = [c["path"] for c in old.get("chunks", []) if not Path(c["path"]).is_file()]
  return not missing


def _clear_chunk_files(chunk_dir: Path) -> None:
  for old in chunk_dir.glob("chunk_*.fq"):
    old.unlink()
  for old in chunk_dir.glob("chunk_*.fq.gz"):
    old.unlink()


def _stream_split(
  args: argparse.Namespace,
  *,
  on_chunk: Callable[[dict], None] | None = None,
  clear_existing: bool = True,
) -> dict:
  """Stream-decompress TGS FASTQ into chunks; optionally notify as each chunk closes.

  Returns the manifest dict (also written to work-dir/manifest.json).
  """
  work = Path(args.work_dir)
  chunk_dir = work / "chunks"
  chunk_dir.mkdir(parents=True, exist_ok=True)
  manifest_path = work / "manifest.json"
  signature = _split_signature(args)

  chunk_reads = max(1, int(args.chunk_reads))
  limit = int(args.limit) if args.limit and args.limit > 0 else 0
  compresslevel = int(args.gzip_level)
  compress = str(getattr(args, "chunk_format", "plain")).lower() in ("gz", "gzip")
  suffix = ".fq.gz" if compress else ".fq"

  if clear_existing:
    _clear_chunk_files(chunk_dir)

  decomp = _decompress_cmd(args.tgs)
  print(f"[split] decompress: {' '.join(decomp)}", flush=True)
  proc = subprocess.Popen(
    decomp,
    stdout=subprocess.PIPE,
    stderr=subprocess.PIPE,
    text=True,
    bufsize=1024 * 1024,
  )
  assert proc.stdout is not None

  chunks: list[dict] = []
  chunk_idx = 0
  reads_in_chunk = 0
  total_reads = 0
  out_handle = None
  out_path: Path | None = None
  t0 = time.time()
  incomplete_record = False
  hit_limit = False

  def open_chunk(i: int):
    nonlocal out_handle, out_path, reads_in_chunk
    if out_handle is not None:
      out_handle.close()
    out_path = chunk_dir / f"chunk_{i:05d}{suffix}"
    out_handle = _open_chunk_write(out_path, compress=compress, compresslevel=compresslevel)
    reads_in_chunk = 0

  def close_chunk():
    nonlocal out_handle, chunk_idx, reads_in_chunk
    if out_handle is None or out_path is None:
      return
    out_handle.close()
    out_handle = None
    if reads_in_chunk <= 0:
      try:
        out_path.unlink(missing_ok=True)
      except TypeError:
        if out_path.exists():
          out_path.unlink()
      return
    chunk = {
      "index": chunk_idx,
      "path": str(out_path),
      "n_reads": reads_in_chunk,
    }
    chunks.append(chunk)
    print(f"[split] wrote {out_path.name} reads={reads_in_chunk}", flush=True)
    if on_chunk is not None:
      on_chunk(chunk)
    chunk_idx += 1

  try:
    while True:
      header = proc.stdout.readline()
      if not header:
        break
      seq = proc.stdout.readline()
      plus = proc.stdout.readline()
      qual = proc.stdout.readline()
      if not seq or not plus or not qual:
        incomplete_record = True
        break
      if out_handle is None or reads_in_chunk >= chunk_reads:
        if out_handle is not None:
          close_chunk()
        open_chunk(chunk_idx)
      assert out_handle is not None
      out_handle.write(header)
      out_handle.write(seq)
      out_handle.write(plus)
      out_handle.write(qual)
      reads_in_chunk += 1
      total_reads += 1
      if limit and total_reads >= limit:
        hit_limit = True
        break
    close_chunk()
  finally:
    if out_handle is not None:
      out_handle.close()
    try:
      if proc.stdout is not None:
        proc.stdout.close()
    except Exception:
      pass
    err = ""
    if hit_limit:
      # Early --limit: stop pigz BEFORE draining stderr (stderr.read() would block
      # forever while pigz keeps decompressing the rest of a huge FASTQ).
      if proc.poll() is None:
        proc.kill()
      try:
        proc.wait(timeout=30)
      except Exception:
        pass
      try:
        if proc.stderr is not None:
          err = proc.stderr.read() or ""
          proc.stderr.close()
      except Exception:
        pass
      rc = proc.poll()
    else:
      # Natural EOF: require clean decompress exit (truncated gzip → nonzero).
      try:
        rc = proc.wait(timeout=120)
      except Exception:
        if proc.poll() is None:
          proc.kill()
        proc.wait()
        rc = proc.poll()
      try:
        if proc.stderr is not None:
          err = proc.stderr.read() or ""
          proc.stderr.close()
      except Exception:
        pass

    if incomplete_record:
      raise SystemExit(
        f"[split] truncated FASTQ mid-record after {total_reads} complete reads "
        f"from {args.tgs} (decompress rc={rc}; stderr={err[:500]!r})"
      )
    if total_reads == 0:
      raise SystemExit(
        f"[split] no reads decoded from {args.tgs} "
        f"(decompress rc={rc}; stderr={err[:500]!r})"
      )
    if not hit_limit and rc not in (0,):
      raise SystemExit(
        f"[split] decompress ended with rc={rc} after {total_reads} reads "
        f"(possible truncated gzip). stderr={err[:500]!r}"
      )

  manifest = {
    "resume_schema": RESUME_SCHEMA,
    "signature": signature,
    "tgs": args.tgs,
    "tgs_identity": _file_identity(args.tgs),
    "chunk_reads": chunk_reads,
    "chunk_format": "gz" if compress else "plain",
    "limit": limit or None,
    "n_chunks": len(chunks),
    "n_reads": total_reads,
    "chunks": chunks,
    "decompress_cmd": decomp,
    "runtime_seconds": round(time.time() - t0, 3),
    "code": _code_identity(),
  }
  manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
  print(
    f"[split] done chunks={len(chunks)} reads={total_reads} "
    f"format={'gz' if compress else 'plain'} in {manifest['runtime_seconds']}s → {manifest_path}",
    flush=True,
  )
  return manifest


def cmd_split(args: argparse.Namespace) -> int:
  work = Path(args.work_dir)
  work.mkdir(parents=True, exist_ok=True)
  if _can_reuse_split(args):
    print(f"[split] resume: reuse {work / 'manifest.json'}", flush=True)
    return 0
  if args.resume and (work / "manifest.json").is_file():
    raise SystemExit(
      "[split] --resume refused: existing manifest signature does not match "
      "current tgs/inputs/chunk_reads/limit/chunk_format/code, or chunk files missing. "
      "Delete work-dir or rerun without --resume."
    )
  _stream_split(args, clear_existing=True)
  return 0


def _stage1_cmd(args: argparse.Namespace, chunk: dict, out_prefix: Path) -> list[str]:
  cmd = [
    sys.executable,
    "-m",
    "singleron_tgs_single_cell.tgs_barcode_stage1",
    "--tgs",
    chunk["path"],
    "--barcodes",
    args.barcodes,
    "--config",
    args.config,
    "--output-prefix",
    str(out_prefix),
    "--sample-name",
    f"{args.sample_name}_c{chunk['index']:05d}",
    "--limit",
    "0",
    "--search-mode",
    args.search_mode,
    "--window",
    str(args.window),
    "--linker-method",
    args.linker_method,
    "--seed-local-pad",
    str(args.seed_local_pad),
    "--sw-impl",
    args.sw_impl,
    "--seed-impl",
    args.seed_impl,
    # Parallelism is across chunks; keep 1 process inside each worker by default.
    "--processes",
    str(max(1, int(args.worker_processes))),
    "--chunksize",
    str(args.chunksize),
    "--gzip-level",
    str(args.gzip_level),
  ]
  if args.no_progress:
    cmd.append("--no-progress")
  if args.emit_downstream:
    cmd.append("--emit-downstream")
  return cmd


def _write_run_signature(args: argparse.Namespace, manifest: dict, work: Path) -> Path:
  signature = _run_signature(args, manifest)
  sig_path = work / "run_signature.json"
  sig_path.write_text(
    json.dumps(
      {
        "resume_schema": RESUME_SCHEMA,
        "signature": signature,
        "emit_downstream": bool(args.emit_downstream),
        "barcodes": _file_identity(args.barcodes),
        "config": _file_identity(args.config),
        "code": _code_identity(),
      },
      indent=2,
    ),
    encoding="utf-8",
  )
  return sig_path


def _check_run_resume(args: argparse.Namespace, manifest: dict, work: Path, part_dir: Path) -> None:
  signature = _run_signature(args, manifest)
  sig_path = work / "run_signature.json"
  if args.resume and sig_path.is_file():
    old_sig = json.loads(sig_path.read_text(encoding="utf-8"))
    if old_sig.get("signature") != signature:
      raise SystemExit(
        "[run] --resume refused: run_signature does not match current "
        "barcodes/config/params/code/manifest. Delete parts/ or rerun without --resume."
      )
  elif args.resume and any(part_dir.glob("chunk_*.done")):
    raise SystemExit(
      "[run] --resume refused: found chunk *.done marks but no run_signature.json "
      "(cannot verify inputs/params/code). Delete parts/ or rerun without --resume."
    )


def _run_one_chunk(args: argparse.Namespace, chunk: dict, part_dir: Path) -> tuple[int, str, float]:
  idx = int(chunk["index"])
  out_prefix = part_dir / f"chunk_{idx:05d}"
  required = _required_part_paths(part_dir, idx, emit_downstream=bool(args.emit_downstream))
  if args.resume and all(p.is_file() for p in required):
    return idx, "skip", 0.0
  done_mark = Path(str(out_prefix) + ".done")
  if done_mark.is_file() and not all(p.is_file() for p in required):
    done_mark.unlink()
  n_reads = int(chunk.get("n_reads") or 0)
  print(f"[run] chunk_{idx:05d} start reads={n_reads}", flush=True)
  t0 = time.time()
  cmd = _stage1_cmd(args, chunk, out_prefix)
  log_path = part_dir / f"chunk_{idx:05d}.log"
  env = os.environ.copy()
  root_src = str(Path(__file__).resolve().parents[1])
  env["PYTHONPATH"] = root_src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
  with open(log_path, "w", encoding="utf-8") as log:
    log.write("CMD " + " ".join(cmd) + "\n")
    log.flush()
    rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
  if rc != 0:
    raise RuntimeError(f"chunk {idx:05d} failed rc={rc}; see {log_path}")
  missing = [
    str(p)
    for p in required
    if (not p.name.endswith(".done")) and (not p.is_file())
  ]
  if missing:
    raise RuntimeError(f"chunk {idx:05d} missing outputs after success: {missing}")
  done_mark.write_text("ok\n", encoding="utf-8")
  return idx, "ok", time.time() - t0


def _drain_futures(futs: dict, errors: list[str]) -> None:
  for fut in as_completed(list(futs.keys())):
    try:
      idx, status, dt = fut.result()
      print(f"[run] chunk_{idx:05d} {status} {dt:.1f}s", flush=True)
    except Exception as exc:
      errors.append(str(exc))
      print(f"[run] ERROR {exc}", flush=True)
    finally:
      futs.pop(fut, None)


def cmd_run(args: argparse.Namespace) -> int:
  work = Path(args.work_dir)
  manifest_path = work / "manifest.json"
  if not manifest_path.is_file():
    raise SystemExit(f"missing manifest: {manifest_path} (run split first)")
  manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
  part_dir = work / "parts"
  part_dir.mkdir(parents=True, exist_ok=True)
  jobs = max(1, int(args.jobs))
  chunks = manifest["chunks"]
  _check_run_resume(args, manifest, work, part_dir)
  _write_run_signature(args, manifest, work)

  print(f"[run] chunks={len(chunks)} jobs={jobs} parts={part_dir}", flush=True)
  t0 = time.time()
  errors: list[str] = []
  with ThreadPoolExecutor(max_workers=jobs) as pool:
    futs = {pool.submit(_run_one_chunk, args, c, part_dir): c for c in chunks}
    _drain_futures(futs, errors)
  if errors:
    raise SystemExit(f"{len(errors)} chunk(s) failed:\n" + "\n".join(errors))
  run_s = round(time.time() - t0, 3)
  (work / "run_timing.json").write_text(json.dumps({"runtime_seconds": run_s}, indent=2))
  print(f"[run] done in {run_s}s", flush=True)
  return 0


def cmd_split_run_overlap(args: argparse.Namespace) -> int:
  """Split in the foreground; submit barcode workers as soon as each chunk is closed."""
  work = Path(args.work_dir)
  work.mkdir(parents=True, exist_ok=True)
  part_dir = work / "parts"
  part_dir.mkdir(parents=True, exist_ok=True)
  jobs = max(1, int(args.jobs))

  # Re-splitting invalidates prior part outputs (chunk identity changes).
  for stale in part_dir.glob("chunk_*"):
    stale.unlink()
  sig_path = work / "run_signature.json"
  if sig_path.is_file():
    sig_path.unlink()

  print(f"[all] overlap: split||run jobs={jobs} parts={part_dir}", flush=True)
  t0 = time.time()
  errors: list[str] = []
  futs: dict = {}

  with ThreadPoolExecutor(max_workers=jobs) as pool:

    def on_chunk(chunk: dict) -> None:
      idx = int(chunk["index"])
      print(
        f"[run] chunk_{idx:05d} submit reads={int(chunk.get('n_reads') or 0)} "
        f"inflight={len(futs)+1}",
        flush=True,
      )
      fut = pool.submit(_run_one_chunk, args, chunk, part_dir)
      futs[fut] = chunk
      done = [f for f in list(futs) if f.done()]
      for fut_done in done:
        try:
          idx, status, dt = fut_done.result()
          print(f"[run] chunk_{idx:05d} {status} {dt:.1f}s", flush=True)
        except Exception as exc:
          errors.append(str(exc))
          print(f"[run] ERROR {exc}", flush=True)
        finally:
          futs.pop(fut_done, None)

    resume_flag = bool(args.resume)
    args.resume = False
    try:
      manifest = _stream_split(args, on_chunk=on_chunk, clear_existing=True)
    finally:
      args.resume = resume_flag

    _write_run_signature(args, manifest, work)
    print(
      f"[all] split finished; waiting for {len(futs)} in-flight worker(s)",
      flush=True,
    )
    _drain_futures(futs, errors)

  if errors:
    raise SystemExit(f"{len(errors)} chunk(s) failed:\n" + "\n".join(errors))
  run_s = round(time.time() - t0, 3)
  (work / "run_timing.json").write_text(
    json.dumps({"runtime_seconds": run_s, "mode": "split_run_overlap"}, indent=2)
  )
  print(f"[all] overlap split||run done in {run_s}s", flush=True)
  return 0


def _merge_tsv_skip_header(paths: list[Path], out_path: Path) -> int:
  """Concatenate TSVs keeping only the first file's header."""
  out_path.parent.mkdir(parents=True, exist_ok=True)
  n = 0
  with open(out_path, "w", encoding="utf-8") as out:
    header = None
    for path in paths:
      with open(path, encoding="utf-8") as handle:
        first = handle.readline()
        if not first:
          continue
        if header is None:
          header = first
          out.write(first)
        elif first != header:
          raise SystemExit(
            f"[merge] header mismatch in {path}:\n  got: {first!r}\n  want: {header!r}"
          )
        for line in handle:
          if not line.strip():
            continue
          out.write(line)
          n += 1
  return n


def _merge_gzip_tsv_skip_header(paths: list[Path], out_path: Path, *, compresslevel: int = 1) -> int:
  """Decompress each gzip TSV member, keep one header, recompress.

  Binary concatenation of gzip members preserves every chunk's header line
  (P0: N headers in the merged .tsv.gz).
  """
  from .gzip_io import open_gzip_text

  out_path.parent.mkdir(parents=True, exist_ok=True)
  n = 0
  with open_gzip_text(str(out_path), "wt", compresslevel=compresslevel) as out:
    header = None
    for path in paths:
      with open_gzip_text(str(path), "rt") as handle:
        first = handle.readline()
        if not first:
          continue
        if header is None:
          header = first
          out.write(first)
        elif first != header:
          raise SystemExit(
            f"[merge] header mismatch in {path}:\n  got: {first!r}\n  want: {header!r}"
          )
        for line in handle:
          if not line.strip():
            continue
          out.write(line)
          n += 1
  return n


def _merge_gzip_members(paths: list[Path], out_path: Path) -> None:
  """Concatenate complete gzip members (valid for FASTQ; NOT for headered TSV)."""
  out_path.parent.mkdir(parents=True, exist_ok=True)
  with open(out_path, "wb") as out:
    for path in paths:
      with open(path, "rb") as handle:
        shutil.copyfileobj(handle, out, length=8 * 1024 * 1024)


def cmd_merge(args: argparse.Namespace) -> int:
  work = Path(args.work_dir)
  manifest_path = work / "manifest.json"
  if not manifest_path.is_file():
    raise SystemExit(f"missing manifest: {manifest_path}")
  manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
  part_dir = work / "parts"
  out_prefix = Path(args.output_prefix)
  out_prefix.parent.mkdir(parents=True, exist_ok=True)

  emit_downstream = bool(args.emit_downstream)
  sig_path = work / "run_signature.json"
  if sig_path.is_file():
    run_sig = json.loads(sig_path.read_text(encoding="utf-8"))
    emit_downstream = bool(run_sig.get("emit_downstream", emit_downstream))
    expected = _run_signature(args, manifest)
    if run_sig.get("signature") != expected:
      raise SystemExit(
        "[merge] refused: run_signature does not match current barcodes/config/"
        "params/code/manifest. Re-run `run` without stale parts."
      )

  unique_parts: list[Path] = []
  detail_parts: list[Path] = []
  summaries: list[dict] = []
  for chunk in manifest["chunks"]:
    idx = int(chunk["index"])
    required = _required_part_paths(part_dir, idx, emit_downstream=emit_downstream)
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
      raise SystemExit(
        f"[merge] missing required outputs for chunk_{idx:05d}:\n  "
        + "\n  ".join(missing)
      )
    pref = part_dir / f"chunk_{idx:05d}"
    unique_parts.append(Path(str(pref) + ".unique_best.tsv"))
    detail_parts.append(Path(str(pref) + ".tsv.gz"))
    summaries.append(json.loads(Path(str(pref) + ".summary.json").read_text(encoding="utf-8")))

  ub_out = Path(str(out_prefix) + ".unique_best.tsv")
  n_data = _merge_tsv_skip_header(unique_parts, ub_out)
  print(f"[merge] unique_best → {ub_out} data_rows={n_data}", flush=True)

  detail_out = Path(str(out_prefix) + ".tsv.gz")
  n_detail = _merge_gzip_tsv_skip_header(
    detail_parts, detail_out, compresslevel=int(args.gzip_level)
  )
  print(f"[merge] detail → {detail_out} data_rows={n_detail} parts={len(detail_parts)}", flush=True)

  if emit_downstream:
    for suffix in (".barcode_tags.tsv", ".trim.tsv"):
      parts = [
        Path(str(part_dir / f"chunk_{int(c['index']):05d}") + suffix)
        for c in manifest["chunks"]
      ]
      out = Path(str(out_prefix) + suffix)
      _merge_tsv_skip_header(parts, out)
      print(f"[merge] {suffix} → {out}", flush=True)

    fq_parts = [
      Path(str(part_dir / f"chunk_{int(c['index']):05d}") + ".trimmed.fq.gz")
      for c in manifest["chunks"]
    ]
    fq_out = Path(str(out_prefix) + ".trimmed.fq.gz")
    _merge_gzip_members(fq_parts, fq_out)
    print(f"[merge] trimmed.fq.gz → {fq_out}", flush=True)

  merged_counts: dict[str, int] = {}
  for s in summaries:
    for k, v in (s.get("counts") or {}).items():
      if isinstance(v, (int, float)):
        merged_counts[k] = merged_counts.get(k, 0) + int(v)

  run_timing = {}
  rt_path = work / "run_timing.json"
  if rt_path.is_file():
    run_timing = json.loads(rt_path.read_text(encoding="utf-8"))

  expected_rows = int(manifest["n_reads"])
  if n_detail != expected_rows:
    raise SystemExit(
      f"[merge] detail data_rows={n_detail} != split n_reads={expected_rows}"
    )

  summary_out = {
    "status": "ANALYZED_EXPLORATORY",
    "scope": "stage1_chunk_parallel_merge",
    "work_dir": str(work),
    "output_prefix": str(out_prefix),
    "n_chunks": manifest["n_chunks"],
    "n_reads_split": manifest["n_reads"],
    "chunk_reads": manifest["chunk_reads"],
    "chunk_format": manifest.get("chunk_format", "gz"),
    "split_runtime_seconds": manifest.get("runtime_seconds"),
    "run_runtime_seconds": run_timing.get("runtime_seconds"),
    "unique_best_tsv": str(ub_out),
    "unique_best_data_rows": n_data,
    "detail_tsv_gz": str(detail_out),
    "detail_data_rows": n_detail,
    "counts_sum_over_chunks": merged_counts,
    "parameters": {
      "jobs": args.jobs,
      "sw_impl": args.sw_impl,
      "seed_impl": args.seed_impl,
      "linker_method": args.linker_method,
      "search_mode": args.search_mode,
      "worker_processes": args.worker_processes,
      "emit_downstream": emit_downstream,
    },
  }
  summary_path = Path(str(out_prefix) + ".summary.json")
  summary_path.write_text(json.dumps(summary_out, indent=2), encoding="utf-8")
  print(f"[merge] summary → {summary_path}", flush=True)
  return 0


def cmd_all(args: argparse.Namespace) -> int:
  t0 = time.time()
  if _can_reuse_split(args):
    # Split already complete: resume remaining incomplete chunks, then merge.
    print("[all] resume: reuse split; run remaining chunks", flush=True)
    rc = cmd_split(args)
    if rc:
      return rc
    rc = cmd_run(args)
  else:
    rc = cmd_split_run_overlap(args)
  if rc:
    return rc
  rc = cmd_merge(args)
  total = round(time.time() - t0, 3)
  print(f"[all] wall_seconds={total}", flush=True)
  summary_path = Path(str(args.output_prefix) + ".summary.json")
  if summary_path.is_file():
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    data["wall_seconds_all"] = total
    summary_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
  return rc


def main(argv: list[str] | None = None) -> int:
  p = argparse.ArgumentParser(description="Chunk-parallel Stage1: pigz → chunks → workers → merge")
  sub = p.add_subparsers(dest="command", required=True)

  def base(sp):
    sp.add_argument("--work-dir", required=True)
    sp.add_argument("--gzip-level", type=int, default=1)
    sp.add_argument("--resume", action="store_true")
    sp.add_argument(
      "--chunk-format",
      choices=("plain", "gz"),
      default="plain",
      help="Chunk FASTQ on disk: plain (faster, default) or gz",
    )

  def stage_flags(sp):
    sp.add_argument("--barcodes", required=True)
    sp.add_argument("--config", required=True)
    sp.add_argument("--sample-name", default="stage1_chunk")
    sp.add_argument("--jobs", type=int, default=16, help="Concurrent chunk workers (8–16 typical)")
    sp.add_argument(
      "--worker-processes",
      type=int,
      default=1,
      help="Processes inside each chunk job (default 1; scale with --jobs)",
    )
    sp.add_argument("--search-mode", default="window_then_full")
    sp.add_argument("--window", type=int, default=120)
    sp.add_argument("--linker-method", default="seed_then_local")
    sp.add_argument("--seed-local-pad", type=int, default=24)
    sp.add_argument("--sw-impl", default="c")
    sp.add_argument("--seed-impl", default="edlib")
    sp.add_argument("--chunksize", type=int, default=200)
    sp.add_argument("--no-progress", action="store_true")
    sp.add_argument("--emit-downstream", action="store_true")

  sp_split = sub.add_parser("split", help="pigz -dc once; write FASTQ chunks")
  base(sp_split)
  sp_split.add_argument("--tgs", required=True)
  sp_split.add_argument("--limit", type=int, default=0)
  sp_split.add_argument("--chunk-reads", type=int, default=20_000)
  sp_split.set_defaults(
    barcodes="",
    config="",
    output_prefix="",
    sample_name="stage1_chunk",
    jobs=16,
    worker_processes=1,
    search_mode="window_then_full",
    window=120,
    linker_method="seed_then_local",
    seed_local_pad=24,
    sw_impl="c",
    seed_impl="edlib",
    chunksize=200,
    no_progress=True,
    emit_downstream=False,
  )

  sp_run = sub.add_parser("run", help="Run Stage1 on each chunk concurrently")
  base(sp_run)
  stage_flags(sp_run)
  sp_run.add_argument("--tgs", default="")
  sp_run.add_argument("--output-prefix", default="")
  sp_run.add_argument("--limit", type=int, default=0)
  sp_run.add_argument("--chunk-reads", type=int, default=20_000)

  sp_merge = sub.add_parser("merge", help="Merge part files by chunk index")
  base(sp_merge)
  stage_flags(sp_merge)
  sp_merge.add_argument("--tgs", default="")
  sp_merge.add_argument("--output-prefix", required=True)
  sp_merge.add_argument("--limit", type=int, default=0)
  sp_merge.add_argument("--chunk-reads", type=int, default=20_000)

  sp_all = sub.add_parser("all", help="split + run + merge")
  base(sp_all)
  sp_all.add_argument("--tgs", required=True)
  sp_all.add_argument("--barcodes", required=True)
  sp_all.add_argument("--config", required=True)
  sp_all.add_argument("--output-prefix", required=True)
  sp_all.add_argument("--sample-name", default="stage1_chunk")
  sp_all.add_argument("--limit", type=int, default=0)
  sp_all.add_argument("--chunk-reads", type=int, default=20_000)
  sp_all.add_argument("--jobs", type=int, default=16)
  sp_all.add_argument("--worker-processes", type=int, default=1)
  sp_all.add_argument("--search-mode", default="window_then_full")
  sp_all.add_argument("--window", type=int, default=120)
  sp_all.add_argument("--linker-method", default="seed_then_local")
  sp_all.add_argument("--seed-local-pad", type=int, default=24)
  sp_all.add_argument("--sw-impl", default="c")
  sp_all.add_argument("--seed-impl", default="edlib")
  sp_all.add_argument("--chunksize", type=int, default=200)
  sp_all.add_argument("--no-progress", action="store_true")
  sp_all.add_argument("--emit-downstream", action="store_true")

  args = p.parse_args(argv)
  if args.command == "split":
    return cmd_split(args)
  if args.command == "run":
    return cmd_run(args)
  if args.command == "merge":
    return cmd_merge(args)
  if args.command == "all":
    return cmd_all(args)
  raise SystemExit(f"unknown command {args.command}")


if __name__ == "__main__":
  raise SystemExit(main())
