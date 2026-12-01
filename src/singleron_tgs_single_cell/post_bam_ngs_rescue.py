#!/usr/bin/env python3
"""Post-BAM NGS rescue: patch CB onto a tagged BAM using tier2 joint strategy.

Intended for tier1-only outputs where many alignments lack CB (tier2 unresolved).
Does not modify the locked original package — lives only in the ngs-rescue fork.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pysam

from .merge_barcode_correction import load_tier2_rescue
from .progress import progress


def list_no_cb_read_ids(bam_path: str) -> set[str]:
  ids: set[str] = set()
  with pysam.AlignmentFile(bam_path, "rb") as bam:
    for aln in bam:
      if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
        continue
      try:
        cb = aln.get_tag("CB")
      except KeyError:
        cb = ""
      if not cb:
        rid = aln.query_name.split()[0] if aln.query_name else ""
        if rid:
          ids.add(rid)
  return ids


def patch_bam_cb(
  input_bam: str,
  output_bam: str,
  rescue: dict[str, dict[str, str]],
  *,
  only_if_missing: bool = True,
  threads: int = 4,
  samtools: str = "samtools",
) -> dict[str, int]:
  """Write a new BAM with CB(/XC) from rescue map. Preserve existing CB by default."""
  counts: Counter[str] = Counter()
  out = Path(output_bam)
  out.parent.mkdir(parents=True, exist_ok=True)
  partial = str(out) + ".partial"
  with pysam.AlignmentFile(input_bam, "rb") as bam_in, pysam.AlignmentFile(
    partial, "wb", template=bam_in
  ) as bam_out:
    for aln in progress(bam_in, desc="patch-bam:cb", unit="aln"):
      counts["alignments"] += 1
      rid = aln.query_name.split()[0] if aln.query_name else ""
      try:
        existing = aln.get_tag("CB")
      except KeyError:
        existing = ""
      if existing and only_if_missing:
        counts["kept_existing_cb"] += 1
        bam_out.write(aln)
        continue
      hit = rescue.get(rid) if rid else None
      if hit and hit.get("CB"):
        aln.set_tag("CB", hit["CB"], value_type="Z")
        conf = hit.get("confidence") or "tier2_rescued"
        aln.set_tag("XC", conf, value_type="Z")
        counts["patched_cb"] += 1
      else:
        if not existing:
          counts["still_no_cb"] += 1
      bam_out.write(aln)
  Path(partial).replace(out)
  subprocess.run([samtools, "index", "-@", str(threads), str(out)], check=True)
  return dict(counts)


def merge_ngs_region(
  bam_paths: list[str],
  region: str,
  output_bam: Path,
  *,
  threads: int = 8,
  samtools: str = "samtools",
) -> Path:
  """Extract ``region`` from each NGS BAM and merge into one coord-sorted BAM."""
  output_bam.parent.mkdir(parents=True, exist_ok=True)
  parts_dir = output_bam.parent / ".ngs_parts"
  parts_dir.mkdir(parents=True, exist_ok=True)
  parts: list[Path] = []
  for i, path in enumerate(bam_paths):
    part = parts_dir / f"part_{i:02d}.bam"
    if not part.is_file() or part.stat().st_size == 0:
      print(f"[ngs] extract {path} {region} → {part}", flush=True)
      subprocess.run(
        [samtools, "view", "-b", "-@", str(threads), "-o", str(part), path, region],
        check=True,
      )
    parts.append(part)
  tmp = Path(str(output_bam) + ".partial")
  cmd = [samtools, "merge", "-f", "-@", str(threads), "-o", str(tmp), *[str(p) for p in parts]]
  print("[ngs] merge " + " ".join(cmd), flush=True)
  subprocess.run(cmd, check=True)
  tmp.replace(output_bam)
  subprocess.run([samtools, "index", "-@", str(threads), str(output_bam)], check=True)
  return output_bam


def main(argv: list[str] | None = None) -> None:
  p = argparse.ArgumentParser(description="Post-BAM CB patch from tier2 rescue TSV")
  sub = p.add_subparsers(dest="cmd", required=True)

  p_ids = sub.add_parser("list-no-cb", help="List read_ids lacking CB in a BAM")
  p_ids.add_argument("--bam", required=True)
  p_ids.add_argument("--output", required=True)

  p_merge = sub.add_parser("merge-ngs", help="Merge NGS BAMs for a genomic region")
  p_merge.add_argument("--bam", action="append", required=True)
  p_merge.add_argument("--region", required=True)
  p_merge.add_argument("--output-bam", required=True)
  p_merge.add_argument("--threads", type=int, default=8)

  p_patch = sub.add_parser("patch-bam", help="Apply tier2 rescue TSV CB onto BAM")
  p_patch.add_argument("--input-bam", required=True)
  p_patch.add_argument("--tier2-rescue", required=True)
  p_patch.add_argument("--output-bam", required=True)
  p_patch.add_argument("--summary", required=True)
  p_patch.add_argument("--threads", type=int, default=4)
  p_patch.add_argument(
    "--overwrite-cb",
    action="store_true",
    help="Replace existing CB (default: only fill missing)",
  )

  args = p.parse_args(argv)
  if args.cmd == "list-no-cb":
    ids = list_no_cb_read_ids(args.bam)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text("\n".join(sorted(ids)) + ("\n" if ids else ""), encoding="utf-8")
    print(f"[list-no-cb] n={len(ids)} → {args.output}", flush=True)
    return
  if args.cmd == "merge-ngs":
    merge_ngs_region(args.bam, args.region, Path(args.output_bam), threads=args.threads)
    print(f"[merge-ngs] → {args.output_bam}", flush=True)
    return
  if args.cmd == "patch-bam":
    rescue = load_tier2_rescue(
      args.tier2_rescue, "rescued_cell", {"rescued_joint", "assigned_confidence"}
    )
    counts = patch_bam_cb(
      args.input_bam,
      args.output_bam,
      rescue,
      only_if_missing=not args.overwrite_cb,
      threads=args.threads,
    )
    summary = {
      "status": "ANALYZED_EXPLORATORY",
      "scope": "post_bam_ngs_rescue_patch",
      "inputs": {"input_bam": args.input_bam, "tier2_rescue": args.tier2_rescue},
      "output_bam": args.output_bam,
      "rescue_rows_usable": len(rescue),
      "counts": counts,
    }
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
    Path(args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return
  raise SystemExit(f"unknown cmd {args.cmd}")


if __name__ == "__main__":
  main()
