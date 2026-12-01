"""Minimap2 alignment helpers."""

from __future__ import annotations

import fcntl
import os
import subprocess
import sys
from pathlib import Path

# SAM flags to drop: unmapped (0x4) + secondary (0x100) + supplementary (0x800) = 2308
KEEP_MAPPED_PRIMARY_FLAG_FILTER = "2308"
DEFAULT_MINIMAP_BATCH_K = "10M"


def _mmi_candidates(reference_fasta: str) -> list[Path]:
    fasta = Path(reference_fasta)
    return [
        Path(str(fasta) + ".mmi"),
        fasta.with_suffix(fasta.suffix + ".mmi") if fasta.suffix else Path(str(fasta) + ".mmi"),
        fasta.with_suffix(".mmi"),
    ]


def build_minimap2_index_atomic(
    reference_fasta: str,
    output_mmi: str | Path,
    *,
    threads: int = 8,
) -> str:
    """Build ``.mmi`` via temp file + flock + atomic rename."""
    out = Path(output_mmi)
    out.parent.mkdir(parents=True, exist_ok=True)
    lock_path = Path(str(out) + ".lock")
    tmp = Path(str(out) + f".tmp.{os.getpid()}")
    with open(lock_path, "w", encoding="utf-8") as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        if out.is_file() and out.stat().st_size > 0:
            return str(out)
        sys.stderr.write(f"[minimap2] building index -> {out}\n")
        sys.stderr.flush()
        try:
            subprocess.run(
                ["minimap2", "-d", str(tmp), "-t", str(threads), reference_fasta],
                check=True,
            )
            os.replace(tmp, out)
        finally:
            if tmp.exists():
                tmp.unlink(missing_ok=True)
    return str(out)


def resolve_minimap2_index(
    reference_fasta: str,
    reference_mmi: str | None = None,
    *,
    threads: int = 8,
    build_if_missing: bool = False,
) -> str:
    """Return path to minimap2 index (.mmi) or fasta.

    Preference order:
      1) explicit ``reference_mmi`` if the file exists
      2) ``<fasta>.mmi`` beside the fasta
      3) optionally build (atomic) when ``build_if_missing``
      4) raw fasta (slower cold start)

    Pipeline default is ``build_if_missing=False`` — prebuild the index once.
    """
    if reference_mmi:
        mmi = Path(reference_mmi)
        if mmi.is_file() and mmi.stat().st_size > 0:
            return str(mmi)
        if build_if_missing and reference_fasta:
            return build_minimap2_index_atomic(reference_fasta, mmi, threads=threads)
        sys.stderr.write(
            f"[minimap2] WARN: reference_mmi missing ({mmi}); falling back to fasta/sibling search\n"
        )

    for cand in _mmi_candidates(reference_fasta):
        if cand.is_file() and cand.stat().st_size > 0:
            return str(cand)

    if build_if_missing and Path(reference_fasta).is_file():
        out = Path(str(Path(reference_fasta)) + ".mmi")
        return build_minimap2_index_atomic(reference_fasta, out, threads=threads)

    return reference_fasta


def run_minimap2_splice(
    reference_fasta: str,
    trimmed_fastq: str,
    output_bam: str,
    threads: int = 8,
    log_path: str | None = None,
    samtools: str = "samtools",
    primary_only: bool = True,
    reference_mmi: str | None = None,
    batch_k: str = DEFAULT_MINIMAP_BATCH_K,
    build_mmi_if_missing: bool = False,
    early_tags_db: str | None = None,
) -> None:
    """Align + optional early barcode tags before coordinate sort.

    When ``early_tags_db`` is set, inject CB/CR/CY/UR/UY(/XC) into the SAM
    stream between ``samtools view`` and ``samtools sort`` so the sorted BAM
    already carries barcode fields; final annotate only needs to add UB.
    """
    out_dir = Path(output_bam).parent
    out_dir.mkdir(parents=True, exist_ok=True)
    label = Path(output_bam).stem.replace(".sorted", "")
    log = Path(log_path or out_dir / "minimap2.log")

    ref = resolve_minimap2_index(
        reference_fasta,
        reference_mmi,
        threads=threads,
        build_if_missing=build_mmi_if_missing,
    )

    sys.stderr.write(
        f"[minimap2] splice align threads={threads} primary_only={primary_only} "
        f"ref={ref} -K {batch_k} early_tags={'yes' if early_tags_db else 'no'} "
        f"(stderr log: {log}; no Python progress bar)\n"
    )
    sys.stderr.flush()

    cmd = [
        "minimap2",
        "-ax",
        "splice",
        "--secondary=no",
        "-t",
        str(threads),
        "-K",
        str(batch_k),
        ref,
        trimmed_fastq,
    ]

    with log.open("w", encoding="utf-8") as log_handle:
        log_handle.write(
            f"[minimap2] ref={ref} (fasta={reference_fasta}) trimmed={trimmed_fastq} "
            f"out={output_bam} threads={threads} primary_only={primary_only} -K {batch_k} "
            f"build_mmi_if_missing={build_mmi_if_missing} early_tags_db={early_tags_db}\n"
        )
        align = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=log_handle,
        )
        assert align.stdout is not None
        if primary_only:
            # Keep mapped primary only (drop unmapped + secondary + supplementary).
            view = subprocess.Popen(
                [samtools, "view", "-h", "-F", KEEP_MAPPED_PRIMARY_FLAG_FILTER, "-"],
                stdin=align.stdout,
                stdout=subprocess.PIPE,
                stderr=log_handle,
            )
            align.stdout.close()
            next_stdout = view.stdout
            assert next_stdout is not None
        else:
            view = None
            next_stdout = align.stdout

        tagger = None
        if early_tags_db:
            tagger = subprocess.Popen(
                [
                    sys.executable,
                    "-m",
                    "singleron_tgs_single_cell.early_tags",
                    "stream",
                    "--db",
                    str(early_tags_db),
                ],
                stdin=next_stdout,
                stdout=subprocess.PIPE,
                stderr=log_handle,
            )
            next_stdout.close()
            sort_stdin = tagger.stdout
            assert sort_stdin is not None
        else:
            sort_stdin = next_stdout

        sort_proc = subprocess.Popen(
            [samtools, "sort", "-@", str(threads), "-o", output_bam, "-"],
            stdin=sort_stdin,
        )
        if tagger is not None:
            assert tagger.stdout is not None
            tagger.stdout.close()
        elif view is not None:
            assert view.stdout is not None
            view.stdout.close()
        else:
            align.stdout.close()

        align_rc = align.wait()
        view_rc = view.wait() if view is not None else 0
        tagger_rc = tagger.wait() if tagger is not None else 0
        sort_rc = sort_proc.wait()
        if align_rc or view_rc or tagger_rc or sort_rc:
            raise RuntimeError(
                f"minimap2/view/tag/sort failed: minimap2={align_rc} view={view_rc} "
                f"tag={tagger_rc} sort={sort_rc}"
            )

    subprocess.run([samtools, "index", "-@", str(threads), output_bam], check=True)
    flagstat = out_dir / f"{label}.flagstat.txt"
    with flagstat.open("w", encoding="utf-8") as handle:
        subprocess.run([samtools, "flagstat", output_bam], check=True, stdout=handle)
    sys.stderr.write(f"[minimap2] done -> {output_bam}\n")
    sys.stderr.flush()
