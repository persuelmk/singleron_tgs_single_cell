#!/usr/bin/env python3
"""Extract primary mapped reads overlapping a reference chromosome from NGS/TGS BAMs."""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import time
from pathlib import Path

import pysam


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def count_bam_records(bam: str, samtools: str) -> int:
    out = subprocess.check_output([samtools, "view", "-c", bam], text=True).strip()
    return int(out)


def mean_phred(query_qualities: list[int] | None) -> float:
    if not query_qualities:
        return 0.0
    return sum(query_qualities) / len(query_qualities)


def filter_bam_by_mean_q(
    input_bam: str,
    output_bam: str,
    min_mean_q: float,
    threads: int = 4,
) -> dict[str, int | float]:
    """Keep primary records whose mean Phred quality is strictly > min_mean_q."""
    kept = 0
    dropped = 0
    with pysam.AlignmentFile(input_bam, "rb", threads=threads) as src:
        with pysam.AlignmentFile(output_bam, "wb", template=src, threads=threads) as dst:
            for aln in src:
                if mean_phred(aln.query_qualities) > min_mean_q:
                    dst.write(aln)
                    kept += 1
                else:
                    dropped += 1
    return {
        "before": kept + dropped,
        "kept_mean_q_gt": kept,
        "dropped_mean_q_le": dropped,
        "min_mean_q": min_mean_q,
        "kept_rate": round(kept / (kept + dropped), 6) if (kept + dropped) else 0.0,
    }


def extract_fastq_from_bam(bam: str, output: str, samtools: str, threads: int) -> dict[str, int]:
    """Export sequences from extracted TGS BAM (fast; avoids full FASTQ scan)."""
    out_path = Path(output)
    if str(out_path).endswith(".gz"):
        view = subprocess.Popen(
            [samtools, "fastq", "-@", str(threads), bam],
            stdout=subprocess.PIPE,
        )
        assert view.stdout is not None
        with gzip.open(out_path, "wb") as handle:
            while True:
                chunk = view.stdout.read(1024 * 1024)
                if not chunk:
                    break
                handle.write(chunk)
        rc = view.wait()
    else:
        with open(out_path, "wb") as handle:
            rc = subprocess.run(
                [samtools, "fastq", "-@", str(threads), "-o", str(out_path), bam],
                check=False,
            ).returncode
    if rc:
        raise RuntimeError(f"samtools fastq failed with exit code {rc}")
    count = 0
    opener = gzip.open if str(out_path).endswith(".gz") else open
    with opener(out_path, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            handle.readline()
            handle.readline()
            handle.readline()
            count += 1
    return {"wanted": count, "found": count, "missing": 0, "source": "bam"}


def extract_fastq_subset(source: str, ids_path: str, output: str) -> dict[str, int]:
    with open(ids_path, encoding="utf-8") as handle:
        wanted = {line.strip() for line in handle if line.strip()}
    found: set[str] = set()
    opener = gzip.open if source.endswith(".gz") else open
    out_opener = gzip.open if output.endswith(".gz") else open
    with opener(source, "rt") as source_handle, out_opener(output, "wt") as out_handle:
        while True:
            if len(found) >= len(wanted):
                break
            header = source_handle.readline()
            if not header:
                break
            sequence = source_handle.readline()
            plus = source_handle.readline()
            quality = source_handle.readline()
            if not quality:
                break
            read_id = header[1:].split()[0]
            if read_id in wanted:
                out_handle.writelines([header, sequence, plus, quality])
                found.add(read_id)
    return {"wanted": len(wanted), "found": len(found), "missing": len(wanted - found)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract chr reads from NGS/TGS BAMs")
    parser.add_argument("--chrom", default="chr1")
    parser.add_argument(
        "--region",
        help="Optional samtools region (e.g. chr1:3000001-4000000). Defaults to whole --chrom.",
    )
    parser.add_argument("--ngs-bam", required=True)
    parser.add_argument("--tgs-bam", required=True)
    parser.add_argument("--tgs-fastq", help="Source FASTQ for --tgs-fastq-mode file")
    parser.add_argument(
        "--tgs-fastq-mode",
        choices=("bam", "file"),
        default="bam",
        help="Export TGS FASTQ from extracted BAM (default) or scan source FASTQ by ID",
    )
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--min-mean-q",
        type=float,
        default=None,
        help="If set, keep TGS reads with mean Phred quality strictly greater than this value (e.g. 7).",
    )
    args = parser.parse_args()

    started = time.time()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # -F 2308 excludes unmapped (4), secondary (256), supplementary (2048)
    flag = "2308"
    target = args.region or args.chrom
    label = args.chrom
    if args.region and ":" in args.region:
        label = args.region.replace(":", "_").replace("-", "_")

    ngs_out = str(out_dir / f"{label}_ngs.bam")
    tgs_out = str(out_dir / f"{label}_tgs.bam")
    tgs_raw_out = str(out_dir / f"{label}_tgs.pre_qfilter.bam")
    ngs_ids = str(out_dir / f"{label}_ngs_read_ids.txt")
    tgs_ids = str(out_dir / f"{label}_tgs_read_ids.txt")
    tgs_fq = str(out_dir / f"{label}_tgs.fq.gz")

    for src, dst in ((args.ngs_bam, ngs_out), (args.tgs_bam, tgs_out)):
        run(
            [
                args.samtools,
                "view",
                "-b",
                "-F",
                flag,
                "-@",
                str(args.threads),
                "-o",
                dst,
                src,
                target,
            ]
        )
        run([args.samtools, "index", "-@", str(args.threads), dst])

    qfilter_stats: dict | None = None
    if args.min_mean_q is not None:
        # Region extract first, then QC-filter TGS by mean read quality.
        Path(tgs_out).replace(tgs_raw_out)
        qfilter_stats = filter_bam_by_mean_q(
            tgs_raw_out,
            tgs_out,
            min_mean_q=args.min_mean_q,
            threads=args.threads,
        )
        run([args.samtools, "index", "-@", str(args.threads), tgs_out])

    for bam, ids_path in ((ngs_out, ngs_ids), (tgs_out, tgs_ids)):
        proc = subprocess.Popen(
            [args.samtools, "view", bam],
            stdout=subprocess.PIPE,
            text=True,
        )
        ids: set[str] = set()
        assert proc.stdout is not None
        for line in proc.stdout:
            ids.add(line.split("\t", 1)[0])
        proc.wait()
        with open(ids_path, "w", encoding="utf-8") as handle:
            handle.write("\n".join(sorted(ids)) + ("\n" if ids else ""))

    if args.tgs_fastq_mode == "bam":
        fq_stats = extract_fastq_from_bam(tgs_out, tgs_fq, args.samtools, args.threads)
    else:
        if not args.tgs_fastq:
            raise ValueError("--tgs-fastq is required when --tgs-fastq-mode file")
        fq_stats = extract_fastq_subset(args.tgs_fastq, tgs_ids, tgs_fq)
        fq_stats["source"] = "file"

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "chr_subset_extract",
        "chrom": args.chrom,
        "region": args.region or args.chrom,
        "label": label,
        "inputs": {
            "ngs_bam": args.ngs_bam,
            "tgs_bam": args.tgs_bam,
            "tgs_fastq": args.tgs_fastq,
            "min_mean_q": args.min_mean_q,
        },
        "outputs": {
            "ngs_bam": ngs_out,
            "tgs_bam": tgs_out,
            "tgs_bam_pre_qfilter": tgs_raw_out if qfilter_stats else None,
            "ngs_read_ids": ngs_ids,
            "tgs_read_ids": tgs_ids,
            "tgs_fastq": tgs_fq,
        },
        "counts": {
            "ngs_alignments": count_bam_records(ngs_out, args.samtools),
            "tgs_alignments": count_bam_records(tgs_out, args.samtools),
            "ngs_unique_read_ids": len(open(ngs_ids, encoding="utf-8").read().splitlines()),
            "tgs_unique_read_ids": len(open(tgs_ids, encoding="utf-8").read().splitlines()),
            **fq_stats,
        },
        "tgs_mean_q_filter": qfilter_stats,
        "runtime_seconds": round(time.time() - started, 3),
    }
    summary_path = out_dir / "extract.summary.json"
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
