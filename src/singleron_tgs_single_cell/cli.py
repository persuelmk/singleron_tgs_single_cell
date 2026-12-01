"""Command-line interface for singleron-tgs-single-cell (stsc)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .annotate_bam_fast import main as annotate_fast_main
from .annotate_bam_tags import main as annotate_main
from .chemistry import (
    build_runtime_config,
    detect_chemistry,
    detect_chemistry_main,
    list_chemistries_main,
    resolve_chemistry_name,
)
from .config import SampleConfig
from .early_tags import main as early_tags_main
from .extract_chr_reads import main as extract_main
from .merge_barcode_correction import main as merge_main
from .pipeline import PipelineOptions, PipelineRunner, invoke
from .post_bam_ngs_rescue import main as post_bam_rescue_main
from .primer_presence_stats import main as primer_stats_main
from .report import write_html_report_from_json
from .tgs_barcode_stage1 import main as stage1_main
from .tgs_full_length_qc import main as qc_main
from .tgs_umi_cluster import main as umi_main
from .tgs_umi_fast import main as umi_fast_main
from .tier2_confidence_rescue import main as tier2_confidence_main
from .tier2_joint_rescue import main as tier2_joint_main
from .tier2_realign_spans import main as tier2_realign_main
from .tier3_raw_joint_rescue import main as tier3_raw_main
from .trim_tgs_for_align import main as trim_main

STEP_MODULES = {
    "extract": extract_main,
    "stage1": stage1_main,
    "primer-stats": primer_stats_main,
    "full-length-qc": qc_main,
    "tier2-realign": tier2_realign_main,
    "tier2-joint": tier2_joint_main,
    "tier2-confidence": tier2_confidence_main,
    "tier3-raw": tier3_raw_main,
    "merge-barcode": merge_main,
    "trim": trim_main,
    "early-tags": early_tags_main,
    "umi-cluster": umi_main,
    "umi-fast": umi_fast_main,
    "annotate-bam": annotate_main,
    "annotate-bam-fast": annotate_fast_main,
    "post-bam-ngs-rescue": post_bam_rescue_main,
}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="stsc",
        description=(
            "Singleron TGS single-cell pipeline: automatic Singleron chemistry detection, "
            "4-linker bidirectional fuzzy barcode extraction, minimap2 splice alignment, "
            "fast directional UMI/gene BAM tagging (CB/UB/GX/GN/XF), and optional NGS Tier2 rescue."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # --- run ---
    run = sub.add_parser(
        "run",
        help="Run the end-to-end pipeline (defaults to pure TGS fast mode with auto chemistry detection)",
    )
    run.add_argument("--config", default=None, help="Optional sample JSON config (CLI flags override JSON values)")
    run.add_argument(
        "--outdir",
        "--output-dir",
        dest="output_dir",
        required=True,
        help="Output run directory",
    )
    # Direct file inputs (zero-JSON CLI usage)
    run.add_argument("--tgs-fastq", default=None, help="Input TGS ONT FASTQ (.fq / .fq.gz)")
    run.add_argument("--whitelist", default=None, help="Filtered cell barcode whitelist (e.g. barcodes.tsv.gz)")
    run.add_argument("--raw-whitelist", default=None, help="Optional raw barcode whitelist (for --enable-raw-rescue)")
    run.add_argument("--ref-fasta", default=None, help="Reference genome FASTA")
    run.add_argument("--ref-mmi", default=None, help="Optional prebuilt minimap2 .mmi index (auto-detected if <ref>.mmi exists)")
    run.add_argument("--gtf", default=None, help="Reference gene annotation GTF (.gtf / .gtf.gz)")
    run.add_argument("--ngs-bam", action="append", default=None, help="NGS sorted BAM for ngs-rescue/full mode (repeatable)")
    run.add_argument("--tgs-bam", default=None, help="Upstream TGS BAM (only for --mode full)")

    # Mode & Chemistry controls
    run.add_argument(
        "--mode",
        choices=("tgs-fast", "ngs-rescue", "full"),
        default="tgs-fast",
        help=(
            "Pipeline execution mode (default: tgs-fast). "
            "'tgs-fast': pure TGS fast mode (Stage1 -> minimap2 -> tgs_umi_fast -> annotate_bam_fast writing CB/UB/GX/GN/XF); "
            "'ngs-rescue': tgs-fast + post-BAM NGS Tier2 rescue (requires --ngs-bam); "
            "'full': legacy regional/BAM full pipeline."
        ),
    )
    run.add_argument(
        "--chemistry",
        default="auto",
        help=(
            "Singleron chemistry preset (default: auto). Supports all official CeleScope versions "
            "(GEXSCOPE-V1, GEXSCOPE-V2, GEXSCOPE-V3, flv_rna, flv_rna-V2, plus aliases like scopeV2.1.0, scopeV2.2.1, scopeV3.0.1) "
            "or 'customized' (uses pattern+linker_pairs from --config). Run 'stsc list-chemistries' to view all."
        ),
    )
    run.add_argument(
        "--detect-max-reads",
        type=int,
        default=5000,
        help="Max reads sampled during --chemistry auto detection (default: 5000)",
    )
    run.add_argument("--primer-5", default=None, help="Override 5' R1 primer sequence (auto-detected by default)")
    run.add_argument("--primer-3", default=None, help="Override 3' ISPCR/TSO primer sequence")

    # UMI & compute knobs
    run.add_argument(
        "--umi-engine",
        choices=("fast", "legacy"),
        default="fast",
        help="UMI clustering + BAM tagging engine (default: fast = tgs_umi_fast + annotate_bam_fast writing CB/UB/GX/GN/XF)",
    )
    run.add_argument("--umi-threshold", type=int, default=2, help="Directional UMI edit distance threshold (default: 2)")
    run.add_argument("--umi-buckets", type=int, default=128, help="Number of hash buckets for tgs_umi_fast (default: 128)")
    run.add_argument("--chrom-workers", type=int, default=12, help="Region prep workers for tgs_umi_fast (default: 12)")
    run.add_argument("--umi-workers", type=int, default=8, help="Bucket clustering workers for tgs_umi_fast (default: 8)")
    run.add_argument("--region-bp", type=int, default=25_000_000, help="Genomic chunk size in bp for tgs_umi_fast (default: 25000000)")
    run.add_argument("--tmpdir", default=None, help="Scratch directory for tgs_umi_fast (default: <outdir>/tmp_umi)")
    run.add_argument("--keep-tmp", action="store_true", help="Keep temporary UMI scratch directory after completion")

    run.add_argument("--chrom", default="chr1", help="Chromosome name for regional --mode full (default: chr1)")
    run.add_argument("--region", default=None, help="Optional samtools region, e.g. chr1:3000001-13000000")
    run.add_argument("--sample-name", default=None, help="Sample identifier used in output filenames")
    run.add_argument("--threads", type=int, default=8, help="Threads for minimap2, samtools, and default stage1 processes (default: 8)")
    run.add_argument(
        "--resume",
        action="store_true",
        help="Resume verified completed steps and reuse valid checkpoints",
    )
    run.add_argument(
        "--tier1-only",
        action="store_true",
        help="Backward-compatible alias for --mode tgs-fast",
    )
    run.add_argument(
        "--enable-raw-rescue",
        action="store_true",
        help="Experimental opt-in for raw-whitelist candidate rescue in --mode full (disabled by default)",
    )
    run.add_argument(
        "--rescue-mode",
        choices=("joint", "confidence"),
        default="joint",
        help="Tier2 NGS rescue strategy in --mode ngs-rescue (default: joint)",
    )
    run.add_argument("--min-containment", type=float, default=0.60, help="Min 11-mer containment for Tier2 NGS rescue (default: 0.60)")
    run.add_argument(
        "--max-segment-ed",
        type=int,
        default=None,
        help="Per CB-segment edit distance vs whitelist (default: config barcode.max_segment_ed or 2)",
    )
    run.add_argument(
        "--max-total-ed",
        type=int,
        default=None,
        help="Total edit distance across supported CB segments (default: config barcode.max_total_ed or 5)",
    )
    run.add_argument(
        "--max-umi-ed",
        type=int,
        default=None,
        help="UMI edit distance for tier2 rescue (default: config barcode.max_umi_ed or 3)",
    )
    run.add_argument(
        "--min-cell-margin",
        type=float,
        default=None,
        help="Cell score margin for tier2 rescue (default: config barcode.min_cell_margin or 0.05)",
    )
    run.add_argument("--linker-edits", type=int, default=None, help="Per-linker max edits (default: chemistry preset or 3)")
    run.add_argument("--linker-total-edits", type=int, default=None, help="A+B linker total max edits (default: chemistry preset or 5)")
    run.add_argument("--linker-indels", type=int, default=None, help="Per-linker max indels (default: chemistry preset or 2)")
    run.add_argument("--middle-slop", type=int, default=None, help="Allowed +-bp length slop on CB2 between linkers (default: chemistry preset or 3)")
    run.add_argument("--min-polyt", type=int, default=None, help="Min T bases in polyT window for structure_pass (default: 6)")
    run.add_argument("--stage1-limit", type=int, default=0, help="Limit stage1 to first N reads; 0 = all reads (default: 0)")
    run.add_argument(
        "--stage1-search-mode",
        choices=("window", "full_read", "window_then_full"),
        default=None,
        help="Override config stage1.search_mode (default: window_then_full)",
    )
    run.add_argument(
        "--stage1-window",
        type=int,
        default=None,
        help="Override config stage1.search_window in bp (default: 120)",
    )
    run.add_argument(
        "--stage1-linker-method",
        choices=("seed", "sw", "seed_then_local"),
        default=None,
        help="Override config stage1.linker_method (default: seed_then_local)",
    )
    run.add_argument(
        "--stage1-sw-impl",
        choices=("auto", "python", "c", "parasail"),
        default=None,
        help="Override config stage1.sw_impl (default: c)",
    )
    run.add_argument(
        "--stage1-seed-impl",
        choices=("auto", "edlib", "sliding"),
        default=None,
        help="Override config stage1.seed_impl (default: edlib)",
    )
    run.add_argument(
        "--stage1-processes",
        type=int,
        default=0,
        help="Stage1 worker processes; 0 = use --threads",
    )
    run.add_argument("--chimera-prefix-bp", type=int, default=50)
    run.add_argument(
        "--min-mean-q",
        type=float,
        default=None,
        help="Keep TGS reads with mean Phred quality > threshold before stage1",
    )

    # --- detect-chemistry ---
    det = sub.add_parser(
        "detect-chemistry",
        help="Auto-detect Singleron chemistry version and 5'/3' primer layout from TGS FASTQ & whitelist",
    )
    det.add_argument("--tgs-fastq", default=None, help="TGS ONT FASTQ (.fq / .fq.gz)")
    det.add_argument("--whitelist", default=None, help="Optional filtered barcode whitelist")
    det.add_argument("--max-reads", type=int, default=5000, help="Max TGS reads to sample (default: 5000)")
    det.add_argument("--json-out", default=None, help="Optional path to write JSON detection report")

    # --- list-chemistries ---
    lst = sub.add_parser("list-chemistries", help="List all built-in Singleron chemistry presets and aliases")
    lst.add_argument("--json", action="store_true", help="Output machine-readable JSON")

    # --- step ---
    step = sub.add_parser("step", help="Run a single pipeline step (pass through module CLI args)")
    step.add_argument("name", choices=sorted(STEP_MODULES))
    step.add_argument("args", nargs=argparse.REMAINDER, help="Arguments forwarded to the step module")

    # --- report ---
    report = sub.add_parser(
        "report",
        help="Regenerate pipeline.report.html from an existing pipeline.summary.json",
    )
    report.add_argument("--summary", required=True, help="Path to pipeline.summary.json")
    report.add_argument("--output", default=None, help="HTML output path (default: pipeline.report.html beside summary)")

    return parser


def _prepare_run_config(ns: argparse.Namespace) -> tuple[SampleConfig, dict | None]:
    out_dir = Path(ns.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    base_data = json.loads(Path(ns.config).read_text(encoding="utf-8")) if ns.config else None
    tgs_fq = ns.tgs_fastq or ((base_data.get("tgs") or {}).get("fastq") if base_data else None)
    wl_path = ns.whitelist or ((base_data.get("ngs") or {}).get("filtered_barcodes") if base_data else None)

    chem_arg = resolve_chemistry_name(ns.chemistry)
    detection = None
    if chem_arg == "auto":
        # If user supplied a full config with explicit pattern+linker_pairs and did not override chemistry,
        # still auto-detect when tgs_fq is available unless config explicitly sets chemistry != auto.
        cfg_chem = (base_data or {}).get("chemistry")
        if base_data and base_data.get("pattern") and base_data.get("linker_pairs") and not cfg_chem:
            # Backward-compatible --config JSON with explicit layout
            pass
        elif tgs_fq or wl_path:
            detection = detect_chemistry(tgs_fq, wl_path, max_reads=ns.detect_max_reads)
            det_path = out_dir / "detected_chemistry.json"
            det_path.write_text(
                json.dumps(detection.to_dict(), indent=2, ensure_ascii=False) + "\n",
                encoding="utf-8",
            )
            print(
                f"[stsc] Auto-detected chemistry: {detection.chemistry} ({detection.pattern}, "
                f"confidence={detection.confidence}, primer_5={detection.primer_5_type}) -> {det_path}",
                file=sys.stderr,
            )
            for w in detection.warnings:
                print(f"[stsc][WARN] {w}", file=sys.stderr)

    first_ngs_bam = ns.ngs_bam[0] if ns.ngs_bam else None
    resolved = build_runtime_config(
        base_config=base_data,
        chemistry=chem_arg,
        detection=detection,
        sample_id=ns.sample_name,
        tgs_fastq=tgs_fq,
        whitelist=wl_path,
        raw_whitelist=ns.raw_whitelist,
        ref_fasta=ns.ref_fasta,
        ref_mmi=ns.ref_mmi,
        gtf=ns.gtf,
        ngs_bam=first_ngs_bam,
        tgs_bam=ns.tgs_bam,
        primer_5=ns.primer_5,
        primer_3=ns.primer_3,
        max_segment_ed=ns.max_segment_ed,
        max_total_ed=ns.max_total_ed,
        linker_edits=ns.linker_edits,
        linker_total_edits=ns.linker_total_edits,
        linker_indels=ns.linker_indels,
        middle_slop=ns.middle_slop,
        min_polyt=ns.min_polyt,
    )

    # Validate required inputs for the chosen mode
    missing = []
    if not resolved.get("reference_genome_fasta"):
        missing.append("--ref-fasta (or reference_genome_fasta in --config)")
    if not resolved.get("reference_annotation_gtf"):
        missing.append("--gtf (or reference_annotation_gtf in --config)")
    if not (resolved.get("ngs") or {}).get("filtered_barcodes"):
        missing.append("--whitelist (or ngs.filtered_barcodes in --config)")
    if ns.mode in ("tgs-fast", "ngs-rescue") and not (resolved.get("tgs") or {}).get("fastq"):
        missing.append("--tgs-fastq (or tgs.fastq in --config)")
    if ns.mode == "ngs-rescue" and not (ns.ngs_bam or (resolved.get("ngs") or {}).get("bam")):
        missing.append("--ngs-bam (required for --mode ngs-rescue)")
    if missing:
        raise SystemExit("Missing required input(s): " + "; ".join(missing))

    resolved_path = out_dir / "resolved_config.json"
    resolved_path.write_text(json.dumps(resolved, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return SampleConfig(path=resolved_path, data=resolved), (detection.to_dict() if detection else None)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    ns = parser.parse_args(argv)

    if ns.command == "detect-chemistry":
        fwd = []
        if ns.tgs_fastq:
            fwd.extend(["--tgs-fastq", ns.tgs_fastq])
        if ns.whitelist:
            fwd.extend(["--whitelist", ns.whitelist])
        fwd.extend(["--max-reads", str(ns.max_reads)])
        if ns.json_out:
            fwd.extend(["--json-out", ns.json_out])
        return detect_chemistry_main(fwd)

    if ns.command == "list-chemistries":
        return list_chemistries_main(["--json"] if ns.json else [])

    if ns.command == "run":
        mode = "tgs-fast" if ns.tier1_only and ns.mode == "full" else ns.mode
        ns.mode = mode
        config, _ = _prepare_run_config(ns)
        ngs_bams = tuple(ns.ngs_bam) if ns.ngs_bam else (
            (config.ngs_bam,) if config.ngs_bam else ()
        )
        runner = PipelineRunner(
            PipelineOptions(
                config=config,
                output_dir=Path(ns.output_dir),
                chrom=ns.chrom,
                region=ns.region,
                sample_name=ns.sample_name or config.sample_id,
                threads=ns.threads,
                enable_tier3_raw=ns.enable_raw_rescue,
                tier1_only=(mode in ("tgs-fast", "ngs-rescue")),
                mode=mode,
                umi_engine=ns.umi_engine,
                umi_threshold=ns.umi_threshold,
                umi_buckets=ns.umi_buckets,
                chrom_workers=ns.chrom_workers,
                umi_workers=ns.umi_workers,
                region_bp=ns.region_bp,
                tmpdir=Path(ns.tmpdir) if ns.tmpdir else None,
                keep_tmp=ns.keep_tmp,
                ngs_bams=ngs_bams,
                rescue_mode=ns.rescue_mode,
                min_containment=ns.min_containment,
                max_segment_ed=(
                    ns.max_segment_ed
                    if ns.max_segment_ed is not None
                    else config.barcode_int("max_segment_ed", 2)
                ),
                max_total_ed=(
                    ns.max_total_ed
                    if ns.max_total_ed is not None
                    else config.barcode_int("max_total_ed", 5)
                ),
                max_umi_ed=(
                    ns.max_umi_ed
                    if ns.max_umi_ed is not None
                    else config.barcode_int("max_umi_ed", 3)
                ),
                min_cell_margin=(
                    ns.min_cell_margin
                    if ns.min_cell_margin is not None
                    else config.barcode_float("min_cell_margin", 0.05)
                ),
                linker_edits=(
                    ns.linker_edits
                    if ns.linker_edits is not None
                    else config.linker_int("max_edits", 3)
                ),
                linker_total_edits=(
                    ns.linker_total_edits
                    if ns.linker_total_edits is not None
                    else config.linker_int("max_total_edits", 5)
                ),
                linker_indels=(
                    ns.linker_indels
                    if ns.linker_indels is not None
                    else config.linker_int("max_indels", 2)
                ),
                middle_slop=(
                    ns.middle_slop
                    if ns.middle_slop is not None
                    else config.linker_int("middle_slop", 3)
                ),
                min_polyt=(
                    ns.min_polyt
                    if ns.min_polyt is not None
                    else config.linker_int("min_polyt", 6)
                ),
                stage1_limit=ns.stage1_limit,
                chimera_prefix_bp=ns.chimera_prefix_bp,
                min_mean_q=ns.min_mean_q,
                stage1_search_mode=(
                    ns.stage1_search_mode
                    if ns.stage1_search_mode is not None
                    else config.stage1_str("search_mode", "window_then_full")
                ),
                stage1_window=(
                    ns.stage1_window
                    if ns.stage1_window is not None
                    else config.stage1_int("search_window", 120)
                ),
                stage1_linker_method=(
                    ns.stage1_linker_method
                    if ns.stage1_linker_method is not None
                    else config.stage1_str("linker_method", "seed_then_local")
                ),
                stage1_sw_impl=(
                    ns.stage1_sw_impl
                    if ns.stage1_sw_impl is not None
                    else config.stage1_str("sw_impl", "c")
                ),
                stage1_seed_impl=(
                    ns.stage1_seed_impl
                    if ns.stage1_seed_impl is not None
                    else config.stage1_str("seed_impl", "edlib")
                ),
                stage1_processes=(ns.stage1_processes or ns.threads),
                cdna_orientation=config.trim_str("cdna_orientation", "polya_sense"),
                resume=ns.resume,
            )
        )
        runner.run()
        return 0

    if ns.command == "step":
        forwarded = [arg for arg in ns.args if arg != "--"]
        invoke(STEP_MODULES[ns.name], forwarded)
        return 0

    if ns.command == "report":
        out = write_html_report_from_json(ns.summary, ns.output)
        print(out)
        return 0

    parser.error(f"unknown command: {ns.command}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
