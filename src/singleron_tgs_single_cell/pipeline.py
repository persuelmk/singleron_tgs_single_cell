"""End-to-end Singleron TGS single-cell pipeline orchestration."""

from __future__ import annotations

import json
import shutil
import hashlib
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from .align import run_minimap2_splice
from .annotate_bam_fast import main as annotate_fast_main
from .annotate_bam_tags import main as annotate_main
from .post_bam_ngs_rescue import merge_ngs_region, patch_bam_cb
from .tgs_umi_fast import main as umi_fast_main
from .tier2_confidence_rescue import main as tier2_confidence_main
from .config import SampleConfig
from .early_tags import build_early_tags_sqlite
from .extract_chr_reads import main as extract_main
from .merge_barcode_correction import main as merge_main
from .patch_barcode_tags import main as patch_tags_main
from .primer_presence_stats import main as primer_stats_main
from .report import write_html_report
from .tgs_barcode_stage1 import main as stage1_main
from .tgs_full_length_qc import main as qc_main
from .tgs_umi_cluster import main as umi_main
from .tier2_joint_rescue import main as tier2_joint_main
from .tier2_realign_spans import main as tier2_realign_main
from .tier3_raw_joint_rescue import main as tier3_raw_main
from .trim_tgs_for_align import main as trim_main


def invoke(main_fn: Callable[[], None], argv: list[str]) -> None:
    old_argv = sys.argv
    sys.argv = [old_argv[0]] + argv
    try:
        main_fn()
    finally:
        sys.argv = old_argv


def make_label(chrom: str, region: str | None) -> str:
    if region and ":" in region:
        return region.replace(":", "_").replace("-", "_")
    return chrom


@dataclass
class PipelineOptions:
    config: SampleConfig
    output_dir: Path
    chrom: str = "chr1"
    region: str | None = None
    sample_name: str | None = None
    threads: int = 8
    enable_tier3_raw: bool = False
    tier1_only: bool = False
    min_containment: float = 0.60
    max_segment_ed: int = 2
    max_total_ed: int = 5
    max_umi_ed: int = 3
    min_cell_margin: float = 0.05
    linker_edits: int = 3
    linker_total_edits: int = 6
    linker_indels: int = 3
    middle_slop: int = 3
    min_polyt: int = 6
    stage1_limit: int = 0
    chimera_prefix_bp: int = 50
    min_mean_q: float | None = None
    stage1_search_mode: str = "window_then_full"
    stage1_window: int = 120
    stage1_linker_method: str = "seed_then_local"
    stage1_sw_impl: str = "c"
    stage1_seed_impl: str = "edlib"
    stage1_processes: int = 1
    cdna_orientation: str = "polya_sense"
    resume: bool = False
    mode: str = "tgs-fast"  # tgs-fast | ngs-rescue | full
    umi_engine: str = "fast"  # fast | legacy
    umi_threshold: int = 2
    umi_buckets: int = 128
    chrom_workers: int = 12
    umi_workers: int = 8
    region_bp: int = 25_000_000
    tmpdir: Path | None = None
    keep_tmp: bool = False
    ngs_bams: tuple[str, ...] = ()
    rescue_mode: str = "joint"  # joint | confidence

    def __post_init__(self) -> None:
        if self.tier1_only and self.mode == "full":
            self.mode = "tgs-fast"
        if self.mode in ("tgs-fast", "ngs-rescue"):
            self.tier1_only = True


class PipelineRunner:
    def __init__(self, options: PipelineOptions) -> None:
        self.options = options
        self.out = options.output_dir
        if options.tier1_only and not options.region:
            self.label = options.sample_name or options.config.sample_id or "genome"
        else:
            self.label = make_label(options.chrom, options.region)
        self.sample_name = options.sample_name or f"{options.config.sample_id}_{self.label}"
        self.log_path = self.out / "logs" / "pipeline.log"
        self.run_started_at = datetime.now(timezone.utc)
        self._ensure_dirs()

    def _ensure_dirs(self) -> None:
        for sub in ("00_extract", "01_full_length", "02_barcode", "03_align", "04_umi_tags", "logs", "resume"):
            (self.out / sub).mkdir(parents=True, exist_ok=True)

    def _resume_fingerprint(self) -> str:
        """Fingerprint parameters plus cheap, stable input metadata."""
        inputs = self._inputs_for_summary()
        inputs.pop("config_path")
        cfg = self.options.config
        inputs["reference_mmi"] = cfg.reference_mmi
        for i, bam in enumerate(self.options.ngs_bams):
            inputs[f"ngs_bam_{i}"] = bam
        input_meta = {}
        for name, value in inputs.items():
            if not value:
                input_meta[name] = None
                continue
            path = Path(value)
            try:
                stat = path.stat()
                input_meta[name] = {
                    "path": str(path.resolve()),
                    "size": stat.st_size,
                    "mtime_ns": stat.st_mtime_ns,
                }
            except OSError:
                input_meta[name] = {"path": str(path), "missing": True}
        parameters = self._parameters_for_summary()
        parameters.pop("resume", None)  # execution/recovery policy, not a scientific parameter
        payload = {
            "checkpoint_schema": 2,
            "config": cfg.data,
            "parameters": parameters,
            "inputs": input_meta,
            "code": [
                {
                    "name": path.name,
                    "size": path.stat().st_size,
                    "mtime_ns": path.stat().st_mtime_ns,
                }
                for path in sorted(Path(__file__).parent.glob("*.py"))
            ],
        }
        raw = json.dumps(payload, ensure_ascii=False, sort_keys=True).encode("utf-8")
        return hashlib.sha256(raw).hexdigest()

    @staticmethod
    def _outputs_complete(outputs: list[Path]) -> bool:
        return bool(outputs) and all(path.exists() and path.stat().st_size > 0 for path in outputs)

    @staticmethod
    def _checkpoint_outputs_match(state: dict, outputs: list[Path]) -> bool:
        recorded = {item.get("path"): item for item in state.get("outputs", [])}
        for path in outputs:
            item = recorded.get(str(path))
            if item is None or not path.exists():
                return False
            stat = path.stat()
            if stat.st_size != item.get("size") or stat.st_mtime_ns != item.get("mtime_ns"):
                return False
        return True

    def _run_step(
        self,
        name: str,
        outputs: list[Path],
        action: Callable[[], None],
    ) -> None:
        checkpoint = self.out / "resume" / f"{name}.done.json"
        fingerprint = self._resume_fingerprint()
        if self.options.resume and checkpoint.exists():
            try:
                state = json.loads(checkpoint.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                state = {}
            if (
                state.get("status") == "complete"
                and state.get("fingerprint") == fingerprint
                and self._outputs_complete(outputs)
                and self._checkpoint_outputs_match(state, outputs)
            ):
                self.log(f"Resume: skip completed step {name}")
                return
            self.log(f"Resume: checkpoint for {name} is stale/incomplete; rerun")
        action()
        if not self._outputs_complete(outputs):
            missing = [str(path) for path in outputs if not path.exists() or path.stat().st_size == 0]
            raise RuntimeError(f"step {name} finished without complete outputs: {missing}")
        state = {
            "status": "complete",
            "step": name,
            "fingerprint": fingerprint,
            "completed_at": datetime.now(timezone.utc).isoformat(),
            "outputs": [
                {"path": str(path), "size": path.stat().st_size, "mtime_ns": path.stat().st_mtime_ns}
                for path in outputs
            ],
        }
        partial = checkpoint.with_suffix(checkpoint.suffix + ".partial")
        partial.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")
        partial.replace(checkpoint)

    def log(self, message: str) -> None:
        stamp = datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")
        line = f"[{stamp}] {message}"
        print(line)
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(line + "\n")

    @property
    def chr_tgs_fq(self) -> Path:
        source = self.options.config.tgs_fastq
        suffix = ".fq" if self.options.tier1_only and source and not source.endswith(".gz") else ".fq.gz"
        return self.out / "00_extract" / f"{self.label}_tgs{suffix}"

    @property
    def chr_ngs_bam(self) -> Path:
        return self.out / "00_extract" / f"{self.label}_ngs.bam"

    @property
    def chr_tgs_bam(self) -> Path:
        return self.out / "00_extract" / f"{self.label}_tgs.bam"

    @property
    def stage1_tsv(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_stage1.tsv.gz"

    @property
    def unique_best_tsv(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_stage1.unique_best.tsv"

    @property
    def tier2_realign_prefix(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_tier2_realign"

    @property
    def tier2_joint_prefix(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_tier2_joint_realign"

    @property
    def tier3_raw_prefix(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_tier3_raw_joint"

    @property
    def barcode_tags_tsv(self) -> Path:
        return self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.tsv"

    @property
    def barcode_tags_stage1_tsv(self) -> Path:
        """Tags emitted during Stage1 single-pass (before tier2/3 CB patch)."""
        return self.out / "02_barcode" / f"{self.label}_barcode_tags.stage1.tsv"

    @property
    def trimmed_fq(self) -> Path:
        return self.out / "03_align" / f"{self.label}_tgs.trimmed.fq.gz"

    @property
    def align_bam(self) -> Path:
        return self.out / "03_align" / f"{self.label}_tgs.trimmed.sorted.bam"

    @property
    def all_tags_tsv(self) -> Path:
        return self.out / "04_umi_tags" / f"{self.label}_all_tags.tsv"

    @property
    def early_tags_db(self) -> Path:
        return self.out / "03_align" / f"{self.label}_early_tags.sqlite"

    @property
    def ub_index_db(self) -> Path:
        return self.out / "04_umi_tags" / f"{self.label}_ub_index.sqlite"

    @property
    def tagged_bam(self) -> Path:
        return self.out / "04_umi_tags" / f"{self.label}_tgs.tagged.sorted.bam"

    def step_prepare_fastq(self) -> None:
        """Tier1-only: use config TGS FASTQ directly (no BAM extract)."""
        src = self.options.config.tgs_fastq
        if not src:
            raise SystemExit("tier1-only requires tgs.fastq (or tgs.filtered_fastq) in config")
        src_path = Path(src)
        if not src_path.exists():
            raise SystemExit(f"TGS FASTQ not found: {src_path}")
        dest = self.chr_tgs_fq
        if dest.exists() or dest.is_symlink():
            dest.unlink()
        dest.symlink_to(src_path.resolve())
        self.log(f"Step 0: symlink TGS FASTQ -> {dest}")

    def step_extract(self) -> None:
        if self.options.tier1_only:
            self.step_prepare_fastq()
            return
        if not self.options.config.ngs_bam or not self.options.config.tgs_bam:
            raise SystemExit("full pipeline requires ngs.bam and tgs.bam (or use --tier1-only)")
        self.log(f"Step 0: extract {self.options.chrom} reads (region={self.options.region or 'whole'})")
        argv = [
            "--chrom",
            self.options.chrom,
            "--ngs-bam",
            self.options.config.ngs_bam,
            "--tgs-bam",
            self.options.config.tgs_bam,
            "--tgs-fastq-mode",
            "bam",
            "--output-dir",
            str(self.out / "00_extract"),
            "--threads",
            str(self.options.threads),
        ]
        if self.options.region:
            argv.extend(["--region", self.options.region])
        if self.options.min_mean_q is not None:
            argv.extend(["--min-mean-q", str(self.options.min_mean_q)])
            self.log(f"TGS mean-Q filter: keep reads with mean Phred > {self.options.min_mean_q}")
        invoke(extract_main, argv)

    def step_stage1(self) -> None:
        self.log("Step 1: stage1 barcode/structure")
        self.log(
            f"  unique_best table (streamed ASAP): {self.unique_best_tsv} "
            f"[read_id,barcode,ref_barcode,raw_UMI,edit_distance]"
        )
        self.log(
            f"  mode={self.options.stage1_linker_method}/{self.options.stage1_search_mode} "
            f"window={self.options.stage1_window} sw_impl={self.options.stage1_sw_impl} "
            f"seed_impl={self.options.stage1_seed_impl} "
            f"processes={self.options.stage1_processes}"
        )
        self.log("  progress bar on stderr (install tqdm for richer bar: pip install tqdm)")
        argv = [
            "--tgs",
            str(self.chr_tgs_fq),
            "--barcodes",
            self.options.config.filtered_barcodes,
            "--config",
            str(self.options.config.path),
            "--output-prefix",
            str(self.out / "02_barcode" / f"{self.label}_stage1"),
            "--sample-name",
            self.sample_name,
            "--limit",
            str(self.options.stage1_limit),
            "--search-mode",
            self.options.stage1_search_mode,
            "--window",
            str(self.options.stage1_window),
            "--linker-method",
            self.options.stage1_linker_method,
            "--sw-impl",
            self.options.stage1_sw_impl,
            "--seed-impl",
            self.options.stage1_seed_impl,
            "--processes",
            str(self.options.stage1_processes),
            "--linker-edits",
            str(self.options.linker_edits),
            "--linker-total",
            str(self.options.linker_total_edits),
            "--linker-indels",
            str(self.options.linker_indels),
            "--middle-slop",
            str(self.options.middle_slop),
            "--min-polyt",
            str(self.options.min_polyt),
            "--max-segment-ed",
            str(self.options.max_segment_ed),
            "--max-total-ed",
            str(self.options.max_total_ed),
            "--unique-best-tsv",
            str(self.unique_best_tsv),
            "--gzip-level",
            "1",
            "--chunksize",
            "200",
        ]
        # Always single-pass emit: tags + trimmed + primer (avoids re-decompressing 90G).
        primer_json = self.out / "01_full_length" / f"{self.label}_primer_presence.summary.json"
        trim_tsv = self.out / "03_align" / f"{self.label}_trim.tsv"
        primer_json.parent.mkdir(parents=True, exist_ok=True)
        self.trimmed_fq.parent.mkdir(parents=True, exist_ok=True)
        emit_tags = (
            self.barcode_tags_tsv if self.options.tier1_only else self.barcode_tags_stage1_tsv
        )
        self.log("  single-pass downstream: barcode_tags + trimmed.fq + primer stats")
        argv.extend(
            [
                "--emit-downstream",
                "--barcode-tags-tsv",
                str(emit_tags),
                "--trimmed-fastq",
                str(self.trimmed_fq),
                "--trim-tsv",
                str(trim_tsv),
                "--primer-json",
                str(primer_json),
                "--cdna-orientation",
                self.options.cdna_orientation,
            ]
        )
        invoke(stage1_main, argv)

    def step_primer_stats(self) -> None:
        """Count Illumina / ISPCR presence on all input reads (no filtering)."""
        self.log("Step 1b: primer presence stats (count only)")
        orient = self.options.config.data.get("orientation") or {}
        primer_5 = str(orient.get("primer_5") or orient.get("pcr_front") or "")
        primer_3 = str(orient.get("primer_3") or orient.get("pcr_rear_ispcr_core") or "")
        out_dir = self.out / "01_full_length"
        out_dir.mkdir(parents=True, exist_ok=True)
        argv = [
            "--fastq",
            str(self.chr_tgs_fq),
            "--stage1",
            str(self.stage1_tsv),
            "--output-tsv",
            str(out_dir / f"{self.label}_primer_presence.tsv"),
            "--output-json",
            str(out_dir / f"{self.label}_primer_presence.summary.json"),
        ]
        if primer_5:
            argv.extend(["--primer-5", primer_5])
        if primer_3:
            argv.extend(["--primer-3", primer_3])
        if "max_edits" in orient:
            argv.extend(["--max-edits", str(int(orient["max_edits"]))])
        if "end_window" in orient:
            argv.extend(["--end-window", str(int(orient["end_window"]))])
        if self.options.stage1_limit and self.options.stage1_limit > 0:
            argv.extend(["--limit", str(self.options.stage1_limit)])
            self.log(f"  primer-stats limit={self.options.stage1_limit} (same as --stage1-limit)")
        invoke(primer_stats_main, argv)

    def step_full_length_qc(self) -> None:
        self.log("Step 1: full-length and chimera QC")
        orient = self.options.config.data.get("orientation") or {}
        primer_5 = str(orient.get("primer_5") or orient.get("pcr_front") or "")
        primer_3 = str(orient.get("primer_3") or orient.get("pcr_rear_ispcr_core") or "")
        argv = [
            "--stage1",
            str(self.stage1_tsv),
            "--fastq",
            str(self.chr_tgs_fq),
            "--output-prefix",
            str(self.out / "01_full_length" / self.label),
            "--chimera-prefix-bp",
            str(self.options.chimera_prefix_bp),
        ]
        if primer_5:
            argv.extend(["--primer-5", primer_5])
        if primer_3:
            argv.extend(["--primer-3", primer_3])
        # Match orientation end-window when present (QC uses search-window-bp).
        if "end_window" in orient:
            argv.extend(["--primer-search-window-bp", str(int(orient["end_window"]))])
        invoke(qc_main, argv)

    def step_tier2_realign(self) -> None:
        self.log("Step 2a: tier2 trim + minimap2 realign spans")
        invoke(
            tier2_realign_main,
            [
                "--stage1-tsv",
                str(self.stage1_tsv),
                "--tgs-fastq",
                str(self.chr_tgs_fq),
                "--reference-fasta",
                self.options.config.reference_fasta,
                "--output-prefix",
                str(self.tier2_realign_prefix),
                "--threads",
                str(self.options.threads),
            ],
        )

    def step_tier2_joint(self) -> None:
        self.log("Step 2b: tier2 joint rescue (filtered whitelist)")
        argv = [
            "--stage1-tsv",
            str(self.stage1_tsv),
            "--tgs-fastq",
            str(self.chr_tgs_fq),
            "--tgs-bam",
            str(self.chr_tgs_bam),
            "--ngs-bam",
            str(self.chr_ngs_bam),
            "--barcodes",
            self.options.config.filtered_barcodes,
            "--spans-tsv",
            f"{self.tier2_realign_prefix}.spans.tsv",
            "--output-prefix",
            str(self.tier2_joint_prefix),
            "--min-containment",
            str(self.options.min_containment),
            "--max-segment-ed",
            str(self.options.max_segment_ed),
            "--max-umi-ed",
            str(self.options.max_umi_ed),
            "--min-cell-margin",
            str(self.options.min_cell_margin),
        ]
        invoke(tier2_joint_main, argv)

    def step_tier3_raw(self) -> None:
        if not self.options.enable_tier3_raw:
            return
        self.log("Step 2c: tier3 raw whitelist joint rescue")
        invoke(
            tier3_raw_main,
            [
                "--stage1-tsv",
                str(self.stage1_tsv),
                "--tgs-fastq",
                str(self.chr_tgs_fq),
                "--tgs-bam",
                str(self.chr_tgs_bam),
                "--ngs-bam",
                str(self.chr_ngs_bam),
                "--raw-barcodes",
                self.options.config.raw_barcodes,
                "--filtered-barcodes",
                self.options.config.filtered_barcodes,
                "--tier2-joint-tsv",
                f"{self.tier2_joint_prefix}.tsv",
                "--spans-tsv",
                f"{self.tier2_realign_prefix}.spans.tsv",
                "--output-prefix",
                str(self.tier3_raw_prefix),
                "--min-containment",
                str(self.options.min_containment),
                "--max-segment-ed",
                str(self.options.max_segment_ed),
                "--max-umi-ed",
                str(self.options.max_umi_ed),
                "--min-cell-margin",
                str(self.options.min_cell_margin),
            ],
        )

    def step_patch_barcode_tags(self) -> None:
        """Apply tier2/tier3 CB onto Stage1-emitted tags (no FASTQ rescan)."""
        self.log("Step 2d: patch barcode tags CB from rescue (no FASTQ)")
        argv = [
            "--tags-in",
            str(self.barcode_tags_stage1_tsv),
            "--output-tsv",
            str(self.barcode_tags_tsv),
            "--output-json",
            str(self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.summary.json"),
            "--tier2-rescue",
            f"{self.tier2_joint_prefix}.tsv",
        ]
        if self.options.enable_tier3_raw:
            argv.extend(["--tier3-rescue", f"{self.tier3_raw_prefix}.tsv"])
        invoke(patch_tags_main, argv)

    def step_merge_barcode(self) -> None:
        self.log("Step 2d: merge barcode correction (CB = unique_best only)")
        argv = [
            "--stage1",
            str(self.stage1_tsv),
            "--fastq",
            str(self.chr_tgs_fq),
            "--output-tsv",
            str(self.barcode_tags_tsv),
            "--output-json",
            str(self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.summary.json"),
        ]
        if not self.options.tier1_only:
            argv.extend(["--tier2-rescue", f"{self.tier2_joint_prefix}.tsv"])
            if self.options.enable_tier3_raw:
                argv.extend(["--tier3-rescue", f"{self.tier3_raw_prefix}.tsv"])
        invoke(merge_main, argv)

    def step_trim(self) -> None:
        self.log(f"Step 3: trim cDNA for align (orientation={self.options.cdna_orientation})")
        orient = self.options.config.data.get("orientation") or {}
        primer_3 = str(orient.get("primer_3") or orient.get("pcr_rear_ispcr_core") or "")
        argv = [
            "--stage1",
            str(self.stage1_tsv),
            "--fastq",
            str(self.chr_tgs_fq),
            "--output-fastq",
            str(self.trimmed_fq),
            "--output-tsv",
            str(self.out / "03_align" / f"{self.label}_trim.tsv"),
            "--output-json",
            str(self.out / "03_align" / f"{self.label}_trim.summary.json"),
            "--cdna-orientation",
            self.options.cdna_orientation,
        ]
        if primer_3:
            argv.extend(["--primer-3", primer_3])
            if "max_edits" in orient:
                argv.extend(["--primer-3-max-edits", str(int(orient["max_edits"]))])
            if "end_window" in orient:
                argv.extend(["--primer-3-end-window", str(int(orient["end_window"]))])
        invoke(trim_main, argv)

    def step_minimap2(self) -> None:
        self.log("Step 3: build early barcode tags + minimap2 alignment")
        n = build_early_tags_sqlite(
            str(self.stage1_tsv),
            str(self.barcode_tags_tsv),
            self.early_tags_db,
        )
        self.log(f"Step 3: early-tags indexed {n} reads -> {self.early_tags_db}")
        run_minimap2_splice(
            reference_fasta=self.options.config.reference_fasta,
            trimmed_fastq=str(self.trimmed_fq),
            output_bam=str(self.align_bam),
            threads=self.options.threads,
            log_path=str(self.out / "03_align" / "minimap2.log"),
            reference_mmi=self.options.config.reference_mmi,
            build_mmi_if_missing=False,
            early_tags_db=str(self.early_tags_db),
        )

    def step_umi_cluster(self) -> None:
        self.log("Step 4a: UMI clustering")
        argv = [
            "--stage1",
            str(self.stage1_tsv),
            "--fastq",
            str(self.chr_tgs_fq),
            "--barcode-tags",
            str(self.barcode_tags_tsv),
            "--align-bam",
            str(self.align_bam),
            "--gtf",
            self.options.config.reference_gtf,
            "--output-tsv",
            str(self.all_tags_tsv),
            "--output-json",
            str(self.out / "04_umi_tags" / f"{self.label}_umi_cluster.summary.json"),
            "--tags-from-bam",
            "--output-ub-index",
            str(self.ub_index_db),
        ]
        if self.options.resume:
            argv.extend(["--resume", "--keep-tmpdir"])
        invoke(
            umi_main,
            argv,
        )

    def step_annotate_bam(self) -> None:
        self.log("Step 4b: annotate BAM tags (UB only; CB/UR already on BAM)")
        invoke(
            annotate_main,
            [
                "--input-bam",
                str(self.align_bam),
                "--ub-index",
                str(self.ub_index_db),
                "--output-bam",
                str(self.tagged_bam),
                "--summary",
                str(self.out / "04_umi_tags" / f"{self.label}_tagged.summary.json"),
                "--threads",
                str(self.options.threads),
            ],
        )

    @property
    def ub_corrections_db(self) -> Path:
        return self.out / "04_umi_tags" / "ub_corrections.sqlite"

    @property
    def gene_map_db(self) -> Path:
        return self.out / "04_umi_tags" / "gene_map.sqlite"

    @property
    def umi_fast_summary_json(self) -> Path:
        return self.out / "04_umi_tags" / "umi_fast.summary.json"

    @property
    def rescued_bam(self) -> Path:
        return self.out / "04_umi_tags" / f"{self.label}_tgs.tagged.tier2rescued.sorted.bam"

    def step_umi_fast(self) -> None:
        umi_dir = self.out / "04_umi_tags"
        scratch_root = Path(self.options.tmpdir) if self.options.tmpdir else (self.out / "tmp_umi")
        bam_stat = self.align_bam.stat()
        scratch_key = hashlib.sha256(json.dumps([
            self._resume_fingerprint(), str(self.align_bam.resolve()),
            bam_stat.st_size, bam_stat.st_mtime_ns,
        ]).encode()).hexdigest()[:24]
        tmp_dir = scratch_root / scratch_key
        tmp_dir.mkdir(parents=True, exist_ok=True)
        chrom_w = min(max(1, self.options.chrom_workers), max(1, self.options.threads))
        umi_w = min(max(1, self.options.umi_workers), max(1, self.options.threads))
        self.log(
            f"Step 4a: fast directional UMI + gene map (umi_threshold={self.options.umi_threshold}, "
            f"buckets={self.options.umi_buckets}, chrom_workers={chrom_w}, umi_workers={umi_w})"
        )
        argv = [
            "--align-bam",
            str(self.align_bam),
            "--gtf",
            self.options.config.reference_gtf,
            "--output-dir",
            str(umi_dir),
            "--tmpdir",
            str(tmp_dir),
            "--umi-threshold",
            str(self.options.umi_threshold),
            "--buckets",
            str(self.options.umi_buckets),
            "--chrom-workers",
            str(chrom_w),
            "--region-bp",
            str(self.options.region_bp),
            "--umi-workers",
            str(umi_w),
        ]
        if self.options.resume:
            argv.append("--resume")
        invoke(umi_fast_main, argv)

    def step_annotate_bam_fast(self) -> None:
        self.log("Step 4b: annotate BAM fast (CB/CR/CY/UR/UY + UB/GX/GN/XF)")
        invoke(
            annotate_fast_main,
            [
                "--input-bam",
                str(self.align_bam),
                "--ub-corrections",
                str(self.ub_corrections_db),
                "--gene-map",
                str(self.gene_map_db),
                "--output-bam",
                str(self.tagged_bam),
                "--summary",
                str(self.out / "04_umi_tags" / f"{self.label}_tagged.summary.json"),
                "--threads",
                str(self.options.threads),
                "--lookup-batch-size",
                "8000",
            ],
        )
        if not self.options.keep_tmp:
            tmp_dir = Path(self.options.tmpdir) if self.options.tmpdir else (self.out / "tmp_umi")
            if tmp_dir.exists() and tmp_dir.is_dir():
                shutil.rmtree(tmp_dir, ignore_errors=True)

    def step_post_bam_ngs_rescue(self) -> None:
        ngs_bams = list(self.options.ngs_bams)
        if not ngs_bams and self.options.config.ngs_bam:
            ngs_bams = [self.options.config.ngs_bam]
        if not ngs_bams:
            raise SystemExit("mode='ngs-rescue' requires --ngs-bam (or ngs.bam in config)")

        self.log(f"Step 5: post-BAM NGS Tier2 rescue ({self.options.rescue_mode}, n_ngs_bams={len(ngs_bams)})")
        if len(ngs_bams) == 1 and not self.options.region:
            ngs_bam_path = Path(ngs_bams[0])
        else:
            ngs_bam_path = self.out / "00_extract" / f"{self.label}.merged.ngs.bam"
            if self.options.region:
                merge_ngs_region(
                    ngs_bams,
                    self.options.region,
                    ngs_bam_path,
                    threads=self.options.threads,
                )
            else:
                import subprocess
                subprocess.run(
                    ["samtools", "merge", "-f", "-@", str(self.options.threads), str(ngs_bam_path), *ngs_bams],
                    check=True,
                )
                subprocess.run(["samtools", "index", "-@", str(self.options.threads), str(ngs_bam_path)], check=True)

        # Tier2 realign spans
        realign_spans = Path(f"{self.tier2_realign_prefix}.spans.tsv")
        invoke(
            tier2_realign_main,
            [
                "--stage1-tsv",
                str(self.stage1_tsv),
                "--tgs-fastq",
                str(self.chr_tgs_fq),
                "--reference-fasta",
                self.options.config.reference_fasta,
                "--output-prefix",
                str(self.tier2_realign_prefix),
                "--threads",
                str(self.options.threads),
            ],
        )

        if self.options.rescue_mode == "confidence":
            rescue_prefix = self.out / "02_barcode" / f"{self.label}_tier2_confidence"
            rescue_tsv = Path(f"{rescue_prefix}.tsv")
            invoke(
                tier2_confidence_main,
                [
                    "--stage1-tsv",
                    str(self.stage1_tsv),
                    "--tgs-fastq",
                    str(self.chr_tgs_fq),
                    "--ngs-bam",
                    str(ngs_bam_path),
                    "--barcodes",
                    self.options.config.filtered_barcodes,
                    "--tier2-bam",
                    f"{self.tier2_realign_prefix}.sorted.bam",
                    "--output-prefix",
                    str(rescue_prefix),
                    "--min-containment",
                    str(self.options.min_containment),
                    "--max-segment-ed",
                    str(self.options.max_segment_ed),
                    "--max-umi-ed",
                    str(self.options.max_umi_ed),
                    "--min-cell-margin",
                    str(self.options.min_cell_margin),
                ],
            )
        else:
            rescue_tsv = Path(f"{self.tier2_joint_prefix}.tsv")
            invoke(
                tier2_joint_main,
                [
                    "--stage1-tsv",
                    str(self.stage1_tsv),
                    "--tgs-fastq",
                    str(self.chr_tgs_fq),
                    "--tgs-bam",
                    str(self.tagged_bam),
                    "--ngs-bam",
                    str(ngs_bam_path),
                    "--barcodes",
                    self.options.config.filtered_barcodes,
                    "--spans-tsv",
                    str(realign_spans),
                    "--output-prefix",
                    str(self.tier2_joint_prefix),
                    "--min-containment",
                    str(self.options.min_containment),
                    "--max-segment-ed",
                    str(self.options.max_segment_ed),
                    "--max-umi-ed",
                    str(self.options.max_umi_ed),
                    "--min-cell-margin",
                    str(self.options.min_cell_margin),
                ],
            )

        from .merge_barcode_correction import load_tier2_rescue
        rescue_map = load_tier2_rescue(str(rescue_tsv))
        counts = patch_bam_cb(
            str(self.tagged_bam),
            str(self.rescued_bam),
            rescue_map,
            only_if_missing=True,
            threads=self.options.threads,
        )
        summary_path = self.out / "04_umi_tags" / f"{self.label}_tier2rescued.summary.json"
        summary_path.write_text(
            json.dumps(
                {
                    "status": "COMPLETED",
                    "rescue_mode": self.options.rescue_mode,
                    "input_bam": str(self.tagged_bam),
                    "tier2_rescue_tsv": str(rescue_tsv),
                    "output_bam": str(self.rescued_bam),
                    "counts": counts,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    def _summary_paths_for_this_run(self) -> list[Path]:
        """Step summary paths expected from the steps this run actually executes."""
        parts = [
            self.out / "00_extract/extract.summary.json",
            self.out / f"01_full_length/{self.label}_primer_presence.summary.json",
            self.out / f"02_barcode/{self.label}_stage1.summary.json",
            self.out / f"02_barcode/{self.label}_barcode_tags.realign.summary.json",
            self.out / f"03_align/{self.label}_trim.summary.json",
            (
                self.umi_fast_summary_json
                if self.options.umi_engine == "fast"
                else self.out / f"04_umi_tags/{self.label}_umi_cluster.summary.json"
            ),
            self.out / f"04_umi_tags/{self.label}_tagged.summary.json",
        ]
        if not self.options.tier1_only:
            parts[1:1] = [
                self.out / f"01_full_length/{self.label}.structure_qc.summary.json",
            ]
            # insert after stage1 / barcode_tags
            insert_at = next(
                i for i, p in enumerate(parts) if p.name.endswith("_barcode_tags.realign.summary.json")
            ) + 1
            extras = [
                self.out / f"02_barcode/{self.label}_tier2_realign.summary.json",
                self.out / f"02_barcode/{self.label}_tier2_joint_realign.summary.json",
            ]
            if self.options.enable_tier3_raw:
                extras.append(self.out / f"02_barcode/{self.label}_tier3_raw_joint.summary.json")
            parts[insert_at:insert_at] = extras
        if self.options.mode == "ngs-rescue":
            parts.append(self.out / f"04_umi_tags/{self.label}_tier2rescued.summary.json")
        return parts

    def _parameters_for_summary(self) -> dict:
        opt = self.options
        cfg = opt.config
        return {
            "sample_id": cfg.sample_id,
            "threads": opt.threads,
            "mode": opt.mode,
            "umi_engine": opt.umi_engine,
            "umi_threshold": opt.umi_threshold,
            "umi_buckets": opt.umi_buckets,
            "chrom_workers": opt.chrom_workers,
            "umi_workers": opt.umi_workers,
            "region_bp": opt.region_bp,
            "rescue_mode": opt.rescue_mode,
            "ngs_bams": list(opt.ngs_bams),
            "chemistry": cfg.data.get("chemistry", "custom"),
            "tier1_only": opt.tier1_only,
            "enable_tier3_raw": opt.enable_tier3_raw,
            "chrom": opt.chrom,
            "region": opt.region,
            "sample_name": opt.sample_name,
            "min_containment": opt.min_containment,
            "max_segment_ed": opt.max_segment_ed,
            "max_total_ed": opt.max_total_ed,
            "max_umi_ed": opt.max_umi_ed,
            "min_cell_margin": opt.min_cell_margin,
            "linker_edits": opt.linker_edits,
            "linker_total_edits": opt.linker_total_edits,
            "linker_indels": opt.linker_indels,
            "middle_slop": opt.middle_slop,
            "min_polyt": opt.min_polyt,
            "stage1_limit": opt.stage1_limit,
            "chimera_prefix_bp": opt.chimera_prefix_bp,
            "min_mean_q": opt.min_mean_q,
            "stage1_search_mode": opt.stage1_search_mode,
            "stage1_window": opt.stage1_window,
            "stage1_linker_method": opt.stage1_linker_method,
            "stage1_sw_impl": opt.stage1_sw_impl,
            "stage1_seed_impl": opt.stage1_seed_impl,
            "stage1_processes": opt.stage1_processes,
            "cdna_orientation": opt.cdna_orientation,
            "resume": opt.resume,
            "config_barcode": cfg.barcode,
            "config_linker": cfg.linker,
            "config_pattern": cfg.data.get("pattern"),
            "config_stage1": cfg.data.get("stage1"),
            "config_orientation": cfg.data.get("orientation"),
            "config_trim": cfg.data.get("trim"),
        }

    def _inputs_for_summary(self) -> dict:
        cfg = self.options.config
        return {
            "config_path": str(cfg.path),
            "reference_fasta": cfg.reference_fasta,
            "reference_gtf": cfg.reference_gtf,
            "filtered_barcodes": cfg.filtered_barcodes,
            "raw_barcodes": cfg.raw_barcodes,
            "ngs_bam": cfg.ngs_bam,
            "tgs_bam": cfg.tgs_bam,
            "tgs_fastq": cfg.tgs_fastq,
        }

    def write_summary(self) -> Path:
        self.log("Writing pipeline summary")
        parts = self._summary_paths_for_this_run()
        # Only accept summaries written during this run (avoid mixing stale files
        # when reusing an output directory, e.g. re-run tier1-only over a full run).
        started_ts = self.run_started_at.timestamp() - 2.0  # small clock skew allowance
        finished_at = datetime.now(timezone.utc)

        summary = {
            "status": "ANALYZED_EXPLORATORY",
            "label": self.label,
            "sample_name": self.sample_name,
            "region": self.options.region or self.options.chrom,
            "tier1_only": self.options.tier1_only,
            "resume": self.options.resume,
            "output_dir": str(self.out),
            "config_path": str(self.options.config.path),
            "run_started_at": self.run_started_at.isoformat(),
            "run_finished_at": finished_at.isoformat(),
            "parameters": self._parameters_for_summary(),
            "inputs": self._inputs_for_summary(),
            "outputs": {
                "unique_best_tsv": str(self.unique_best_tsv),
                "barcode_tags": str(self.barcode_tags_tsv),
                "align_bam": str(self.align_bam),
                "tagged_bam": str(self.tagged_bam),
            },
            "unique_best_tsv": str(self.unique_best_tsv),
            "barcode_tags": str(self.barcode_tags_tsv),
            "tagged_bam": str(self.tagged_bam),
            "align_bam": str(self.align_bam),
            "steps": {},
            "steps_skipped_stale_or_missing": [],
        }
        for path in parts:
            if not path.exists():
                summary["steps_skipped_stale_or_missing"].append(
                    {"path": str(path), "reason": "missing"}
                )
                continue
            if not self.options.resume and path.stat().st_mtime < started_ts:
                summary["steps_skipped_stale_or_missing"].append(
                    {"path": str(path), "reason": "stale_from_previous_run"}
                )
                continue
            summary["steps"][path.name] = json.loads(path.read_text(encoding="utf-8"))
        report = self.out / "pipeline.summary.json"
        report.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        html_path = self.out / "pipeline.report.html"
        write_html_report(summary, html_path)
        self.log(f"HTML report: {html_path}")
        print(
            json.dumps(
                {
                    "written": str(report),
                    "html_report": str(html_path),
                    "steps": len(summary["steps"]),
                    "skipped": len(summary["steps_skipped_stale_or_missing"]),
                },
                indent=2,
            )
        )
        return report

    def run(self) -> Path:
        extract_outputs = [self.chr_tgs_fq]
        if not self.options.tier1_only:
            extract_outputs.extend(
                [
                    self.chr_ngs_bam,
                    self.chr_tgs_bam,
                    self.out / "00_extract" / "extract.summary.json",
                ]
            )
        self._run_step("00_extract", extract_outputs, self.step_extract)

        primer_json = self.out / "01_full_length" / f"{self.label}_primer_presence.summary.json"
        trim_tsv = self.out / "03_align" / f"{self.label}_trim.tsv"
        emit_tags = (
            self.barcode_tags_tsv if self.options.tier1_only else self.barcode_tags_stage1_tsv
        )
        self._run_step(
            "01_stage1",
            [self.stage1_tsv, self.unique_best_tsv, emit_tags, self.trimmed_fq, trim_tsv, primer_json],
            self.step_stage1,
        )
        # Single-pass Stage1 already wrote primer/tags/trimmed; skip FASTQ re-scans.
        skip_fq_rescans = emit_tags.exists() and self.trimmed_fq.exists()
        if skip_fq_rescans:
            self.log("Step 1b/trim/merge-from-FQ: skipped (produced in stage1 single-pass)")
        else:
            self.step_primer_stats()
        if not self.options.tier1_only:
            # FL-QC lockstep reuses stage1 primer columns (no second primer search).
            self._run_step(
                "01_full_length_qc",
                [
                    self.out / "01_full_length" / f"{self.label}.structure_qc.tsv",
                    self.out / "01_full_length" / f"{self.label}.structure_qc.summary.json",
                ],
                self.step_full_length_qc,
            )
            self._run_step(
                "02_tier2_realign",
                [
                    Path(f"{self.tier2_realign_prefix}.spans.tsv"),
                    Path(f"{self.tier2_realign_prefix}.summary.json"),
                ],
                self.step_tier2_realign,
            )
            self._run_step(
                "02_tier2_joint",
                [
                    Path(f"{self.tier2_joint_prefix}.tsv"),
                    Path(f"{self.tier2_joint_prefix}.summary.json"),
                ],
                self.step_tier2_joint,
            )
            if self.options.enable_tier3_raw:
                self._run_step(
                    "02_tier3_raw",
                    [
                        Path(f"{self.tier3_raw_prefix}.tsv"),
                        Path(f"{self.tier3_raw_prefix}.summary.json"),
                    ],
                    self.step_tier3_raw,
                )
            if skip_fq_rescans:
                self._run_step(
                    "02_barcode_tags",
                    [
                        self.barcode_tags_tsv,
                        self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.summary.json",
                    ],
                    self.step_patch_barcode_tags,
                )
            else:
                self._run_step(
                    "02_barcode_tags",
                    [
                        self.barcode_tags_tsv,
                        self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.summary.json",
                    ],
                    self.step_merge_barcode,
                )
        elif not skip_fq_rescans:
            self._run_step(
                "02_barcode_tags",
                [
                    self.barcode_tags_tsv,
                    self.out / "02_barcode" / f"{self.label}_barcode_tags.realign.summary.json",
                ],
                self.step_merge_barcode,
            )
        if not skip_fq_rescans:
            self._run_step(
                "03_trim",
                [
                    self.trimmed_fq,
                    self.out / "03_align" / f"{self.label}_trim.tsv",
                    self.out / "03_align" / f"{self.label}_trim.summary.json",
                ],
                self.step_trim,
            )
        self._run_step(
            "03_minimap2",
            [self.align_bam, Path(f"{self.align_bam}.bai"), self.early_tags_db],
            self.step_minimap2,
        )
        if self.options.umi_engine == "fast":
            self._run_step(
                "04_umi_fast",
                [
                    self.ub_corrections_db,
                    self.gene_map_db,
                    self.umi_fast_summary_json,
                ],
                self.step_umi_fast,
            )
            self._run_step(
                "04_annotate_bam_fast",
                [
                    self.tagged_bam,
                    Path(f"{self.tagged_bam}.bai"),
                    self.out / "04_umi_tags" / f"{self.label}_tagged.summary.json",
                ],
                self.step_annotate_bam_fast,
            )
        else:
            self._run_step(
                "04_umi_cluster",
                [
                    self.all_tags_tsv,
                    self.ub_index_db,
                    self.out / "04_umi_tags" / f"{self.label}_umi_cluster.summary.json",
                ],
                self.step_umi_cluster,
            )
            self._run_step(
                "04_annotate_bam",
                [
                    self.tagged_bam,
                    Path(f"{self.tagged_bam}.bai"),
                    self.out / "04_umi_tags" / f"{self.label}_tagged.summary.json",
                ],
                self.step_annotate_bam,
            )
        if self.options.mode == "ngs-rescue":
            self._run_step(
                "05_post_bam_ngs_rescue",
                [
                    self.rescued_bam,
                    Path(f"{self.rescued_bam}.bai"),
                    self.out / "04_umi_tags" / f"{self.label}_tier2rescued.summary.json",
                ],
                self.step_post_bam_ngs_rescue,
            )
        report = self.write_summary()
        self.log(f"Pipeline complete: {self.out}")
        return report
