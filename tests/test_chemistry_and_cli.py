from pathlib import Path

from singleron_tgs_single_cell.chemistry import (
    CHEMISTRIES,
    CHEMISTRY_DATA_DIR,
    FLV_V2_PREFIX_LINKER,
    LINKER_PAIRS_16BP,
    PRIMER_3_ISPCR,
    PRIMER_5_FULL_R1,
    PRIMER_5_SHORT_R1,
    build_runtime_config,
    detect_chemistry,
    resolve_chemistry_name,
    revcomp,
)
from singleron_tgs_single_cell.cli import _prepare_run_config, build_parser
from singleron_tgs_single_cell.structure_coords import offsets_after_b_end


def _first_bc(rel: str) -> str:
    p = CHEMISTRY_DATA_DIR / rel
    for line in p.read_text(encoding="utf-8").splitlines():
        if line.strip():
            return line.strip()
    raise RuntimeError(f"empty {p}")


def _write_fq(path: Path, seqs: list[str]) -> None:
    lines = []
    for i, s in enumerate(seqs):
        lines.extend([f"@r{i}", s, "+", "I" * len(s)])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_all_singleron_chemistries_and_aliases_registered():
    for expected in (
        "GEXSCOPE-V1",
        "GEXSCOPE-V2",
        "GEXSCOPE-V3",
        "GEXSCOPE-MicroBead",
        "flv_rna",
        "flv_rna-V2",
        "flv",
        "flv-V2",
        "space-ffpe",
        "space-ffpe-V1.1",
        "space-ff",
        "bulk_rna-V1",
        "bulk_rna-V2",
        "bulk_rna-V3",
        "bulk_rna-V3-384",
        "bulk_vdj",
        "bulk_rna-bulk_vdj_match",
    ):
        assert expected in CHEMISTRIES
    assert resolve_chemistry_name("scopeV2.1.0") == "GEXSCOPE-V1"
    assert resolve_chemistry_name("scopeV2.2.1") == "GEXSCOPE-V2"
    assert resolve_chemistry_name("scopeV3.0.1") == "GEXSCOPE-V3"
    assert resolve_chemistry_name("scopeV1") == "GEXSCOPE-MicroBead"


def test_auto_detect_gexscope_v1_full_r1(tmp_path: Path):
    bc = _first_bc("GEXSCOPE-V1/bc.txt")
    la, lb = LINKER_PAIRS_16BP[0]["a"], LINKER_PAIRS_16BP[0]["b"]
    read = PRIMER_5_FULL_R1 + bc + la + bc + lb + bc + "C" + "ACGTACGTACGT" + "T" * 18 + "A" * 60 + revcomp(PRIMER_3_ISPCR)
    fq = tmp_path / "v1.fq"
    wl = tmp_path / "wl.tsv"
    _write_fq(fq, [read, revcomp(read)] * 25)
    wl.write_text(f"{bc}_{bc}_{bc}\n", encoding="utf-8")
    res = detect_chemistry(fq, wl, max_reads=100)
    assert res.chemistry == "GEXSCOPE-V1"
    assert res.cb_lengths == [8, 8, 8]
    assert res.primer_5 == PRIMER_5_FULL_R1
    assert res.confidence == "high"
    assert not res.warnings


def test_auto_detect_gexscope_v2_short_pcr_r1(tmp_path: Path):
    b1 = _first_bc("GEXSCOPE-V2/bc1.txt")
    b2 = _first_bc("GEXSCOPE-V2/bc2.txt")
    b3 = _first_bc("GEXSCOPE-V2/bc3.txt")
    la, lb = LINKER_PAIRS_16BP[3]["a"], LINKER_PAIRS_16BP[3]["b"]
    read = PRIMER_5_SHORT_R1 + b1 + la + b2 + lb + b3 + "C" + "ACGTACGTACGT" + "T" * 18 + "G" * 80
    fq = tmp_path / "v2_pcr.fq"
    wl = tmp_path / "wl.tsv"
    _write_fq(fq, [read, revcomp(read)] * 25)
    wl.write_text(f"{b1}_{b2}_{b3}\n", encoding="utf-8")
    res = detect_chemistry(fq, wl, max_reads=100)
    assert res.chemistry == "GEXSCOPE-V2"
    assert res.cb_lengths == [9, 9, 9]
    assert res.primer_5 == PRIMER_5_SHORT_R1
    assert res.primer_5_type == "short_pcr_r1_13bp"
    assert res.confidence == "high"


def test_auto_detect_gexscope_v3_and_flv_rna_v2(tmp_path: Path):
    b1 = _first_bc("GEXSCOPE-V3/bc1.txt")
    b2 = _first_bc("GEXSCOPE-V3/bc2.txt")
    b3 = _first_bc("GEXSCOPE-V3/bc3.txt")
    # GEXSCOPE-V3 with 2bp stagger offset
    read_v3 = PRIMER_5_FULL_R1 + "AT" + b1 + "ACGATG" + b2 + "CATAGT" + b3 + "C" + "ACGTACGTACGT" + "T" * 18 + "C" * 60
    fq_v3 = tmp_path / "v3.fq"
    _write_fq(fq_v3, [read_v3] * 30)
    res_v3 = detect_chemistry(fq_v3, max_reads=50)
    assert res_v3.chemistry == "GEXSCOPE-V3"
    assert res_v3.spacer_length == 1

    # flv_rna-V2 with L18 prefix linker
    read_flv = PRIMER_5_FULL_R1 + FLV_V2_PREFIX_LINKER + b1 + "ACGATG" + b2 + "CATAGT" + b3 + "ACGTACGTACGT" + "T" * 18 + "C" * 60
    fq_flv = tmp_path / "flv_v2.fq"
    _write_fq(fq_flv, [read_flv] * 30)
    res_flv = detect_chemistry(fq_flv, max_reads=50)
    assert res_flv.chemistry == "flv_rna-V2"
    assert res_flv.spacer_length == 0


def test_spacer_length_zero_and_one():
    row1 = {"cb3": "ACGTACGTA", "spacer": "C", "umi": "ACGTACGTACGT"}
    row0 = {"cb3": "ACGTACGTA", "spacer": "", "umi": "ACGTACGTACGT"}
    assert offsets_after_b_end(row1) == (10, 22, 22, 22)
    assert offsets_after_b_end(row0) == (9, 21, 21, 21)


def test_cli_defaults_and_overrides():
    parser = build_parser()
    ns = parser.parse_args(
        [
            "run",
            "--tgs-fastq", "a.fq.gz",
            "--whitelist", "wl.tsv.gz",
            "--ref-fasta", "ref.fa",
            "--gtf", "genes.gtf",
            "--outdir", "out",
        ]
    )
    assert ns.mode == "tgs-fast"
    assert ns.chemistry is None
    assert ns.umi_engine == "fast"
    cfg = build_runtime_config(
        chemistry="GEXSCOPE-V2",
        tgs_fastq="a.fq.gz",
        whitelist="wl.tsv.gz",
        ref_fasta="ref.fa",
        gtf="genes.gtf",
    )
    assert cfg["barcode"]["max_segment_ed"] == 2
    assert cfg["barcode"]["max_total_ed"] == 5

    ns2 = parser.parse_args(
        [
            "run",
            "--mode", "ngs-rescue",
            "--chemistry", "GEXSCOPE-V3",
            "--max-segment-ed", "1",
            "--max-total-ed", "3",
            "--ngs-bam", "n.bam",
            "--tgs-fastq", "a.fq.gz",
            "--whitelist", "wl.tsv.gz",
            "--ref-fasta", "ref.fa",
            "--gtf", "genes.gtf",
            "--outdir", "out",
        ]
    )
    assert ns2.mode == "ngs-rescue"
    assert ns2.chemistry == "GEXSCOPE-V3"
    assert ns2.max_segment_ed == 1
    assert ns2.max_total_ed == 3


def test_json_chemistry_and_detected_primer_precedence(tmp_path):
    import json

    bcs = [_first_bc(f"GEXSCOPE-V2/bc{i}.txt") for i in range(1, 4)]
    pair = LINKER_PAIRS_16BP[3]
    seq = (PRIMER_5_SHORT_R1 + bcs[0] + pair["a"] + bcs[1] + pair["b"] + bcs[2]
           + "C" + "ACGTACGTACGT" + "T" * 18 + "G" * 80)
    fq = tmp_path / "reads.fq"
    _write_fq(fq, [seq] * 30)
    whitelist = tmp_path / "whitelist"
    whitelist.write_text("_".join(bcs) + "\n")
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({"chemistry": "GEXSCOPE-V1"}))
    args = ["run", "--config", str(config_path), "--tgs-fastq", str(fq),
            "--whitelist", str(whitelist), "--ref-fasta", "ref.fa",
            "--gtf", "ref.gtf", "--outdir", str(tmp_path / "out")]

    cfg, detection = _prepare_run_config(build_parser().parse_args(args))
    assert cfg.data["chemistry"] == "GEXSCOPE-V1"
    assert detection is None
    cfg, detection = _prepare_run_config(build_parser().parse_args(args + ["--chemistry", "auto"]))
    assert cfg.data["chemistry"] == "GEXSCOPE-V2"
    assert cfg.data["orientation"]["primer_5"] == detection["primer_5"] == PRIMER_5_SHORT_R1
