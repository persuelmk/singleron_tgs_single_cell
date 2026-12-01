from singleron_tgs_single_cell import __version__
from singleron_tgs_single_cell.config import SampleConfig
from singleron_tgs_single_cell.pipeline import make_label


def test_version():
    assert __version__ == "0.2.0"


def test_make_label():
    assert make_label("chr1", None) == "chr1"
    assert make_label("chr1", "chr1:3000001-13000000") == "chr1_3000001_13000000"


def test_current_linker_threshold_defaults():
    from singleron_tgs_single_cell.pipeline import PipelineOptions
    from singleron_tgs_single_cell.tgs_barcode_stage1 import (
        DEFAULT_LINKER_EDITS,
        DEFAULT_LINKER_INDELS,
        DEFAULT_LINKER_TOTAL_EDITS,
    )

    assert (DEFAULT_LINKER_EDITS, DEFAULT_LINKER_INDELS, DEFAULT_LINKER_TOTAL_EDITS) == (3, 3, 6)
    fields = PipelineOptions.__dataclass_fields__
    assert fields["linker_edits"].default == 3
    assert fields["linker_indels"].default == 3
    assert fields["linker_total_edits"].default == 6


def test_load_example_config():
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "configs" / "example.mia_c57_testis.json"
    cfg = SampleConfig.load(path)
    assert cfg.sample_id
    assert cfg.reference_fasta
    assert cfg.reference_gtf
    assert cfg.ngs_bam
    assert cfg.filtered_barcodes
    assert cfg.tgs_bam


def test_gene_assignment_uses_unique_maximum_exonic_overlap():
    from singleron_tgs_single_cell.tgs_umi_cluster import assign_gene

    aln = {"chrom": "chr1", "blocks": [(100, 120), (200, 220)], "strand": "+"}
    exon_index = {
        ("chr1", 0): {
            (100, 120, "geneA", "A", "+"),
            (100, 110, "geneA", "A", "+"),  # transcript duplicate must not inflate overlap
            (205, 215, "geneB", "B", "+"),
        }
    }
    result = assign_gene(aln, exon_index)
    assert result["status"] == "assigned"
    assert result["gene"] == "geneA"
    assert result["overlap_bp"] == 20


def test_gene_assignment_requires_matching_strand():
    from singleron_tgs_single_cell.tgs_umi_cluster import assign_gene

    # Opposite-strand gene has more exon overlap but must be ignored.
    aln = {"chrom": "chr1", "blocks": [(100, 130)], "strand": "+"}
    exon_index = {
        ("chr1", 0): {
            (100, 110, "genePlus", "P", "+"),   # 10 bp
            (100, 130, "geneMinus", "M", "-"),  # 30 bp but wrong strand
        }
    }
    result = assign_gene(aln, exon_index)
    assert result["status"] == "assigned"
    assert result["gene"] == "genePlus"
    assert result["overlap_bp"] == 10


def test_gene_assignment_does_not_cluster_exact_ties():
    from singleron_tgs_single_cell.tgs_umi_cluster import assign_gene

    aln = {"chrom": "chr1", "blocks": [(100, 110)], "strand": "+"}
    exon_index = {
        ("chr1", 0): {
            (100, 110, "geneA", "A", "+"),
            (100, 110, "geneB", "B", "+"),
        }
    }
    result = assign_gene(aln, exon_index)
    assert result["status"] == "ambiguous_gene"
    assert result["gene"] == ""


def test_directional_umi_clustering_is_input_order_invariant():
    from itertools import permutations

    from singleron_tgs_single_cell.tgs_umi_cluster import cluster_umis

    # AAAA (4 reads) absorbs AAAT (1); CCCC remains a separate molecule.
    values = ["AAAA", "AAAA", "AAAA", "AAAA", "AAAT", "CCCC"]
    expected = {"AAAA": "AAAA", "AAAT": "AAAA", "CCCC": "CCCC"}
    observed = {
        tuple(sorted(cluster_umis(list(order), threshold=1).items()))
        for order in permutations(values)
    }
    assert observed == {tuple(sorted(expected.items()))}


def test_directional_umi_equal_count_tie_is_deterministic():
    from singleron_tgs_single_cell.tgs_umi_cluster import cluster_umis

    assert cluster_umis(["AAAT", "AAAA"], threshold=1) == {
        "AAAA": "AAAA",
        "AAAT": "AAAA",
    }


def test_tgs_span_index_keeps_long_overlapping_interval():
    """Nested long span must not be dropped when a short non-overlap sits later."""
    from singleron_tgs_single_cell.tier2_shared import TgsSpanIndex

    index = TgsSpanIndex(
        {
            "long": ("chr1", 0, 1000),
            "short": ("chr1", 90, 100),
        }
    )
    hits = index.query("chr1", 500, 600)
    assert "long" in hits
    assert "short" not in hits


def test_tgs_span_index_basic_overlap_and_miss():
    from singleron_tgs_single_cell.tier2_shared import TgsSpanIndex

    index = TgsSpanIndex(
        {
            "a": ("chr1", 0, 50),
            "b": ("chr1", 40, 80),
            "c": ("chr1", 100, 120),
        }
    )
    assert set(index.query("chr1", 45, 55)) == {"a", "b"}
    assert index.query("chr1", 200, 210) == []


def test_whitelist_normalizes_compact_and_segmented_cell_ids(tmp_path):
    from singleron_tgs_single_cell.tier2_shared import whitelist

    path = tmp_path / "barcodes.tsv"
    path.write_text(
        "AAAAAAAACCCCCCCCGGGGGGGG-1\n"
        "AAAAAAAA_CCCCCCCC_GGGGGGGG\n"
        "AAAAAAAA_CCCCCCCC_GGGGGGGG\n",
        encoding="utf-8",
    )
    # Same cell in compact + segmented + duplicate → keep first only
    assert whitelist(str(path)) == [
        ("AAAAAAAA_CCCCCCCC_GGGGGGGG", "AAAAAAAA", "CCCCCCCC", "GGGGGGGG"),
    ]


def test_whitelist_auto_detects_9bp_segments(tmp_path):
    from singleron_tgs_single_cell.barcode_format import parse_cr
    from singleron_tgs_single_cell.tier2_shared import whitelist

    path = tmp_path / "barcodes9.tsv"
    path.write_text(
        "AAATTTGGG_CCCGGGTTT_AAACCCGGG\n"
        "AAATTTGGGCCCGGGTTTAAACCCGGG\n",
        encoding="utf-8",
    )
    rows = whitelist(str(path))  # no cb_len — infer 9
    assert len(rows) == 1
    assert len(rows[0][1]) == 9
    assert parse_cr("AAATTTGGG_CCCGGGTTT_AAACCCGGG") == (
        "AAATTTGGG",
        "CCCGGGTTT",
        "AAACCCGGG",
    )
    assert parse_cr("AAATTTGGGCCCGGGTTTAAACCCGGG") == (
        "AAATTTGGG",
        "CCCGGGTTT",
        "AAACCCGGG",
    )


def test_stage1_load_whitelist_dedupes(tmp_path):
    from singleron_tgs_single_cell.tgs_barcode_stage1 import load_whitelist

    path = tmp_path / "barcodes.tsv"
    path.write_text(
        "AAATTTGGG_CCCGGGTTT_AAACCCGGG\n"
        "AAATTTGGG_CCCGGGTTT_AAACCCGGG\n"
        "AAATTTGGGCCCGGGTTTAAACCCGGG\n",
        encoding="utf-8",
    )
    rows = load_whitelist(str(path), cb_len=9)
    assert len(rows) == 1
    assert rows[0][0] == "AAATTTGGG_CCCGGGTTT_AAACCCGGG"
    assert load_whitelist.last_stats["n_duplicates_removed"] == 2


def test_match_cells_inverted_matches_bruteforce():
    """Inverted-index union must equal full whitelist scan (incl. tier2/tier3)."""
    from singleron_tgs_single_cell.tgs_barcode_stage1 import (
        build_whitelist_index,
        lev,
        match_cells,
    )

    whitelist = [
        ("AAAAAAAAA_CCCCCCCCC_GGGGGGGGG", "AAAAAAAAA", "CCCCCCCCC", "GGGGGGGGG"),
        ("AAAAAAAAA_CCCCCCCCC_TTTTTTTTT", "AAAAAAAAA", "CCCCCCCCC", "TTTTTTTTT"),
        ("AAAAAAAAT_CCCCCCCCC_GGGGGGGGG", "AAAAAAAAT", "CCCCCCCCC", "GGGGGGGGG"),
        ("GGGGGGGGG_TTTTTTTTT_AAAAAAAAA", "GGGGGGGGG", "TTTTTTTTT", "AAAAAAAAA"),
    ]
    wl = build_whitelist_index(whitelist)
    queries = [
        ("AAAAAAAAA", "CCCCCCCCC", "GGGGGGGGG"),  # exact tier1
        ("AAAAAAAAA", "CCCCCCCCC", "NNNNNNNNN"),  # two-seg tier2
        ("AAAAAAAAA", "NNNNNNNNN", "NNNNNNNNN"),  # one-seg tier3
        ("AAAAAAAAG", "CCCCCCCCC", "GGGGGGGGT"),  # edits
        ("NNNNNNNNN", "NNNNNNNNN", "NNNNNNNNN"),  # none
    ]

    def brute(cbs, max_segment_ed=2, max_total_ed=5):
        unique = [sorted({row[i + 1] for row in whitelist}) for i in range(3)]
        near = []
        for i, cb in enumerate(cbs):
            dmap = {}
            for x in unique[i]:
                distance = lev(cb, x, max_segment_ed)
                if distance <= max_segment_ed:
                    dmap[x] = distance
            near.append(dmap)
        out = []
        sentinel = max_segment_ed + 1
        for cell, x, y, z in whitelist:
            ds = (near[0].get(x, sentinel), near[1].get(y, sentinel), near[2].get(z, sentinel))
            support = sum(d <= max_segment_ed for d in ds)
            total = sum(d for d in ds if d <= max_segment_ed)
            if support and total <= max_total_ed:
                exact = sum(d == 0 for d in ds)
                maxd = max(d for d in ds if d <= max_segment_ed)
                out.append(((-support, total, -exact, maxd), cell, ds, support, total, exact, maxd))
        out.sort(key=lambda item: (item[0], item[1]))
        return out

    for cbs in queries:
        assert match_cells(cbs, wl) == brute(cbs)


def test_indexed_candidates_find_two_segment_match():
    from singleron_tgs_single_cell.tier2_shared import build_segment_index, candidates_indexed

    cells = [
        ("AAAAAAAA_CCCCCCCC_GGGGGGGG", "AAAAAAAA", "CCCCCCCC", "GGGGGGGG"),
        ("AAAAAAAT_CCCCCCCC_TTTTTTTT", "AAAAAAAT", "CCCCCCCC", "TTTTTTTT"),
    ]
    index, _ = build_segment_index(cells)
    found, bad = candidates_indexed(
        index, ("AAAAAAAG", "CCCCCCCC", "NNNNNNNN"), (1, 0, 99), max_ed=2
    )
    assert bad == 2
    assert found == {cells[0][0], cells[1][0]}


def test_validation_summaries_exist():
    from pathlib import Path
    import json

    root = Path(__file__).resolve().parents[1] / "docs" / "validation"
    for name in (
        "chr1_10mb_2026-09-06.summary.json",
        "pilot_chr1_1mb_2026-09-05.summary.json",
        "testis_first200_adapter_2026-09-04.summary.json",
    ):
        data = json.loads((root / name).read_text(encoding="utf-8"))
        assert data["status"] == "ANALYZED_EXPLORATORY"


def test_full_length_and_chimera_are_independent_flags():
    from singleron_tgs_single_cell.tgs_full_length_qc import (
        DEFAULT_PRIMER_3,
        DEFAULT_PRIMER_5,
        classify_row,
        revcomp,
    )

    p5, p3 = DEFAULT_PRIMER_5, DEFAULT_PRIMER_3
    cassette = (
        "A" * 8
        + "ATCCACGTGCTTGAGA"
        + "A" * 8
        + "TCAGCATGCGGCTACG"
        + "A" * 8
        + "N"
        + "N" * 12
        + "T" * 18
    )
    mid = "G" * 80

    # Both primers → full_length (structure_pass), not chimera.
    seq_fl = p5 + cassette + mid + p3
    cat, _, _, gap, _, _, is_ch = classify_row(
        {
            "reason": "",
            "structure_status": "pass",
            "orientation": "forward",
            "cassette_start": str(len(p5)),
        },
        seq_fl,
        50,
    )
    assert cat == "full_length" and gap == 0 and is_ch == 0

    # Both primers + large junk → still full_length AND is_chimera.
    junk = "C" * 200
    seq_both_junk = p5 + junk + cassette + mid + p3
    cat2, _, _, gap2, _, _, is_ch2 = classify_row(
        {
            "reason": "",
            "structure_status": "pass",
            "orientation": "forward",
            "cassette_start": str(len(p5) + len(junk)),
        },
        seq_both_junk,
        50,
    )
    assert cat2 == "full_length" and gap2 == 200 and is_ch2 == 1

    # Both primers with structure FAIL / no linker → still full_length.
    cat_nl, _, _, _, _, _, is_ch_nl = classify_row(
        {
            "reason": "no_valid_linker_pair",
            "structure_status": "",
            "orientation": "",
            "cassette_start": "",
        },
        seq_fl,
        50,
    )
    assert cat_nl == "full_length" and is_ch_nl == 0

    cat_fail, _, _, _, _, _, is_ch_fail = classify_row(
        {
            "reason": "no_filtered_barcode_candidate",
            "structure_status": "fail",
            "orientation": "forward",
            "cassette_start": str(len(p5)),
        },
        seq_fl,
        50,
    )
    assert cat_fail == "full_length" and is_ch_fail == 0

    # RC raw with empty orientation still finds both primers (ISP primers are
    # RC of each other, so either frame can score both; category must be FL).
    cat_rc, _, _, _, _, _, _ = classify_row(
        {
            "reason": "no_valid_linker_pair",
            "structure_status": "",
            "orientation": "",
            "cassette_start": "",
        },
        revcomp(seq_fl),
        50,
    )
    assert cat_rc == "full_length"

    # Missing primers + large cassette offset → chimera.
    cat_ch, _, _, gap_ch, _, _, is_ch_only = classify_row(
        {
            "reason": "",
            "structure_status": "pass",
            "orientation": "forward",
            "cassette_start": "200",
        },
        cassette + mid,
        50,
    )
    assert cat_ch == "chimera" and gap_ch == 200 and is_ch_only == 1

    # Missing primers + small offset → not_both_primers.
    cat3, _, _, _, _, _, is_ch3 = classify_row(
        {
            "reason": "",
            "structure_status": "pass",
            "orientation": "forward",
            "cassette_start": "0",
        },
        cassette + mid,
        50,
    )
    assert cat3 == "not_both_primers" and is_ch3 == 0


def test_pipeline_resume_skips_only_valid_checkpoint(tmp_path):
    from singleron_tgs_single_cell.config import SampleConfig
    from singleron_tgs_single_cell.pipeline import PipelineOptions, PipelineRunner

    inputs = {}
    for name in ("ref.fa", "genes.gtf", "barcodes.tsv", "reads.fq"):
        path = tmp_path / name
        path.write_text(name, encoding="utf-8")
        inputs[name] = path
    cfg_path = tmp_path / "sample.json"
    cfg_path.write_text("{}", encoding="utf-8")
    config = SampleConfig(
        path=cfg_path,
        data={
            "sample_id": "resume-test",
            "reference_genome_fasta": str(inputs["ref.fa"]),
            "reference_annotation_gtf": str(inputs["genes.gtf"]),
            "ngs": {"filtered_barcodes": str(inputs["barcodes.tsv"])},
            "tgs": {"fastq": str(inputs["reads.fq"])},
        },
    )
    runner = PipelineRunner(
        PipelineOptions(config=config, output_dir=tmp_path / "out", tier1_only=True, resume=True)
    )
    output = tmp_path / "out" / "result.txt"
    calls = []

    def action():
        calls.append(1)
        output.write_text(f"run-{len(calls)}", encoding="utf-8")

    runner._run_step("example", [output], action)
    runner._run_step("example", [output], action)
    assert len(calls) == 1

    # Changed input invalidates the old checkpoint and reruns the step.
    inputs["reads.fq"].write_text("reads.fq changed", encoding="utf-8")
    runner._run_step("example", [output], action)
    assert len(calls) == 2


def test_cli_accepts_resume():
    from singleron_tgs_single_cell.cli import build_parser

    ns = build_parser().parse_args(
        ["run", "--config", "sample.json", "--output-dir", "out", "--resume"]
    )
    assert ns.resume is True
