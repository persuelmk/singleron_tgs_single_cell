"""Singleron chemistry registry, auto-detection, and runtime config builder.

Embeds all official Singleron CeleScope chemistry versions (GEXSCOPE-V1/V2/V3,
GEXSCOPE-MicroBead, flv_rna, flv_rna-V2, flv, flv-V2, space-ffpe/V1.1, space-ff,
bulk_rna-V1/V2/V3/V3-384, bulk_vdj, bulk_rna-bulk_vdj_match) plus legacy aliases
(scopeV1, scopeV2.0.0/2.0.1/2.1.0/2.1.1/2.2.1, scopeV3.0.1).
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from .barcode_format import parse_triplet_barcode

try:
    import edlib as _edlib
except ImportError:
    _edlib = None

CHEMISTRY_DATA_DIR = Path(__file__).resolve().parent / "data" / "chemistry"

LINKER_PAIRS_16BP: list[dict[str, str]] = [
    {"name": "1", "a": "ATCCACGTGCTTGAGA", "b": "TCAGCATGCGGCTACG"},
    {"name": "2", "a": "TCGGTGACAGCCATAT", "b": "CGTAGTCAGAAGCTGA"},
    {"name": "3", "a": "CGAACATGTAGGTCTC", "b": "GACTACGTATTAGCAT"},
    {"name": "4", "a": "GATTGTCACTAACGCG", "b": "ATGCTGACTCCTAGTC"},
]

LINKER_PAIRS_6BP_V3: list[dict[str, str]] = [
    {"name": "1", "a": "ACGATG", "b": "CATAGT"},
]

FLV_V2_PREFIX_LINKER = "ATCCAGCTGCTTGAGATC"
BULK_VDJ_LINKER = "GTGGTATCAACGCAGAGT"

PRIMER_5_FULL_R1 = "TCCCTACACGACGCTCTTCCGATCT"
PRIMER_5_SHORT_R1 = "GCTCTTCCGATCT"
PRIMER_3_ISPCR = "AAGCAGTGGTATCAACGCAGAGT"

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


CHEMISTRIES: dict[str, dict[str, Any]] = {
    "GEXSCOPE-V1": {
        "name": "GEXSCOPE-V1",
        "category": "scRNA",
        "pattern": "C8L16C8L16C8L1U12",
        "cb_lengths": [8, 8, 8],
        "spacer_length": 1,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": LINKER_PAIRS_16BP,
        "linker_defaults": {
            "max_edits": 3,
            "max_total_edits": 5,
            "max_indels": 2,
            "middle_slop": 3,
            "min_polyt": 6,
        },
        "bc_files": ["GEXSCOPE-V1/bc.txt", "GEXSCOPE-V1/bc.txt", "GEXSCOPE-V1/bc.txt"],
        "tgs_supported": True,
        "notes": "GEXSCOPE 8bp x 3 combinatorial barcodes with 4 x 16bp linker pairs + 1bp spacer + 12bp UMI",
    },
    "GEXSCOPE-V2": {
        "name": "GEXSCOPE-V2",
        "category": "scRNA",
        "pattern": "C9L16C9L16C9L1U12",
        "cb_lengths": [9, 9, 9],
        "spacer_length": 1,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": LINKER_PAIRS_16BP,
        "linker_defaults": {
            "max_edits": 3,
            "max_total_edits": 5,
            "max_indels": 2,
            "middle_slop": 3,
            "min_polyt": 6,
        },
        "bc_files": ["GEXSCOPE-V2/bc1.txt", "GEXSCOPE-V2/bc2.txt", "GEXSCOPE-V2/bc3.txt"],
        "tgs_supported": True,
        "notes": "GEXSCOPE 9bp x 3 combinatorial barcodes with 4 x 16bp linker pairs + 1bp spacer + 12bp UMI",
    },
    "GEXSCOPE-V3": {
        "name": "GEXSCOPE-V3",
        "category": "scRNA",
        "pattern": "C9L6C9L6C9L1U12",
        "cb_lengths": [9, 9, 9],
        "spacer_length": 1,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": LINKER_PAIRS_6BP_V3,
        "linker_defaults": {
            "max_edits": 1,
            "max_total_edits": 2,
            "max_indels": 1,
            "middle_slop": 2,
            "min_polyt": 6,
        },
        "bc_files": ["GEXSCOPE-V3/bc1.txt", "GEXSCOPE-V3/bc2.txt", "GEXSCOPE-V3/bc3.txt"],
        "tgs_supported": True,
        "notes": "GEXSCOPE V3 9bp x 3 barcodes with 6bp linkers (ACGATG/CATAGT) + 1bp spacer + 12bp UMI (0-3bp offset)",
    },
    "flv_rna": {
        "name": "flv_rna",
        "category": "scRNA+VDJ",
        "pattern": "C8L16C8L16C8U9L6",
        "cb_lengths": [8, 8, 8],
        "spacer_length": 0,
        "umi_length": 9,
        "polyt_window": 18,
        "linker_pairs": LINKER_PAIRS_16BP,
        "linker_defaults": {
            "max_edits": 3,
            "max_total_edits": 5,
            "max_indels": 2,
            "middle_slop": 3,
            "min_polyt": 6,
        },
        "bc_files": ["flv_rna/bc.txt", "flv_rna/bc.txt", "flv_rna/bc.txt"],
        "tgs_supported": True,
        "notes": "Full-length VDJ+RNA V1: 8bp x 3 barcodes with 4 x 16bp linker pairs + 9bp UMI",
    },
    "flv_rna-V2": {
        "name": "flv_rna-V2",
        "category": "scRNA+VDJ",
        "pattern": "L18C9L6C9L6C9U12",
        "cb_lengths": [9, 9, 9],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "prefix_linker": FLV_V2_PREFIX_LINKER,
        "linker_pairs": LINKER_PAIRS_6BP_V3,
        "linker_defaults": {
            "max_edits": 1,
            "max_total_edits": 2,
            "max_indels": 1,
            "middle_slop": 2,
            "min_polyt": 6,
        },
        "bc_files": ["flv_rna-V2/bc1.txt", "flv_rna-V2/bc2.txt", "flv_rna-V2/bc3.txt"],
        "tgs_supported": True,
        "notes": "Full-length VDJ+RNA V2: L18 prefix + 9bp x 3 barcodes with 6bp linkers + 12bp UMI",
    },
    "GEXSCOPE-MicroBead": {
        "name": "GEXSCOPE-MicroBead",
        "category": "scRNA-legacy",
        "pattern": "C12U8",
        "cb_lengths": [12],
        "spacer_length": 0,
        "umi_length": 8,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": [],
        "tgs_supported": False,
        "notes": "Legacy single-segment 12bp MicroBead chemistry (no internal linkers)",
    },
    "flv": {
        "name": "flv",
        "category": "VDJ",
        "pattern": "U9C8L16C8L16C8",
        "cb_lengths": [8, 8, 8],
        "spacer_length": 0,
        "umi_length": 9,
        "polyt_window": 18,
        "linker_pairs": LINKER_PAIRS_16BP,
        "bc_files": ["flv/bc.txt", "flv/bc.txt", "flv/bc.txt"],
        "tgs_supported": False,
        "notes": "Full-length VDJ V1 (UMI precedes CB1)",
    },
    "flv-V2": {
        "name": "flv-V2",
        "category": "VDJ",
        "pattern": "U12C9L6C9L6C9L18",
        "cb_lengths": [9, 9, 9],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "suffix_linker": FLV_V2_PREFIX_LINKER,
        "linker_pairs": LINKER_PAIRS_6BP_V3,
        "bc_files": ["flv-V2/bc1.txt", "flv-V2/bc2.txt", "flv-V2/bc3.txt"],
        "tgs_supported": False,
        "notes": "Full-length VDJ V2 (UMI precedes CB1)",
    },
    "space-ffpe": {
        "name": "space-ffpe",
        "category": "spatial",
        "pattern": "U12C8L8C8L8",
        "cb_lengths": [8, 8],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["space-ffpe/bc.txt", "space-ffpe/bc.txt"],
        "tgs_supported": False,
        "notes": "Spatial FFPE 96x96 spots (2 x 8bp barcodes)",
    },
    "space-ffpe-V1.1": {
        "name": "space-ffpe-V1.1",
        "category": "spatial",
        "pattern": "U12C8L8C8L8",
        "cb_lengths": [8, 8],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["space-ffpe/bc.txt", "space-ffpe/bc.txt"],
        "tgs_supported": False,
        "notes": "Spatial FFPE V1.1 144x144 spots (2 x 8bp barcodes)",
    },
    "space-ff": {
        "name": "space-ff",
        "category": "spatial",
        "pattern": "U12C8L8C8L8L16",
        "cb_lengths": [8, 8],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["space-ff/bc.txt", "space-ff/bc.txt"],
        "tgs_supported": False,
        "notes": "Spatial fresh-frozen (2 x 8bp barcodes)",
    },
    "bulk_rna-V1": {
        "name": "bulk_rna-V1",
        "category": "bulk",
        "pattern": "C9U12",
        "cb_lengths": [9],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["bulk_rna-V1/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk RNA V1 (single 9bp sample barcode + 12bp UMI)",
    },
    "bulk_rna-V2": {
        "name": "bulk_rna-V2",
        "category": "bulk",
        "pattern": "L9C9U12",
        "cb_lengths": [9],
        "spacer_length": 0,
        "umi_length": 12,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["bulk_rna-V2/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk RNA V2 (9bp linker + 9bp barcode + 12bp UMI)",
    },
    "bulk_rna-V3": {
        "name": "bulk_rna-V3",
        "category": "bulk",
        "pattern": "C6U16",
        "cb_lengths": [6],
        "spacer_length": 0,
        "umi_length": 16,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["bulk_rna-V3/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk RNA V3 (6bp barcode + 16bp UMI)",
    },
    "bulk_rna-V3-384": {
        "name": "bulk_rna-V3-384",
        "category": "bulk",
        "pattern": "C6U16",
        "cb_lengths": [6],
        "spacer_length": 0,
        "umi_length": 16,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["bulk_rna-V3/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk RNA V3 384-plex (6bp barcode + 16bp UMI)",
    },
    "bulk_vdj": {
        "name": "bulk_vdj",
        "category": "bulk",
        "pattern": "L18C6U16",
        "cb_lengths": [6],
        "spacer_length": 0,
        "umi_length": 16,
        "polyt_window": 18,
        "prefix_linker": BULK_VDJ_LINKER,
        "linker_pairs": [],
        "bc_files": ["bulk_vdj/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk VDJ (L18 + 6bp barcode + 16bp UMI)",
    },
    "bulk_rna-bulk_vdj_match": {
        "name": "bulk_rna-bulk_vdj_match",
        "category": "bulk",
        "pattern": "L18C6U16",
        "cb_lengths": [6],
        "spacer_length": 0,
        "umi_length": 16,
        "polyt_window": 18,
        "linker_pairs": [],
        "bc_files": ["bulk_rna-bulk_vdj_match/bc.txt"],
        "tgs_supported": False,
        "notes": "Bulk RNA matched to bulk VDJ",
    },
}

CHEMISTRY_ALIASES: dict[str, str] = {
    "scopev1": "GEXSCOPE-MicroBead",
    "scopev2.0.0": "GEXSCOPE-MicroBead",
    "scopev2.0.1": "GEXSCOPE-V1",
    "scopev2.1.0": "GEXSCOPE-V1",
    "scopev2.1.1": "GEXSCOPE-V1",
    "scopev2.2.1": "GEXSCOPE-V2",
    "scopev3.0.1": "GEXSCOPE-V3",
    "gexscope-v1-8bp": "GEXSCOPE-V1",
    "gexscope-v1-9bp": "GEXSCOPE-V2",
    "gexscope-v2-9bp": "GEXSCOPE-V2",
    "gexscope-v3-9bp": "GEXSCOPE-V3",
    "gexscope_v1": "GEXSCOPE-V1",
    "gexscope_v2": "GEXSCOPE-V2",
    "gexscope_v3": "GEXSCOPE-V3",
    "flv-rna": "flv_rna",
    "flv-rna-v1": "flv_rna",
    "flv-rna-v2": "flv_rna-V2",
    "flv_v2": "flv-V2",
}


def resolve_chemistry_name(name: str) -> str:
    """Resolve canonical chemistry name (case-insensitive + legacy aliases)."""
    cleaned = name.strip()
    if cleaned in CHEMISTRIES:
        return cleaned
    lower = cleaned.lower()
    if lower in ("auto", "customized"):
        return lower
    for k in CHEMISTRIES:
        if k.lower() == lower:
            return k
    if lower in CHEMISTRY_ALIASES:
        return CHEMISTRY_ALIASES[lower]
    valid = ", ".join(sorted(CHEMISTRIES))
    raise ValueError(f"Unknown Singleron chemistry '{name}'. Known chemistries: {valid}")


def get_chemistry_spec(name: str) -> dict[str, Any]:
    canonical = resolve_chemistry_name(name)
    if canonical not in CHEMISTRIES:
        raise ValueError(f"Chemistry '{name}' is not a concrete built-in preset")
    return json.loads(json.dumps(CHEMISTRIES[canonical]))


def _load_bc_sets(bc_files: list[str]) -> list[set[str]]:
    sets: list[set[str]] = []
    for rel in bc_files:
        p = CHEMISTRY_DATA_DIR / rel
        if not p.is_file():
            sets.append(set())
            continue
        with p.open(encoding="utf-8") as handle:
            sets.append({line.strip().upper() for line in handle if line.strip()})
    return sets


def _open_text(path: str | Path):
    p = str(path)
    return gzip.open(p, "rt", encoding="utf-8", errors="ignore") if p.endswith(".gz") else open(p, "rt", encoding="utf-8", errors="ignore")


def inspect_whitelist(path: str | Path, max_lines: int = 2000) -> dict[str, Any]:
    """Inspect cell barcode whitelist segment structure and match against built-in Singleron dictionaries."""
    seg_len_counts: Counter[tuple[int, ...]] = Counter()
    triplets: list[tuple[str, str, str]] = []
    n_lines = 0
    with _open_text(path) as handle:
        for line in handle:
            raw = line.strip()
            if not raw:
                continue
            token = raw.split()[0]
            if token.lower() in ("cb", "cbs", "barcode", "barcodes", "cell", "cell_barcode"):
                continue
            n_lines += 1
            if "_" in token:
                parts = [p for p in token.split("_") if p]
                # Drop trailing numeric suffix if like CB1_CB2_CB3_4
                if len(parts) == 4 and parts[3].isdigit():
                    parts = parts[:3]
                lens = tuple(len(p) for p in parts)
                seg_len_counts[lens] += 1
                if len(parts) == 3 and len(set(lens)) == 1:
                    triplets.append((parts[0].upper(), parts[1].upper(), parts[2].upper()))
            else:
                try:
                    t = parse_triplet_barcode(token)
                    seg_len_counts[(len(t[0]), len(t[1]), len(t[2]))] += 1
                    triplets.append((t[0].upper(), t[1].upper(), t[2].upper()))
                except ValueError:
                    seg_len_counts[(len(token),)] += 1
            if n_lines >= max_lines:
                break

    modal_lens = list(seg_len_counts.most_common(1)[0][0]) if seg_len_counts else []
    dict_match_rates: dict[str, float] = {}
    if triplets:
        for cname in ("GEXSCOPE-V1", "GEXSCOPE-V2", "GEXSCOPE-V3", "flv_rna", "flv_rna-V2"):
            spec = CHEMISTRIES[cname]
            if spec["cb_lengths"] != modal_lens:
                continue
            bc_sets = _load_bc_sets(spec["bc_files"])
            if not all(bc_sets):
                continue
            hits = sum(
                1 for a, b, c in triplets
                if a in bc_sets[0] and b in bc_sets[1] and c in bc_sets[2]
            )
            dict_match_rates[cname] = round(hits / len(triplets), 4)

    return {
        "path": str(path),
        "sampled_lines": n_lines,
        "modal_cb_lengths": modal_lens,
        "triplet_count": len(triplets),
        "chemistry_bc_match_rates": dict_match_rates,
    }


def _find_subseq_fuzzy(pattern: str, text: str, max_edits: int) -> int:
    """Return 0-based start position of pattern in text (exact first, then edlib HW)."""
    idx = text.find(pattern)
    if idx != -1:
        return idx
    if max_edits <= 0 or _edlib is None or not text:
        return -1
    res = _edlib.align(pattern, text, mode="HW", task="locations", k=max_edits)
    dist = res.get("editDistance", -1)
    locs = res.get("locations") or []
    if dist != -1 and dist <= max_edits and locs:
        return int(locs[0][0])
    return -1


@dataclass
class ChemistryDetectionResult:
    chemistry: str
    pattern: str
    cb_lengths: list[int]
    spacer_length: int
    umi_length: int
    tgs_supported: bool
    confidence: str
    primer_5: str
    primer_5_type: str
    primer_5_max_edits: int
    primer_3: str
    primer_3_hit_rate: float
    sampled_reads: int
    evidence: dict[str, Any]
    warnings: list[str]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _iter_fastq_seqs(path: str | Path, max_reads: int):
    n = 0
    with _open_text(path) as handle:
        while n < max_reads:
            h = handle.readline()
            if not h:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            if seq:
                n += 1
                yield seq


def detect_chemistry(
    tgs_fastq: str | Path | None = None,
    whitelist_path: str | Path | None = None,
    *,
    max_reads: int = 5000,
) -> ChemistryDetectionResult:
    """Auto-detect Singleron chemistry and 5'/3' primer layout from TGS FASTQ and/or whitelist."""
    warnings: list[str] = []
    wl_info = inspect_whitelist(whitelist_path) if whitelist_path else None
    wl_lens = wl_info["modal_cb_lengths"] if wl_info else []

    if tgs_fastq is None:
        if not wl_info or not wl_lens:
            raise ValueError("Provide at least --tgs-fastq or --whitelist for chemistry detection")
        if wl_lens == [12]:
            chosen = "GEXSCOPE-MicroBead"
        elif wl_lens == [8, 8]:
            chosen = "space-ffpe"
        elif wl_lens == [8, 8, 8]:
            chosen = "GEXSCOPE-V1"
        elif wl_lens == [9, 9, 9]:
            chosen = "GEXSCOPE-V2"
        else:
            raise ValueError(f"Cannot infer chemistry from whitelist lengths {wl_lens} alone")
        spec = CHEMISTRIES[chosen]
        return ChemistryDetectionResult(
            chemistry=chosen,
            pattern=spec["pattern"],
            cb_lengths=list(spec["cb_lengths"]),
            spacer_length=int(spec["spacer_length"]),
            umi_length=int(spec["umi_length"]),
            tgs_supported=bool(spec["tgs_supported"]),
            confidence="whitelist_only",
            primer_5=PRIMER_5_FULL_R1,
            primer_5_type="full_illumina_r1_default",
            primer_5_max_edits=3,
            primer_3=PRIMER_3_ISPCR,
            primer_3_hit_rate=0.0,
            sampled_reads=0,
            evidence={"whitelist": wl_info},
            warnings=["Detected from whitelist only (no TGS FASTQ inspected)."],
        )

    # Load built-in Singleron segment barcode dictionaries for high-specificity validation
    bc_dicts = {
        cname: _load_bc_sets(CHEMISTRIES[cname]["bc_files"])
        for cname in ("GEXSCOPE-V1", "GEXSCOPE-V2", "GEXSCOPE-V3", "flv_rna", "flv_rna-V2")
    }

    pairs_16 = [(p["a"], p["b"]) for p in LINKER_PAIRS_16BP]
    v3_a, v3_b = LINKER_PAIRS_6BP_V3[0]["a"], LINKER_PAIRS_6BP_V3[0]["b"]

    seqs = list(_iter_fastq_seqs(tgs_fastq, max_reads))
    n_reads = len(seqs)
    if n_reads == 0:
        raise ValueError(f"TGS FASTQ is empty: {tgs_fastq}")

    def _scan_reads(fuzzy_linker: bool):
        l16_mid_counts: Counter[int] = Counter()
        cand_hits: Counter[str] = Counter()
        polyt_after_cb3: dict[str, Counter[int]] = {
            "GEXSCOPE-V1": Counter(),
            "GEXSCOPE-V2": Counter(),
            "GEXSCOPE-V3": Counter(),
            "flv_rna": Counter(),
            "flv_rna-V2": Counter(),
        }
        oriented_upstream: dict[str, list[tuple[str, str]]] = {
            "GEXSCOPE-V1": [],
            "GEXSCOPE-V2": [],
            "GEXSCOPE-V3": [],
            "flv_rna": [],
            "flv_rna-V2": [],
        }

        ed16 = 2 if fuzzy_linker else 0
        for raw_seq in seqs:
            matched_16 = False
            for s in (raw_seq, revcomp(raw_seq)):
                # Scan 16bp 4-linker family (prefer 5' head 250bp first)
                head = s[:260]
                for la, lb in pairs_16:
                    ia = _find_subseq_fuzzy(la, head, ed16)
                    if ia == -1:
                        continue
                    a_end = ia + len(la)
                    search_b = head[a_end : a_end + 32]
                    ib_rel = _find_subseq_fuzzy(lb, search_b, ed16)
                    if ib_rel == -1:
                        continue
                    ib = a_end + ib_rel
                    mid = ib - a_end
                    if mid in (7, 8, 9, 10):
                        l16_mid_counts[mid] += 1
                    b_end = ib + len(lb)
                    # Check 8bp (GEXSCOPE-V1 / flv_rna)
                    if mid in (7, 8, 9) and ia >= 8 and b_end + 8 <= len(s):
                        cb1 = s[ia - 8 : ia]
                        cb2 = s[a_end : a_end + 8] if mid == 8 else s[a_end : ib]
                        cb3 = s[b_end : b_end + 8]
                        v1_sets = bc_dicts["GEXSCOPE-V1"]
                        seg_ok = (cb1 in v1_sets[0]) + (cb2 in v1_sets[1]) + (cb3 in v1_sets[2])
                        if seg_ok >= 2:
                            # Distinguish GEXSCOPE-V1 (spacer1 + UMI12 + polyT) vs flv_rna (UMI9 + L6)
                            tail_v1 = s[b_end + 8 + 1 + 12 : b_end + 8 + 1 + 12 + 18]
                            tail_flv = s[b_end + 8 + 9 : b_end + 8 + 9 + 18]
                            if tail_v1.count("T") >= 6:
                                cand_hits["GEXSCOPE-V1"] += 1
                                polyt_after_cb3["GEXSCOPE-V1"][13] += 1
                                if len(oriented_upstream["GEXSCOPE-V1"]) < 1000:
                                    oriented_upstream["GEXSCOPE-V1"].append((s[: ia - 8], s[-150:]))
                            elif tail_flv.count("T") >= 6:
                                cand_hits["flv_rna"] += 1
                                polyt_after_cb3["flv_rna"][9] += 1
                                if len(oriented_upstream["flv_rna"]) < 1000:
                                    oriented_upstream["flv_rna"].append((s[: ia - 8], s[-150:]))
                            else:
                                cand_hits["GEXSCOPE-V1"] += 1
                                if len(oriented_upstream["GEXSCOPE-V1"]) < 1000:
                                    oriented_upstream["GEXSCOPE-V1"].append((s[: ia - 8], s[-150:]))
                            matched_16 = True
                            break
                    # Check 9bp (GEXSCOPE-V2)
                    if mid in (8, 9, 10) and ia >= 9 and b_end + 9 <= len(s):
                        cb1 = s[ia - 9 : ia]
                        cb2 = s[a_end : a_end + 9] if mid == 9 else s[a_end : ib]
                        cb3 = s[b_end : b_end + 9]
                        v2_sets = bc_dicts["GEXSCOPE-V2"]
                        seg_ok = (cb1 in v2_sets[0]) + (cb2 in v2_sets[1]) + (cb3 in v2_sets[2])
                        if seg_ok >= 2:
                            cand_hits["GEXSCOPE-V2"] += 1
                            tail_v2 = s[b_end + 9 + 1 + 12 : b_end + 9 + 1 + 12 + 18]
                            if tail_v2.count("T") >= 6:
                                polyt_after_cb3["GEXSCOPE-V2"][13] += 1
                            if len(oriented_upstream["GEXSCOPE-V2"]) < 1000:
                                oriented_upstream["GEXSCOPE-V2"].append((s[: ia - 9], s[-150:]))
                            matched_16 = True
                            break
                if matched_16:
                    break

            if matched_16:
                continue

            # Scan 6bp V3 / flv_rna-V2 linker family (strict: requires >=2/3 segment bc match!)
            for s in (raw_seq, revcomp(raw_seq)):
                head = s[:260]
                start = 9
                found_v3 = False
                while True:
                    ia = head.find(v3_a, start)
                    if ia == -1:
                        break
                    start = ia + 1
                    ib = ia + 6 + 9
                    if ib + 6 + 9 > len(head):
                        continue
                    if head[ib : ib + 6] != v3_b:
                        continue
                    cb1 = head[ia - 9 : ia]
                    cb2 = head[ia + 6 : ib]
                    cb3 = head[ib + 6 : ib + 15]
                    v3_sets = bc_dicts["GEXSCOPE-V3"]
                    seg_ok = (cb1 in v3_sets[0]) + (cb2 in v3_sets[1]) + (cb3 in v3_sets[2])
                    if seg_ok >= 2:
                        up = head[: ia - 9]
                        has_l18 = _find_subseq_fuzzy(FLV_V2_PREFIX_LINKER, up[-30:], 2) != -1
                        if has_l18:
                            cand_hits["flv_rna-V2"] += 1
                            if len(oriented_upstream["flv_rna-V2"]) < 1000:
                                oriented_upstream["flv_rna-V2"].append((up, s[-150:]))
                        else:
                            cand_hits["GEXSCOPE-V3"] += 1
                            if len(oriented_upstream["GEXSCOPE-V3"]) < 1000:
                                oriented_upstream["GEXSCOPE-V3"].append((up, s[-150:]))
                        found_v3 = True
                        break
                if found_v3:
                    break
        return cand_hits, l16_mid_counts, polyt_after_cb3, oriented_upstream

    cand_hits, l16_mid_counts, polyt_after_cb3, oriented_upstream = _scan_reads(fuzzy_linker=False)
    total_exact = sum(cand_hits.values())
    used_fuzzy_fallback = False
    if total_exact / max(1, n_reads) < 0.05 and _edlib is not None:
        used_fuzzy_fallback = True
        cand_hits, l16_mid_counts, polyt_after_cb3, oriented_upstream = _scan_reads(fuzzy_linker=True)

    ranked = cand_hits.most_common()
    if not ranked:
        if wl_lens == [12]:
            chosen = "GEXSCOPE-MicroBead"
            conf = "low"
        elif wl_lens == [8, 8]:
            chosen = "space-ffpe"
            conf = "low"
        else:
            raise RuntimeError(
                f"Auto chemistry detection found 0 validated Singleron linker reads in first {n_reads} reads of {tgs_fastq}. "
                f"Specify --chemistry explicitly or pass a custom --config JSON."
            )
    else:
        chosen, top_hits = ranked[0]
        top_rate = top_hits / n_reads
        second_hits = ranked[1][1] if len(ranked) > 1 else 0
        if top_rate >= 0.15 and top_hits >= max(10, 3 * second_hits):
            conf = "high"
        elif top_rate >= 0.05 and top_hits >= max(5, 2 * second_hits):
            conf = "medium"
        else:
            conf = "low"
            warnings.append(
                f"Low chemistry detection rate ({top_hits}/{n_reads} = {100*top_rate:.1f}% for {chosen}); verify chemistry."
            )

    spec = CHEMISTRIES[chosen]

    # Cross-check with user whitelist
    if wl_info and wl_lens:
        if list(spec["cb_lengths"]) != wl_lens:
            warnings.append(
                f"Whitelist segment lengths {wl_lens} do not match detected chemistry {chosen} ({spec['cb_lengths']})."
            )

    # Auto-detect 5' primer (full 25bp Illumina R1 vs truncated 13bp PCR R1) and 3' ISPCR
    up_samples = oriented_upstream.get(chosen, [])
    n_up = len(up_samples)
    full_r1_hits = 0
    short_r1_hits = 0
    ispcr_hits = 0
    if n_up > 0:
        for up, tail in up_samples:
            window_up = up[-60:]
            if _find_subseq_fuzzy(PRIMER_5_FULL_R1, window_up, 3) != -1:
                full_r1_hits += 1
            if _find_subseq_fuzzy(PRIMER_5_SHORT_R1, window_up, 2) != -1:
                short_r1_hits += 1
            if (
                _find_subseq_fuzzy(PRIMER_3_ISPCR, tail, 3) != -1
                or _find_subseq_fuzzy(revcomp(PRIMER_3_ISPCR), tail, 3) != -1
            ):
                ispcr_hits += 1

    full_rate = full_r1_hits / n_up if n_up else 0.0
    short_rate = short_r1_hits / n_up if n_up else 0.0
    ispcr_rate = ispcr_hits / n_up if n_up else 0.0

    if full_rate >= 0.20 and full_rate >= 0.5 * short_rate:
        primer_5 = PRIMER_5_FULL_R1
        primer_5_type = "full_illumina_r1_25bp"
        primer_5_ed = 3
    elif short_rate >= 0.15:
        primer_5 = PRIMER_5_SHORT_R1
        primer_5_type = "short_pcr_r1_13bp"
        primer_5_ed = 2
    else:
        primer_5 = PRIMER_5_FULL_R1
        primer_5_type = "full_illumina_r1_default"
        primer_5_ed = 3

    evidence = {
        "tgs_fastq": str(tgs_fastq),
        "sampled_reads": n_reads,
        "used_fuzzy_fallback": used_fuzzy_fallback,
        "candidate_read_hits": dict(cand_hits),
        "candidate_read_rates": {k: round(v / n_reads, 4) for k, v in cand_hits.items()},
        "linker16_cb2_gap_counts": dict(l16_mid_counts),
        "primer_probe_n": n_up,
        "primer_5_full_25bp_rate": round(full_rate, 4),
        "primer_5_short_13bp_rate": round(short_rate, 4),
        "primer_3_ispcr_rate": round(ispcr_rate, 4),
        "whitelist": wl_info,
    }

    return ChemistryDetectionResult(
        chemistry=chosen,
        pattern=spec["pattern"],
        cb_lengths=list(spec["cb_lengths"]),
        spacer_length=int(spec["spacer_length"]),
        umi_length=int(spec["umi_length"]),
        tgs_supported=bool(spec["tgs_supported"]),
        confidence=conf,
        primer_5=primer_5,
        primer_5_type=primer_5_type,
        primer_5_max_edits=primer_5_ed,
        primer_3=PRIMER_3_ISPCR,
        primer_3_hit_rate=round(ispcr_rate, 4),
        sampled_reads=n_reads,
        evidence=evidence,
        warnings=warnings,
    )


def build_runtime_config(
    *,
    base_config: dict[str, Any] | None = None,
    chemistry: str = "auto",
    detection: ChemistryDetectionResult | None = None,
    sample_id: str | None = None,
    tgs_fastq: str | None = None,
    whitelist: str | None = None,
    raw_whitelist: str | None = None,
    ref_fasta: str | None = None,
    ref_mmi: str | None = None,
    gtf: str | None = None,
    ngs_bam: str | None = None,
    tgs_bam: str | None = None,
    primer_5: str | None = None,
    primer_3: str | None = None,
    max_segment_ed: int | None = None,
    max_total_ed: int | None = None,
    linker_edits: int | None = None,
    linker_total_edits: int | None = None,
    linker_indels: int | None = None,
    middle_slop: int | None = None,
    min_polyt: int | None = None,
) -> dict[str, Any]:
    """Assemble a complete SampleConfig JSON dict merging chemistry preset, optional base config, and CLI overrides."""
    cfg: dict[str, Any] = json.loads(json.dumps(base_config)) if base_config else {}

    chem_resolved = resolve_chemistry_name(chemistry)
    if chem_resolved == "auto":
        if detection is None:
            if not (cfg.get("pattern") and cfg.get("linker_pairs")):
                raise ValueError("chemistry='auto' requires detection result or an explicit --config with pattern+linker_pairs")
        else:
            chem_resolved = detection.chemistry

    if chem_resolved in CHEMISTRIES:
        spec = get_chemistry_spec(chem_resolved)
        if not spec["tgs_supported"]:
            raise ValueError(
                f"Detected/selected chemistry '{chem_resolved}' ({spec['pattern']}) is registered for identification, "
                f"but is not supported by the 3-segment linker-anchored TGS scRNA parser ({spec['notes']})."
            )
        cfg["chemistry"] = chem_resolved
        cfg.setdefault("pattern", {})
        cfg["pattern"] = {
            "cb_lengths": list(spec["cb_lengths"]),
            "spacer_length": int(spec["spacer_length"]),
            "umi_length": int(spec["umi_length"]),
            "polyt_window": int(spec.get("polyt_window", 18)),
        }
        if not cfg.get("linker_pairs") or chemistry != "customized":
            cfg["linker_pairs"] = spec["linker_pairs"]
        ldef = spec.get("linker_defaults") or {}
        cfg.setdefault("linker", {})
        for k, v in ldef.items():
            cfg["linker"].setdefault(k, v)
        cfg.setdefault("stage1", {})
        cfg["stage1"].setdefault("linker_method", "seed_then_local")
        cfg["stage1"].setdefault("search_mode", "window_then_full")
        cfg["stage1"].setdefault("search_window", 120)
        cfg["stage1"].setdefault("sw_impl", "c")
        cfg["stage1"].setdefault("seed_impl", "edlib")
        cfg.setdefault("trim", {})
        cfg["trim"].setdefault("cdna_orientation", "polya_sense")

    # Orientation defaults (using auto-detected 5' primer when available)
    orient = cfg.setdefault("orientation", {})
    orient.setdefault("method", "primer_pair")
    orient.setdefault("primer_5_name", "Illumina")
    orient.setdefault("primer_3_name", "ISPCR")
    orient.setdefault("config", "+:Illumina,-ISPCR|-:ISPCR,-Illumina")
    orient.setdefault("end_window", 150)
    orient.setdefault("fallback_linker", True)
    if detection is not None and not base_config:
        orient["primer_5"] = detection.primer_5
        orient["primer_3"] = detection.primer_3
        orient["max_edits"] = detection.primer_5_max_edits
    else:
        orient.setdefault("primer_5", PRIMER_5_FULL_R1)
        orient.setdefault("primer_3", PRIMER_3_ISPCR)
        orient.setdefault("max_edits", 3)
    if primer_5:
        orient["primer_5"] = primer_5
    if primer_3:
        orient["primer_3"] = primer_3

    # Barcode defaults: max_segment_ed=2, max_total_ed=5
    bc_cfg = cfg.setdefault("barcode", {})
    bc_cfg.setdefault("max_segment_ed", 2)
    bc_cfg.setdefault("max_total_ed", 5)
    bc_cfg.setdefault("max_umi_ed", 3)
    bc_cfg.setdefault("min_cell_margin", 0.05)
    if max_segment_ed is not None:
        bc_cfg["max_segment_ed"] = int(max_segment_ed)
    if max_total_ed is not None:
        bc_cfg["max_total_ed"] = int(max_total_ed)

    # Linker CLI overrides
    lk_cfg = cfg.setdefault("linker", {})
    if linker_edits is not None:
        lk_cfg["max_edits"] = int(linker_edits)
    if linker_total_edits is not None:
        lk_cfg["max_total_edits"] = int(linker_total_edits)
    if linker_indels is not None:
        lk_cfg["max_indels"] = int(linker_indels)
    if middle_slop is not None:
        lk_cfg["middle_slop"] = int(middle_slop)
    if min_polyt is not None:
        lk_cfg["min_polyt"] = int(min_polyt)

    # Paths & sample_id
    if sample_id:
        cfg["sample_id"] = sample_id
    elif not cfg.get("sample_id"):
        if tgs_fastq:
            stem = Path(tgs_fastq).name
            for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
                if stem.endswith(suf):
                    stem = stem[: -len(suf)]
                    break
            cfg["sample_id"] = stem
        else:
            cfg["sample_id"] = "sample"

    if ref_fasta:
        cfg["reference_genome_fasta"] = str(ref_fasta)
    if ref_mmi:
        cfg["reference_genome_mmi"] = str(ref_mmi)
    elif not cfg.get("reference_genome_mmi") and cfg.get("reference_genome_fasta"):
        cand_mmi = Path(str(cfg["reference_genome_fasta"]) + ".mmi")
        if cand_mmi.is_file():
            cfg["reference_genome_mmi"] = str(cand_mmi)
    if gtf:
        cfg["reference_annotation_gtf"] = str(gtf)

    ngs = cfg.setdefault("ngs", {})
    if whitelist:
        ngs["filtered_barcodes"] = str(whitelist)
    if raw_whitelist:
        ngs["raw_barcodes"] = str(raw_whitelist)
    if ngs_bam:
        ngs["bam"] = str(ngs_bam)

    tgs = cfg.setdefault("tgs", {})
    if tgs_fastq:
        tgs["fastq"] = str(tgs_fastq)
    if tgs_bam:
        tgs["bam"] = str(tgs_bam)

    return cfg


def format_chemistry_table() -> str:
    lines = [
        f"{'Chemistry':24s} {'Category':12s} {'Pattern':20s} {'Linkers':8s} {'TGS':5s} Aliases / Notes",
        "-" * 110,
    ]
    rev_aliases: dict[str, list[str]] = {}
    for al, target in CHEMISTRY_ALIASES.items():
        rev_aliases.setdefault(target, []).append(al)
    for name, spec in CHEMISTRIES.items():
        als = rev_aliases.get(name, [])
        al_str = f"aliases=[{', '.join(sorted(als))}] " if als else ""
        n_lk = len(spec.get("linker_pairs") or [])
        sup = "yes" if spec["tgs_supported"] else "no"
        lines.append(
            f"{name:24s} {spec['category']:12s} {spec['pattern']:20s} {str(n_lk):8s} {sup:5s} {al_str}{spec['notes']}"
        )
    return "\n".join(lines)


def detect_chemistry_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Auto-detect Singleron chemistry and primer layout")
    p.add_argument("--tgs-fastq", help="TGS ONT FASTQ (.fq/.fq.gz)")
    p.add_argument("--whitelist", help="Optional cell barcode whitelist (barcodes.tsv.gz / txt)")
    p.add_argument("--max-reads", type=int, default=5000, help="Max TGS reads to sample (default: 5000)")
    p.add_argument("--json-out", help="Optional path to write JSON detection report")
    ns = p.parse_args(argv)
    res = detect_chemistry(ns.tgs_fastq, ns.whitelist, max_reads=ns.max_reads)
    payload = json.dumps(res.to_dict(), indent=2, ensure_ascii=False)
    if ns.json_out:
        out = Path(ns.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(payload + "\n", encoding="utf-8")
    print(payload)
    return 0


def list_chemistries_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="List all built-in Singleron chemistry presets")
    p.add_argument("--json", action="store_true", help="Output machine-readable JSON")
    ns = p.parse_args(argv)
    if ns.json:
        print(json.dumps({"chemistries": CHEMISTRIES, "aliases": CHEMISTRY_ALIASES}, indent=2))
    else:
        print(format_chemistry_table())
    return 0
