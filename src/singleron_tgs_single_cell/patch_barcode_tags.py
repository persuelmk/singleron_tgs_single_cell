#!/usr/bin/env python3
"""Patch CB/CB_confidence on an existing barcode_tags TSV using tier2/tier3 rescue.

Does NOT re-read the raw FASTQ — intended after Stage1 ``--emit-downstream``.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from .downstream_from_stage1 import BARCODE_TAG_FIELDS
from .merge_barcode_correction import load_tier2_rescue, open_text
from .progress import progress


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Update CB on precomputed barcode_tags without FASTQ rescan"
    )
    parser.add_argument("--tags-in", required=True, help="Stage1-emitted barcode_tags TSV")
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--tier2-rescue")
    parser.add_argument("--tier3-rescue")
    parser.add_argument("--promote-raw-rescue", action="store_true")
    parser.add_argument("--no-progress", action="store_true")
    args = parser.parse_args()

    tier2 = load_tier2_rescue(
        args.tier2_rescue, "rescued_cell", {"rescued_joint", "assigned_confidence"}
    )
    tier3 = load_tier2_rescue(args.tier3_rescue, "rescued_cell", {"rescued_raw_joint"})
    counts: Counter[str] = Counter()
    out_path = Path(args.output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    partial = str(out_path) + ".partial"

    with open_text(args.tags_in) as in_handle, open(
        partial, "w", newline="", encoding="utf-8"
    ) as out_handle:
        reader = csv.DictReader(in_handle, delimiter="\t")
        writer = csv.DictWriter(out_handle, fieldnames=BARCODE_TAG_FIELDS, delimiter="\t")
        writer.writeheader()
        pbar = progress(desc="patch-tags:cb", unit="read", disable=args.no_progress)
        for row in reader:
            counts["reads"] += 1
            rid = row.get("read_id", "")
            tag = {k: (row.get(k) or "") for k in BARCODE_TAG_FIELDS}
            # Preserve tier1 CB; overlay tier2/tier3 when present.
            if rid in tier2:
                tag["CB"] = tier2[rid]["CB"]
                tag["CB_confidence"] = tier2[rid].get("confidence", "") or "high"
                tag["correction_source"] = f"tier2_{tag['CB_confidence']}"
                tag["tier"] = tag.get("tier") or "tier2"
                counts["tier2_patched"] += 1
            elif rid in tier3:
                tag["raw_candidate_cell"] = tier3[rid]["CB"]
                tag["raw_candidate_status"] = tier3[rid]["status"]
                if args.promote_raw_rescue:
                    tag["CB"] = tier3[rid]["CB"]
                    tag["correction_source"] = "tier3_raw_rescue_promoted"
                    counts["raw_rescue_promoted"] += 1
                else:
                    tag["correction_source"] = "raw_candidate_only"
                    counts["raw_candidate_only"] += 1
            else:
                counts["unchanged"] += 1
            if tag.get("CB"):
                counts["with_cb"] += 1
            writer.writerow(tag)
            pbar.update(1)
        pbar.close()

    import os

    os.replace(partial, out_path)
    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "patch_barcode_tags_cb",
        "inputs": {
            "tags_in": args.tags_in,
            "tier2_rescue": args.tier2_rescue,
            "tier3_rescue": args.tier3_rescue,
        },
        "output_tsv": str(out_path),
        "counts": dict(counts),
        "note": "No FASTQ rescan; CB updated from rescue tables only.",
    }
    Path(args.output_json).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_json, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
