"""Load sample configuration JSON."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class SampleConfig:
    path: Path
    data: dict[str, Any]

    @classmethod
    def load(cls, path: str | Path) -> "SampleConfig":
        config_path = Path(path)
        with config_path.open(encoding="utf-8") as handle:
            data = json.load(handle)
        return cls(path=config_path, data=data)

    @property
    def sample_id(self) -> str:
        return str(self.data.get("sample_id", "unknown"))

    @property
    def reference_fasta(self) -> str:
        return str(self.data["reference_genome_fasta"])

    @property
    def reference_mmi(self) -> str | None:
        """Optional prebuilt minimap2 index (.mmi)."""
        for key in ("reference_genome_mmi", "reference_mmi"):
            value = self.data.get(key)
            if value:
                return str(value)
        ref = self.data.get("reference")
        if isinstance(ref, dict):
            for key in ("mmi", "genome_mmi", "minimap2_index"):
                value = ref.get(key)
                if value:
                    return str(value)
        return None

    @property
    def reference_gtf(self) -> str:
        return str(self.data["reference_annotation_gtf"])

    @property
    def ngs_bam(self) -> str | None:
        value = (self.data.get("ngs") or {}).get("bam")
        return str(value) if value else None

    @property
    def filtered_barcodes(self) -> str:
        return str(self.data["ngs"]["filtered_barcodes"])

    @property
    def raw_barcodes(self) -> str | None:
        value = (self.data.get("ngs") or {}).get("raw_barcodes")
        return str(value) if value else None

    @property
    def tgs_bam(self) -> str | None:
        value = (self.data.get("tgs") or {}).get("bam")
        return str(value) if value else None

    @property
    def tgs_fastq(self) -> str | None:
        tgs = self.data.get("tgs") or {}
        for key in ("fastq", "filtered_fastq"):
            value = tgs.get(key)
            if value:
                return str(value)
        return None

    @property
    def barcode(self) -> dict[str, Any]:
        """Whitelist matching knobs (stage1 / tier2). Empty if absent."""
        value = self.data.get("barcode")
        return value if isinstance(value, dict) else {}

    @property
    def linker(self) -> dict[str, Any]:
        """Linker / polyT structure knobs. Empty if absent."""
        value = self.data.get("linker")
        return value if isinstance(value, dict) else {}

    def barcode_int(self, key: str, default: int) -> int:
        value = self.barcode.get(key)
        return default if value is None else int(value)

    def barcode_float(self, key: str, default: float) -> float:
        value = self.barcode.get(key)
        return default if value is None else float(value)

    def linker_int(self, key: str, default: int) -> int:
        value = self.linker.get(key)
        return default if value is None else int(value)

    @property
    def stage1(self) -> dict[str, Any]:
        """Stage1 linker search knobs. Empty if absent."""
        value = self.data.get("stage1")
        return value if isinstance(value, dict) else {}

    def stage1_int(self, key: str, default: int) -> int:
        value = self.stage1.get(key)
        return default if value is None else int(value)

    def stage1_str(self, key: str, default: str) -> str:
        value = self.stage1.get(key)
        return default if value is None else str(value)

    @property
    def trim(self) -> dict[str, Any]:
        value = self.data.get("trim")
        return value if isinstance(value, dict) else {}

    def trim_str(self, key: str, default: str) -> str:
        value = self.trim.get(key)
        return default if value is None else str(value)
