#!/usr/bin/env python3
"""Fail if a proposed GenePad release contains prohibited prototype data."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PROHIBITED_PREFIXES = (
    "data/external/",
    "data/raw/",
    "data/processed/",
    "outputs/",
)
PROHIBITED_NAMES = {
    "Tissue_Codon.tsv",
    "Tissue_Bicod.tsv",
    "Tissue_Dinuc.tsv",
    "GenePad_Codon_Atlas_Human_Tissue_v0.1.0.xlsx",
}


def tracked_files() -> list[str]:
    result = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, check=True, capture_output=True, text=True
    )
    return [line.replace("\\", "/") for line in result.stdout.splitlines() if line]


def main() -> None:
    problems: list[str] = []
    for relative in tracked_files():
        if relative.startswith(PROHIBITED_PREFIXES) or Path(relative).name in PROHIBITED_NAMES:
            problems.append(f"prohibited tracked data: {relative}")
    for required in ("LICENSE", "NOTICE.md", "docs/COMMERCIAL_USE_CHECKLIST.md"):
        if not (ROOT / required).is_file():
            problems.append(f"missing required release notice: {required}")
    provenance = ROOT / "data" / "generated" / "provenance.json"
    if provenance.exists():
        payload = json.loads(provenance.read_text(encoding="utf-8"))
        if not str(payload.get("method_id", "")).startswith("genepad-independent-"):
            problems.append("generated provenance does not identify an independent GenePad method")
        excluded = set(payload.get("excluded_sources", []))
        if "TissueCoCoPUTs data files" not in excluded:
            problems.append("generated provenance does not exclude TissueCoCoPUTs data files")
        method = payload.get("method", {})
        if "doi:10.1016/j.jmb.2020.01.011" not in str(method.get("scientific_method_reference", "")):
            problems.append("generated provenance does not cite the TissueCoCoPUTs method")
        sources = str(method.get("numerical_input_sources", ""))
        if "GTEx" not in sources or "GENCODE" not in sources:
            problems.append("generated provenance does not identify GTEx and GENCODE inputs")
    if problems:
        raise SystemExit("\n".join(problems))
    print("release compliance checks passed")


if __name__ == "__main__":
    main()
