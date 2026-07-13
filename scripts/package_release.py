#!/usr/bin/env python3
"""Create an allowlist-only GenePad data package for commercial distribution."""

from __future__ import annotations

import argparse
import hashlib
import zipfile
from pathlib import Path

from check_release import main as check_release


ROOT = Path(__file__).resolve().parents[1]
STATIC_FILES = [
    ROOT / "LICENSE",
    ROOT / "NOTICE.md",
    ROOT / "README.md",
    ROOT / "docs" / "COMMERCIAL_USE_CHECKLIST.md",
]
GENERATED_NAMES = [
    "ATTRIBUTION.txt",
    "provenance.json",
    "tissues.csv",
    "tissue_codon_preferences.csv",
    "tissue_codon_preferences_wide.csv",
]
FORBIDDEN_CONTENT = [
    b"dnahive.fda.gov/dna.cgi?cmd=objFile",
    b'"source_object_id"',
]


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def build_archive(output: Path) -> None:
    check_release()
    generated_dir = ROOT / "data" / "generated"
    files = STATIC_FILES + [generated_dir / name for name in GENERATED_NAMES]
    missing = [str(path.relative_to(ROOT)) for path in files if not path.is_file()]
    if missing:
        raise SystemExit("missing package files: " + ", ".join(missing))

    payloads: list[tuple[str, bytes]] = []
    for file_path in files:
        relative = file_path.relative_to(ROOT).as_posix()
        data = file_path.read_bytes()
        if relative.startswith("data/generated/") and any(marker in data for marker in FORBIDDEN_CONTENT):
            raise SystemExit(f"prohibited HIVE-derived marker in {relative}")
        payloads.append((relative, data))

    checksums = "".join(f"{digest(data)}  {name}\n" for name, data in payloads).encode("utf-8")
    payloads.append(("PACKAGE_CONTENTS.sha256", checksums))
    output.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, data in payloads:
            archive.writestr(name, data)

    with zipfile.ZipFile(output) as archive:
        names = archive.namelist()
        if archive.testzip() is not None:
            raise SystemExit("archive integrity check failed")
        if any(name.startswith(("data/raw/", "data/processed/", "data/external/", "outputs/")) for name in names):
            raise SystemExit("archive contains a prohibited path")
    print(f"created {output} with {len(payloads)} allowlisted files")


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument(
        "--output",
        type=Path,
        default=ROOT / "dist" / "GenePad_Codon_Atlas_independent_v1.0.0.zip",
    )
    return result


if __name__ == "__main__":
    build_archive(parser().parse_args().output)
