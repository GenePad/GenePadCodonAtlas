#!/usr/bin/env python3
"""Independently build GenePad tissue codon statistics from GTEx + GENCODE."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Iterable, TextIO


METHOD_ID = "genepad-independent-canonical-gene-weighted-v1"
TISSUE_COCOPUTS_CITATION = (
    "Kames J et al. TissueCoCoPUTs: Novel Human Tissue-Specific Codon and "
    "Codon-Pair Usage Tables Based on Differential Tissue Gene Expression. "
    "J Mol Biol. 2020;432(11):3369-3378. doi:10.1016/j.jmb.2020.01.011."
)
GTEX_LICENSE_URL = "https://gtexportal.org/home/license"
GENCODE_ACCESS_URL = "https://www.gencodegenes.org/pages/data_access.html"

GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Stop",
}


@dataclass
class TranscriptModel:
    transcript_id: str
    gene_id: str
    strand: str
    tags: set[str] = field(default_factory=set)
    exons: list[tuple[int, int]] = field(default_factory=list)
    coding_features: list[tuple[int, int]] = field(default_factory=list)


def open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def strip_version(identifier: str) -> str:
    return identifier.split(".", 1)[0]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_date(value: str) -> str:
    return date.fromisoformat(value).isoformat()


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    result: dict[str, list[str]] = defaultdict(list)
    for item in text.split(";"):
        item = item.strip()
        if not item:
            continue
        match = re.match(r"([^\s]+)\s+\"([^\"]*)\"$", item)
        if match:
            result[match.group(1)].append(match.group(2))
    return dict(result)


def iter_transcript_sequences(path: Path) -> Iterable[tuple[str, str]]:
    current: str | None = None
    parts: list[str] = []
    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    yield current, "".join(parts)
                token = line[1:].split()[0].split("|")[0]
                current = strip_version(token)
                parts = []
            elif current is not None:
                parts.append(line.upper().replace("U", "T"))
        if current is not None:
            yield current, "".join(parts)


def load_models(path: Path) -> dict[str, TranscriptModel]:
    models: dict[str, TranscriptModel] = {}
    with open_text(path) as handle:
        for raw_line in handle:
            if not raw_line or raw_line.startswith("#"):
                continue
            columns = raw_line.rstrip("\n").split("\t")
            if len(columns) != 9 or columns[2] not in {"exon", "CDS", "stop_codon"}:
                continue
            attrs = parse_gtf_attributes(columns[8])
            if "transcript_id" not in attrs or "gene_id" not in attrs:
                continue
            transcript_type = (attrs.get("transcript_type") or attrs.get("transcript_biotype") or [""])[0]
            gene_type = (attrs.get("gene_type") or attrs.get("gene_biotype") or [""])[0]
            if transcript_type != "protein_coding" and gene_type != "protein_coding":
                continue
            transcript_id = strip_version(attrs["transcript_id"][0])
            gene_id = strip_version(attrs["gene_id"][0])
            model = models.setdefault(
                transcript_id,
                TranscriptModel(transcript_id=transcript_id, gene_id=gene_id, strand=columns[6]),
            )
            model.tags.update(attrs.get("tag", []))
            interval = (int(columns[3]), int(columns[4]))
            if columns[2] == "exon":
                model.exons.append(interval)
            else:
                model.coding_features.append(interval)
    return models


def feature_to_transcript_intervals(model: TranscriptModel) -> list[tuple[int, int]]:
    exons = sorted(model.exons, reverse=model.strand == "-")
    intervals: set[tuple[int, int]] = set()
    offset = 0
    for exon_start, exon_end in exons:
        for feature_start, feature_end in model.coding_features:
            overlap_start = max(exon_start, feature_start)
            overlap_end = min(exon_end, feature_end)
            if overlap_start > overlap_end:
                continue
            if model.strand == "+":
                start = offset + overlap_start - exon_start
                end = offset + overlap_end - exon_start + 1
            else:
                start = offset + exon_end - overlap_end
                end = offset + exon_end - overlap_start + 1
            intervals.add((start, end))
        offset += exon_end - exon_start + 1
    return sorted(intervals)


def extract_coding_sequence(model: TranscriptModel, transcript_sequence: str) -> str | None:
    intervals = feature_to_transcript_intervals(model)
    if not intervals:
        return None
    sequence = "".join(transcript_sequence[start:end] for start, end in intervals)
    if len(sequence) < 3 or len(sequence) % 3:
        return None
    return sequence


def selection_priority(tags: set[str]) -> int:
    if {"MANE_Select", "MANE_Plus_Clinical"} & tags:
        return 4
    if any(tag.startswith("appris_principal") for tag in tags):
        return 3
    if "Ensembl_canonical" in tags:
        return 2
    if "basic" in tags:
        return 1
    return 0


def codon_count(sequence: str) -> tuple[Counter[str], int]:
    counts: Counter[str] = Counter()
    ambiguous = 0
    for start in range(0, len(sequence), 3):
        codon = sequence[start : start + 3]
        if codon in GENETIC_CODE:
            counts[codon] += 1
        else:
            ambiguous += 1
    return counts, ambiguous


def select_representative_genes(
    models: dict[str, TranscriptModel], fasta_path: Path
) -> tuple[dict[str, Counter[str]], dict[str, object]]:
    best: dict[str, tuple[int, int, str, Counter[str]]] = {}
    sequences_seen = 0
    matched_models = 0
    rejected_invalid_cds = 0
    ambiguous_codons = 0
    genes_with_valid_candidates: set[str] = set()
    for transcript_id, sequence in iter_transcript_sequences(fasta_path):
        sequences_seen += 1
        model = models.get(transcript_id)
        if model is None:
            continue
        matched_models += 1
        cds = extract_coding_sequence(model, sequence)
        if cds is None:
            rejected_invalid_cds += 1
            continue
        counts, ambiguous = codon_count(cds)
        ambiguous_codons += ambiguous
        if not counts:
            rejected_invalid_cds += 1
            continue
        genes_with_valid_candidates.add(model.gene_id)
        candidate = (selection_priority(model.tags), len(cds), transcript_id, counts)
        incumbent = best.get(model.gene_id)
        if incumbent is None:
            best[model.gene_id] = candidate
        elif candidate[0] > incumbent[0] or (
            candidate[0] == incumbent[0]
            and (candidate[1] > incumbent[1] or (candidate[1] == incumbent[1] and candidate[2] < incumbent[2]))
        ):
            best[model.gene_id] = candidate

    selected = {gene_id: item[3] for gene_id, item in best.items()}
    selected_transcripts = {gene_id: item[2] for gene_id, item in best.items()}
    diagnostics = {
        "models_parsed": len(models),
        "transcript_sequences": sequences_seen,
        "transcript_sequences_matching_models": matched_models,
        "genes_with_valid_candidates": len(genes_with_valid_candidates),
        "representative_genes": len(selected),
        "models_without_matching_sequence": len(models) - matched_models,
        "rejected_invalid_cds": rejected_invalid_cds,
        "ambiguous_codons_in_valid_candidates": ambiguous_codons,
        "selection_order": [
            "MANE Select or MANE Plus Clinical",
            "APPRIS principal",
            "Ensembl canonical",
            "GENCODE basic",
            "longest valid CDS",
            "lexicographically smallest transcript ID",
        ],
        "selected_transcripts": selected_transcripts,
    }
    return selected, diagnostics


def iter_gtex_expression(path: Path) -> tuple[list[str], Iterable[tuple[str, list[float]]]]:
    handle = open_text(path)
    header: list[str] | None = None
    for raw_line in handle:
        line = raw_line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        columns = line.split("\t")
        if columns[0] == "Name":
            if len(columns) < 3:
                handle.close()
                raise ValueError("GTEx table must contain Name, Description, and tissue columns")
            header = columns[2:]
            break
    if header is None:
        handle.close()
        raise ValueError("Could not find a GTEx GCT/TSV header beginning with Name")

    def rows() -> Iterable[tuple[str, list[float]]]:
        try:
            for raw_line in handle:
                columns = raw_line.rstrip("\n").split("\t")
                if len(columns) < len(header) + 2:
                    continue
                yield strip_version(columns[0]), [float(value) for value in columns[2 : 2 + len(header)]]
        finally:
            handle.close()

    return header, rows()


def aggregate(
    gene_counts: dict[str, Counter[str]], gtex_path: Path
) -> tuple[list[str], dict[str, dict[str, float]], dict[str, object]]:
    tissues, expression_rows = iter_gtex_expression(gtex_path)
    weighted = {tissue: {codon: 0.0 for codon in GENETIC_CODE} for tissue in tissues}
    matched_genes = 0
    unmatched_expression_genes = 0
    nonzero_gene_tissue_pairs = 0
    for gene_id, values in expression_rows:
        counts = gene_counts.get(gene_id)
        if counts is None:
            unmatched_expression_genes += 1
            continue
        matched_genes += 1
        for tissue, tpm in zip(tissues, values):
            if tpm <= 0:
                continue
            nonzero_gene_tissue_pairs += 1
            target = weighted[tissue]
            for codon, count in counts.items():
                target[codon] += count * tpm

    baseline = {codon: 0.0 for codon in GENETIC_CODE}
    for counts in gene_counts.values():
        for codon, count in counts.items():
            baseline[codon] += count
    weighted["Human - Representative CDS baseline"] = baseline
    contexts = tissues + ["Human - Representative CDS baseline"]
    diagnostics = {
        "gtex_tissues": len(tissues),
        "matched_expression_genes": matched_genes,
        "unmatched_expression_genes": unmatched_expression_genes,
        "nonzero_gene_tissue_pairs": nonzero_gene_tissue_pairs,
    }
    return contexts, weighted, diagnostics


def slugify(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


def compact(value: float, digits: int = 10) -> str:
    return f"{value:.{digits}f}".rstrip("0").rstrip(".")


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty table: {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def build_tables(
    contexts: list[str], weighted: dict[str, dict[str, float]], output_dir: Path
) -> dict[str, int]:
    families: dict[str, list[str]] = defaultdict(list)
    for codon, amino_acid in GENETIC_CODE.items():
        families[amino_acid].append(codon)
    codon_order = list(GENETIC_CODE)
    long_rows: list[dict[str, object]] = []
    tissue_rows: list[dict[str, object]] = []
    wide_rows: list[dict[str, object]] = []

    for context_order, context in enumerate(contexts, start=1):
        counts = weighted[context]
        total = sum(counts.values())
        if total <= 0:
            raise ValueError(f"No weighted codons for context: {context}")
        scope = "genomic_reference" if context.endswith("baseline") else "tissue"
        family_totals = {aa: sum(counts[c] for c in codons) for aa, codons in families.items()}
        family_max = {aa: max(counts[c] for c in codons) for aa, codons in families.items()}
        tissue_rows.append({
            "context_order": context_order, "tissue": context, "tissue_slug": slugify(context),
            "scope": scope, "total_weighted_codons": compact(total, 4), "method_id": METHOD_ID,
        })
        wide: dict[str, object] = {
            "context_order": context_order, "tissue": context,
            "tissue_slug": slugify(context), "scope": scope,
        }
        for codon_index, codon in enumerate(codon_order, start=1):
            amino_acid = GENETIC_CODE[codon]
            count = counts[codon]
            degeneracy = len(families[amino_acid])
            denominator = family_totals[amino_acid]
            maximum = family_max[amino_acid]
            fraction = count / denominator if denominator else 0.0
            frequency = count / total * 1000.0
            rscu = fraction * degeneracy
            cai_weight = count / maximum if maximum else 0.0
            preferred = maximum > 0 and abs(count - maximum) < 1e-12
            long_rows.append({
                "method_id": METHOD_ID,
                "context_order": context_order,
                "tissue": context,
                "tissue_slug": slugify(context),
                "scope": scope,
                "codon_order": codon_index,
                "codon": codon,
                "amino_acid_1": amino_acid,
                "amino_acid_3": AA3[amino_acid],
                "synonymous_codon_count": degeneracy,
                "weighted_count": compact(count, 4),
                "frequency_per_1000": compact(frequency),
                "synonymous_fraction": compact(fraction),
                "rscu": compact(rscu),
                "cai_weight": compact(cai_weight),
                "preferred": str(preferred).lower(),
                "gc3": int(codon[2] in "GC"),
                "contains_internal_cpg": str("CG" in codon).lower(),
                "contains_internal_tpa": str("TA" in codon).lower(),
            })
            wide[f"{codon}_frequency_per_1000"] = compact(frequency)
            wide[f"{codon}_synonymous_fraction"] = compact(fraction)
            wide[f"{codon}_rscu"] = compact(rscu)
            wide[f"{codon}_cai_weight"] = compact(cai_weight)
            wide[f"{codon}_preferred"] = str(preferred).lower()
        wide_rows.append(wide)

    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / "tissue_codon_preferences.csv", long_rows)
    write_csv(output_dir / "tissue_codon_preferences_wide.csv", wide_rows)
    write_csv(output_dir / "tissues.csv", tissue_rows)
    return {"contexts": len(contexts), "codons": 64, "long_table_rows": len(long_rows)}


def require_official_url(value: str, label: str) -> str:
    if not value.startswith("https://") or value == "OFFICIAL_DOWNLOAD_URL":
        raise ValueError(f"{label} must be the exact HTTPS source URL used for this build")
    return value


def run(args: argparse.Namespace) -> dict[str, object]:
    if not args.accept_gtex_license:
        raise ValueError(f"Review {GTEX_LICENSE_URL} and pass --accept-gtex-license")
    source_urls = {
        "gtex": require_official_url(args.gtex_source_url, "--gtex-source-url"),
        "gencode_gtf": require_official_url(args.gencode_gtf_url, "--gencode-gtf-url"),
        "gencode_transcripts": require_official_url(
            args.gencode_transcripts_url, "--gencode-transcripts-url"
        ),
    }
    for input_path in (args.gtex_gct, args.gencode_gtf, args.gencode_transcripts):
        if not input_path.is_file():
            raise FileNotFoundError(input_path)

    models = load_models(args.gencode_gtf)
    gene_counts, selection_diagnostics = select_representative_genes(models, args.gencode_transcripts)
    if not gene_counts:
        raise ValueError("No valid representative protein-coding genes were produced")
    contexts, weighted, expression_diagnostics = aggregate(gene_counts, args.gtex_gct)
    dimensions = build_tables(contexts, weighted, args.output_dir)

    manifest = {
        "dataset_name": "GenePad Codon Atlas - independent human tissue reconstruction",
        "method_id": METHOD_ID,
        "copyright_holder": args.copyright_holder,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "commercial_status": "GenePad-authored computation; upstream facts and data remain subject to source terms",
        "sources": {
            "gtex": {
                "release": args.gtex_release,
                "access_date": args.gtex_access_date,
                "source_url": source_urls["gtex"],
                "license_url": GTEX_LICENSE_URL,
                "sha256": sha256(args.gtex_gct),
                "input_scope": "unrestricted aggregate gene median TPM only",
            },
            "gencode_gtf": {
                "release": args.gencode_release,
                "access_date": args.gencode_access_date,
                "source_url": source_urls["gencode_gtf"],
                "access_policy_url": GENCODE_ACCESS_URL,
                "sha256": sha256(args.gencode_gtf),
            },
            "gencode_transcripts": {
                "release": args.gencode_release,
                "access_date": args.gencode_access_date,
                "source_url": source_urls["gencode_transcripts"],
                "access_policy_url": GENCODE_ACCESS_URL,
                "sha256": sha256(args.gencode_transcripts),
            },
        },
        "method": {
            "scientific_method_reference": TISSUE_COCOPUTS_CITATION,
            "relationship_to_reference": (
                "The tissue-expression-weighted codon-counting approach follows the "
                "methodology publicly described by TissueCoCoPUTs. GenePad independently "
                "implemented the pipeline and independently generated all numerical outputs."
            ),
            "numerical_input_sources": (
                "Unrestricted aggregate GTEx gene median TPM and GENCODE annotation and "
                "protein-coding transcript sequences; no TissueCoCoPUTs table values are inputs."
            ),
            "unit": "one independently selected representative coding transcript per Ensembl gene",
            "weighting": "representative CDS codon count multiplied by GTEx tissue gene median TPM",
            "stop_codons": "included when GENCODE stop_codon features are present",
            "formulas": {
                "frequency_per_1000": "weighted_count / sum_64_weighted_counts * 1000",
                "synonymous_fraction": "weighted_count / synonymous_family_weighted_count",
                "rscu": "synonymous_fraction * synonymous_codon_count",
                "cai_weight": "weighted_count / max_synonymous_weighted_count",
                "preferred": "cai_weight == 1; ties retained",
            },
        },
        "dimensions": dimensions,
        "diagnostics": {
            "transcript_selection": selection_diagnostics,
            "expression_matching": expression_diagnostics,
        },
        "required_notices": {
            "gtex_attribution_template": (
                "The data used for the analyses described in this product were obtained "
                f"from the GTEx Portal on {args.gtex_access_date}."
            ),
            "staleness_notice_required": True,
            "no_endorsement": True,
        },
        "excluded_sources": [
            "TissueCoCoPUTs data files",
            "controlled-access GTEx/dbGaP donor-level data",
        ],
    }
    (args.output_dir / "provenance.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    (args.output_dir / "ATTRIBUTION.txt").write_text(
        "GenePad Codon Atlas data notice\n\n"
        f"The data used for the analyses described in this product were obtained from "
        f"the GTEx Portal on {args.gtex_access_date}. This build uses GTEx "
        f"{args.gtex_release} and may not reflect the most current or most accurate data "
        "available from the GTEx Portal. GTEx, Broad Institute, NIH, and the U.S. "
        "Government do not endorse this product.\n\n"
        f"Gene annotation and transcript sequences: GENCODE release "
        f"{args.gencode_release}, accessed {args.gencode_access_date}.\n"
        "GENCODE data access: https://www.gencodegenes.org/pages/data_access.html\n\n"
        f"Computation method: {METHOD_ID}.\n"
        "Scientific method reference: the tissue-expression-weighted codon-counting "
        "approach follows the methodology publicly described by TissueCoCoPUTs "
        "(Kames J et al., J Mol Biol. 2020;432(11):3369-3378; "
        "doi:10.1016/j.jmb.2020.01.011).\n"
        "Numerical data sources: unrestricted aggregate GTEx gene median TPM and "
        f"GENCODE release {args.gencode_release} annotation and protein-coding transcript "
        "sequences. GenePad independently implemented the pipeline and generated all "
        "output values; TissueCoCoPUTs tables are not numerical inputs.\n",
        encoding="utf-8",
    )
    return manifest


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--gtex-gct", type=Path, required=True)
    result.add_argument("--gencode-gtf", type=Path, required=True)
    result.add_argument("--gencode-transcripts", type=Path, required=True)
    result.add_argument("--gtex-release", required=True)
    result.add_argument("--gencode-release", required=True)
    result.add_argument("--gtex-access-date", type=parse_date, required=True)
    result.add_argument("--gencode-access-date", type=parse_date, required=True)
    result.add_argument("--gtex-source-url", required=True)
    result.add_argument("--gencode-gtf-url", required=True)
    result.add_argument("--gencode-transcripts-url", required=True)
    result.add_argument("--accept-gtex-license", action="store_true")
    result.add_argument("--copyright-holder", default="GenePad")
    result.add_argument("--output-dir", type=Path, default=Path("data/generated"))
    return result


if __name__ == "__main__":
    manifest = run(parser().parse_args())
    print(json.dumps(manifest["dimensions"], ensure_ascii=False))
