# GenePad Codon Atlas

GenePad Codon Atlas is an independently implemented pipeline for building
human tissue-specific codon statistics from open upstream resources.

## Commercial-use status

The previous prototype directly imported `Tissue_Codon.tsv` from
TissueCoCoPUTs. That prototype is useful for scientific comparison, but it is
not an independently reconstructed GenePad database and must not be shipped in
a commercial product.

The production pipeline now uses only:

1. an unrestricted aggregate GTEx gene median-TPM table;
2. a pinned GENCODE GTF annotation;
3. the matching GENCODE protein-coding transcript FASTA.

The tissue-expression-weighted codon-counting approach follows the methodology
publicly described by TissueCoCoPUTs. GenePad independently selects one
representative coding transcript per gene, extracts its CDS, counts codons,
weights those counts by tissue median TPM, and computes Frequency/1000,
synonymous fraction, RSCU, CAI weight, and preferred codons. The numerical
inputs are GTEx v8 aggregate gene median TPM and GENCODE release 50 annotation
and protein-coding transcript sequences; TissueCoCoPUTs tables are not
numerical inputs.

This design gives GenePad ownership of its code, schema, selection rules, and
original presentation. It does not create exclusive ownership over GTEx or
GENCODE data or over biological facts. See `NOTICE.md` and
`docs/COMMERCIAL_USE_CHECKLIST.md` before release.

## Required inputs

- GTEx unrestricted gene median TPM GCT/TSV file.
- GENCODE GTF for a pinned human release.
- Matching GENCODE protein-coding transcript FASTA.

Store all downloaded inputs under `data/external/`; that directory is ignored
by Git and must not be included in application packages.

## Build

```powershell
python scripts/build_atlas.py `
  --gtex-gct data/external/GTEx_gene_median_tpm.gct.gz `
  --gencode-gtf data/external/gencode.annotation.gtf.gz `
  --gencode-transcripts data/external/gencode.pc_transcripts.fa.gz `
  --gtex-release v8 `
  --gencode-release 50 `
  --gtex-access-date 2026-07-14 `
  --gencode-access-date 2026-07-14 `
  --gtex-source-url "OFFICIAL_DOWNLOAD_URL" `
  --gencode-gtf-url "OFFICIAL_DOWNLOAD_URL" `
  --gencode-transcripts-url "OFFICIAL_DOWNLOAD_URL" `
  --accept-gtex-license `
  --output-dir data/generated
```

The output manifest records source URLs, access dates, hashes, releases, and
the GenePad method version. Do not manually edit generated tables.

## Tests and release check

```powershell
python -m unittest discover -s tests -v
python scripts/check_release.py
python scripts/package_release.py
```

The tests use small synthetic sequences and expression values authored for this
project; they do not contain TissueCoCoPUTs or GTEx records.

`package_release.py` builds the commercial data archive from an explicit
allowlist. It cannot include `data/external`, legacy `data/raw` or
`data/processed`, developer reports, or the old HIVE-derived workbook.
