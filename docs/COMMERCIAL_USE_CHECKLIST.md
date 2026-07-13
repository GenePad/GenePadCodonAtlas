# Commercial release checklist

This is an engineering compliance checklist, not legal advice. Obtain review
from qualified counsel before first commercial distribution and whenever an
upstream license changes.

## Required before every release

- [ ] Only unrestricted aggregate GTEx data was used; no dbGaP controlled data.
- [ ] The GTEx Portal license was reviewed on the recorded access date.
- [ ] GTEx attribution with the actual access date is visible in the product.
- [ ] The product either uses the current GTEx release or conspicuously labels
      the embedded release as potentially outdated.
- [ ] The exact GENCODE release and official URLs are recorded.
- [ ] SHA-256 hashes in `provenance.json` match the build inputs.
- [ ] `method_id` begins with `genepad-independent-`.
- [ ] No TissueCoCoPUTs raw/processed files or workbooks are in the package.
- [ ] No FDA, NIH, GTEx, Broad, GENCODE, or NCBI logo is used.
- [ ] No wording implies endorsement by an upstream institution.
- [ ] `LICENSE`, `NOTICE.md`, and the generated provenance file ship with the
      relevant product/data package.
- [ ] `python scripts/check_release.py` succeeds.

## Copyright claim boundary

GenePad may claim rights in its independently written code, documentation,
schema, representative-transcript selection, scoring configuration, curation,
and protectable selection/arrangement. Do not claim exclusive ownership of
upstream sequences, GTEx measurements, accession identifiers, or individual
codon-frequency facts.
