# Data directory policy

- `external/`: user-downloaded GTEx/GENCODE inputs; ignored; never distributed.
- `generated/`: output of the independent GenePad pipeline; may be distributed
  only with `provenance.json`, `NOTICE.md`, and satisfied upstream obligations.
- `raw/`, `processed/`: legacy TissueCoCoPUTs prototype material; ignored and
  excluded from every commercial package.

The presence of ignored legacy files in a developer workspace does not grant
permission to redistribute them.
