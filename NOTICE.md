# Third-party notices and attribution requirements

This repository contains GenePad-authored code. It is designed to generate a
new codon atlas from separately obtained upstream data. Third-party source data
must not be committed to or bundled with the GenePad source or application.

## GTEx Portal

Only unrestricted, aggregate GTEx expression tables may be used. Do not use
controlled-access donor-level GTEx/dbGaP data in a distributable product.

Each commercial release containing derived GTEx statistics must display the
GTEx attribution requested by the GTEx Portal, including the actual access
date. It must also either use the current GTEx release or conspicuously state
that the product may not reflect the current or most accurate GTEx data. The
product must not imply GTEx, Broad Institute, NIH, or U.S. Government
endorsement.

License: https://gtexportal.org/home/license

## GENCODE

GENCODE states that all project data is open access. Record the exact release,
download URL, access date, and SHA-256 hash for every input file. Cite the
relevant GENCODE release/publication in product documentation.

Data access: https://www.gencodegenes.org/pages/data_access.html

## NCBI

If NCBI molecular data is used, preserve the NCBI disclaimer and attribution.
NCBI places no restrictions on molecular-data use or distribution, but warns
that original submitters may assert rights in some submitted material.

Policy: https://www.ncbi.nlm.nih.gov/home/about/policies/

## TissueCoCoPUTs

The tissue-expression-weighted codon-counting approach used by GenePad follows
the methodology publicly described by TissueCoCoPUTs:

Kames J et al. TissueCoCoPUTs: Novel Human Tissue-Specific Codon and
Codon-Pair Usage Tables Based on Differential Tissue Gene Expression.
J Mol Biol. 2020;432(11):3369-3378. doi:10.1016/j.jmb.2020.01.011.

The numerical inputs are unrestricted aggregate GTEx gene median TPM and
GENCODE annotation and protein-coding transcript sequences. GenePad
independently implemented the pipeline and generated the output values. No
TissueCoCoPUTs download, row, count table, normalized table, or derived
workbook is a numerical input or part of the GenePad distributable dataset.
