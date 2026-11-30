# ExopherGeneExpressionProfiling
Driscoll Lab at Rutgers University specializes in molecular biology, biochemistry, genetics, functional genomics, and bioinformatics.

For any additional information or consultation regarding the code, please contact Nelson Mejia, Mark Saba, or James Saba via email.

This repository contains R and Python code and notebooks for *C. elegans* gene-expression and regulatory analyses. Workflows include microarray analyses as well as exploratory TRAP-seq, ChIP-seq, promoter, and co-expression analyses.

The first dataset, titled “A Fasting-Responsive Signaling Pathway that Extends Life Span in C. elegans,” is accessible through the DOI: 10.1016/j.celrep.2012.12.018 and the NCBI GEO Accession Number GSE27677.

The second dataset, titled “The Mediator Subunit MDT-15 Confers Metabolic Adaptation to Ingested Material,” can be accessed via the DOI: 10.1371/journal.pgen.1000021 and the NCBI GEO Accession Number GSE9720.

Each microarray dataset requires different normalization, transformation, and processing steps. Review the relevant workflow before running an analysis; methods for one assay should not be assumed to apply to another.

## Repository organization

- `workflows/microarray/`: scripts and notebooks for microarray expression analyses.
- `workflows/trap-seq/`: TRAP-seq notebooks.
- `workflows/chip-seq/`: ChIP-seq notebooks.
- `workflows/regulatory-analysis/`: promoter, motif, and gene-regulatory analysis notebooks and scripts.
- `workflows/co-expression/`: co-expression analysis scripts.
- `notebooks/exploratory/`: exploratory or cleanup notebooks that are not yet organized as reproducible workflows.
- `docs/`: documentation and reference notebooks.

Some legacy files remain at the repository root while their purpose and data provenance are reviewed.

These folders organize work by topic; they do not yet guarantee end-to-end reproducibility. Some notebooks expect files uploaded to Google Colab or mounted from Drive, or use paths under `/content`. Check each notebook's inputs and environment before running it.

## Data and licensing

The MIT license applies to original project materials from the listed copyright holders. GEO datasets and other third-party materials retain their own source attribution and terms; they are not relicensed by this repository.
