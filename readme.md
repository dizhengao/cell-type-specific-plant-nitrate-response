# Nitrate single-cell

This repository contains codes to reproduce the analysis described in Evolutionary Rewiring of Root Cell-Type Nitrogen Responses
 (https://www.biorxiv.org/content/10.64898/2026.06.05.730053v1).

## data

Sequencing data is available at the European Nucleotide Archive under Project numbers PRJEB113797 and PRJEB114121. Raw proteomics data have been deposited at the ProteomeExchange Consortium (http://proteomecentral.proteomexchange.org) via the PRoteomics IDEntification Database (PRIDE; https://www.ebi.ac.uk/pride/) partner repository with the data set identifier PXD079778.

Analyzed files are available at Zenodo: doi:10.5281/zenodo.20342388.

## src

R markdown files and knitted html reports of the analysis.

```text
src/
├── Arabidopsis/  - bulk, scRNA-seq, and proteomics analyses of Arabidopsis roots grown under different nitrate conditions
├── Tomato/       - bulk and scRNA-seq analyses of tomato roots grown under different nitrate conditions
├── Comparison/   - scRNA-seq comparison analyses of Arabidopsis and tomato roots grown under different nitrate conditions
└── TARGET/       - analysis of tomato hairy root scRNA-seq obtained from a modified TARGET assay
```

## references

Reference files used in the analysis.

## results

Output files generated from the analysis. Large Seurat objects are not included in this repository and can be downloaded from Zenodo: doi:10.5281/zenodo.20342388. The very large HTML reports for the comparison analyses, namely src/Comparison/1.0.Integration_Homology_EP.html and src/Comparison/1.0.Integration_Homology_kk.html, are intentionally excluded from this repository to avoid GitHub size limits.

## Interactive visualisation

A webserver for the interactive exploration of the data is available at https://scoop-related-nearby.ngrok-free.dev. We are in the process of moving it to a permanent server.