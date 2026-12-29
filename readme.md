

This repository contains codes to reproduce the analysis described in the [Evolutionary Rewiring of Root Cell-Type Nitrogen Responses](https://www.biorxiv.org/content/10.64898/2026.06.05.730053v1).

## data

- Raw sequencing data from Arabidopsis and tomato sampled at different nitrate conditions is available at the European Nucleotide Archive under Project numbers PRJEB113797 and PRJEB114121. 

- Raw sequencing data from tomato modified TARGET assay is available at PRJNA1548178. 

- Raw proteomics data have been deposited at the ProteomeExchange Consortium (http://proteomecentral.proteomexchange.org) via the PRoteomics IDEntification Database (PRIDE; https://www.ebi.ac.uk/pride/) partner repository with the data set identifier PXD079778.

- Large analyzed files are available at Zenodo: doi:10.5281/zenodo.20342388.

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

Output files generated from the analysis. Annotated Seurat objects are available at Zenodo: doi:10.5281/zenodo.20342388. Two large HTML reports for the comparison analyses, namely src/Comparison/1.0.Integration_Homology_EP.html and src/Comparison/1.0.Integration_Homology_kk.html, are not included in Github and available at Zenodo: doi:10.5281/zenodo.20342388.

## Interactive visualisation

A webserver for the interactive exploration of the data is available at https://scrna.plantsci.cam.ac.uk/patronlab/