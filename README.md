# miR-194-Radiation

**R code pipeline and data availability links for the study: "Evolutionarily Conserved Serum miR-194-5p Operates as a Core Theranostic Node in Mitigating Radiation-Induced Hematopoietic Injury"**

---

## 1. Overview

This repository contains the complete, unified R language workflow utilized in our paper to process and visualize cross-species serum miRNA transcriptomics datasets from Rhesus macaques (*Macaca mulatta*) and C57BL/6J mice exposed to total-body irradiation (TBI).

We formulated a streamlined pipeline to map the upstream regulatory mechanisms and downstream target networks of miR-194-5p:
`Regulation Axis: TBI -> ROS Accrual -> p53/STAT3/NF-κB -> miR-194-5p Repression -> Apoptosis`

This consolidated script handles:

*   **Figure 1**: Global dataset quality control, cross-species absolute white blood cell (WBC) depletion kinetics, and differential volcano plotting of radiation-responsive miRNAs.
*   **Figure 2**: Pharmacological rescue boxplots (Gamma-tocotrienol & Amifostine interventions), Venn diagram transcriptomic intersections, and 22-bp mature sequence evolutionary alignments.
*   **Figure 3**: Promoter sequence multiple sequence alignments (MSA), phylogenetic identity matrices, and upstream transcription factor binding site (TFBS) spatial mapping tracks.
*   **Figure 4**: Theranostic regulatory Topo-networks, thermodynamic hybridization base-pairing duplexes, GO/KEGG functional enrichment bubble charts, and the overarching pathological/rescue mechanism flowcharts.

## 2. Dependencies & Usage

The code is written in R and relies on the following core packages for data wrangling and publication-quality visualization:
*   `ggplot2`, `patchwork`, `ggrepel` (Visualization & Layout)
*   `dplyr`, `readxl` (Data manipulation & IO)

**To run the pipeline:**
1. Clone this repository to your local machine.
2. Download the original supplementary Excel data (`aal2408_Table_S1.xlsx`) and adjust the `data_path` variable in the script.
3. Source the script. All 4 main figures will be generated and saved as high-resolution PDF vector graphics directly to your specified output directory.

## 3. Data Access

The peer-reviewed datasets analyzed by our code are hosted on public repositories:

*   **Cross-species Transcriptomics Dataset**: [GEO Accession Link (To be updated)]
*   **Original Supplementary Matrices**: Adapted from [Sci Transl Med 2017 & 2015 Supplementary Materials]

---
*Maintainer: [Your Name/GitHub ID] | For bug reports or feature requests, please open an issue.*
