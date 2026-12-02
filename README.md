# EpiRepair-CRISPR

**A Multi-Modal Epigenome- and DNA-Repair-Aware Machine Learning Platform for Therapeutic CRISPR-Cas9 Guide Design, High-Fidelity Nuclease Calibration, and Error-Rate Auditing**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24747617.svg)](https://doi.org/10.5281/zenodo.24747617)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-3776AB.svg)](https://www.python.org/)
[![Streamlit App](https://img.shields.io/badge/Streamlit-Interactive%20Suite-FF4B4B.svg)](https://streamlit.io/)

## Overview
**EpiRepair-CRISPR** is an end-to-end computational bioinformatics and translational gene-therapy design suite built in Python 3.12 with **LightGBM** and **Streamlit**. Unlike sequence-only scoring tools (Doench RS2/RS3, CFD), EpiRepair-CRISPR integrates primary-cell chromatin accessibility (ATAC-seq, DNase-I, CpG methylation), microhomology-mediated end joining (MMEJ) frameshift repair dynamics, nearest-neighbor RNA:DNA thermodynamics, high-fidelity nuclease calibration (WT-SpCas9, eSpCas9(1.1), SpCas9-HF1), viral vector & innate immune screening, and automated wet-lab dossier generation.

## Key Benchmark Highlights
* **Primary Human CD4+ T-Cell Frameshift Prediction (n = 1,656 sites):** AUROC = 0.7377 (+0.2418 over sequence-only baselines, DeLong p < 1e-16), achieving **88.74% diploid biallelic knockout accuracy** (11.26% error rate) and **95.30% chromatin accessibility accuracy** in open T cells.
* **Genome-Wide GUIDE-seq Off-Target Specificity (LOGO-CV, 95,829 pairs):** AUROC = 0.9598 (**95.98% specificity accuracy**) and AUPRC = 0.1599 (**1.98x** higher precision-recall than official CFD).
* **High-Fidelity Nuclease Attenuation:** Reduces residual off-target error from 4.02% (WT-SpCas9) to 1.69% (eSpCas9(1.1)) and 1.25% (SpCas9-HF1).
* **Probability Calibration:** 10-bin Expected Calibration Error (ECE) = **3.12%** (96.88% reliability) with 95% Wilson confidence intervals.

## Modular Package Architecture (epirepair/)
1. epirepair.features - Nearest-neighbor RNA:DNA thermodynamics (Tm, dG), flanking MMEJ microhomology frameshift modeling, and sigmoidal chromatin gating.
2. epirepair.offtarget - Biophysical 23-mer mismatch evaluator separating wobble pairs (rG:dT, rU:dG) from purine-purine steric clashes, blended with official CFD priors.
3. epirepair.nucleases - Activity vs. off-target attenuation calibration across WT-SpCas9, eSpCas9(1.1), and SpCas9-HF1.
4. epirepair.oligos - Automated BbsI cloning overhangs, 2-OMe-PS synthetic sgRNAs, ~230 bp flanking NGS primers, and paired dual-sgRNA excision design.
5. epirepair.therapeutics - AAV (4.7 kb) vs. Lentivirus (8.5 kb) cargo solver, TLR7/8 & RIG-I innate immune motif screener, and live Ensembl GRCh38 splice-isoform penetrance audit.
6. epirepair.reporting - Diploid biallelic failure decomposition, 95% Wilson CIs, and one-click Word (.docx) & landscape PDF (.pdf) report builders.

## Quickstart Installation & Launch
`ash
git clone [https://github.com/gbavin2005-glitch/EpiRepair-CRISPR.git](https://github.com/gbavin2005-glitch/EpiRepair-CRISPR.git)
cd EpiRepair-CRISPR
pip install -r requirements.txt
streamlit run app.py
`

## Authors & Citation
* **Bavin G** - Saveetha Institute of Medical and Technical Sciences (SIMATS), Chennai, India
* **Sermaraja R** - Saveetha Institute of Medical and Technical Sciences (SIMATS), Chennai, India

If you use **EpiRepair-CRISPR** in your research, please cite:
> Bavin G, Sermaraja R (2026). *EpiRepair-CRISPR: A Multi-Modal Epigenome- and DNA-Repair-Aware Machine Learning Platform for Therapeutic CRISPR-Cas9 Guide Design, High-Fidelity Nuclease Calibration, and Error-Rate Auditing* (Version 1.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.24747617
