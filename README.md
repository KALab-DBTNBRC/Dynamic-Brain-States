# Dynamic Brain States

Companion code for **Familial and Genetic Contributions to Dynamic Brain-State Organization: Association with Alcohol Consumption in a Twin Cohort**.

## Repository guide

| Folder | Manuscript analysis |
|---|---|
| `01_component_selection` | ICA quality features, classification, retained component selection (steps 01–04) |
| `02_clustering` | Concatenation and consensus stability (steps 05–09; Supplementary Figure S1 / Table S1) |
| `03_spatial_characterization` | Centroid visualization, reconstruction and atlas overlap (steps 10–14; Figure 1, Supplementary Figures S2/S3) |
| `04_statistical_analysis` | ACE models and continuous/ordinal regression (steps 15 and 17) |
| `05_figures` | Main Figures 1–3 and Supplementary Figures S2/S3 |
| `06_tables` | Main Tables 1–2 and Supplementary Tables S2–S5 |
| `supplementary_data` | Supplied Supplementary Files S1–S3 |
| `legacy` | Earlier clustering and its helper functions, Pearson heritability and alternate ACE table scripts; not the final methods |

Run from the repository root unless a script specifies otherwise. Read each script's usage header. The step numbers are identifiers, not a fully automated execution sequence: centroid reconstruction (12) may precede resampling (11). Python 3.12.10, R 4.4.1 and MATLAB R2023b are the manuscript-reported versions. Python packages include numpy, scipy, pandas, nibabel, nilearn, matplotlib, numba, statsmodels, openpyxl, python-calamine, Pillow and python-docx. R scripts declare their packages; MATLAB requires Statistics and Machine Learning Toolbox and, for the legacy clustering script, TbCAPs.

## Reproducibility status

This is an organized source snapshot, not a verified end-to-end pipeline. See the limitations below before public release. Several scripts require local paths and missing inputs; no model was rerun. The journal submission and cover letter are deliberately outside the repository. Confirm HCP data-use permissions before publishing supplementary CSVs. No license has been assigned; authors should select one.

## Current snapshot and limitations

- Supplementary File S1 is the supplied corrected classification output (298 rows, 43 Signal, 255 Noise; last Signal index 69). It is a preliminary assessment, not the final visually retained 64-component list. The classifier's header handling and original index alignment remain unverified.
- Supplementary File S2 is the d100 component assessment (99 rows, 38 Signal, 61 Noise); S3 contains CAP-level Yeo correlations (68 entries). All three CSVs match the final submission package. Supplementary Figure S1 is consensus clustering (step 06 produces quicklook panels); Supplementary Figure S2 is spatial characterization; S3 is the ICA dimensionality comparison.
- Figure 3 uses the corrected source: ordinal absolute-difference, linear signed-difference and linear mixed-effects estimates for panel C. Usage: `python 05_figures/figure_03.py PI_RESULTS.xlsx MASTER.xlsx OUT_DIR LINEAR_RESULTS.xlsx`. The input workbooks are not distributed here; obtain authorized copies.
- Legacy scripts are historical, not substitutes for final methods. The final full-cohort clustering and temporal metric extraction script is now included as `02_clustering/step09_run_clustering_K4_labels_dynamics.m`. It uses TR = 0.72 s and a custom heuristic AMI score. Run with authorized `all_subjects_twins64.mat` in the working directory. The original 200-prototype generation script remains unavailable. The legacy 125-frame consensus script is not a substitute for that procedure. Saved participant-level MAT outputs are not distributed. The final analytical master dataset uses TR = 0.72 s for dwell time and appearance rate. The original subject-order mapping remains necessary for independent verification. Independent-cohort spatial correspondence and additional sensitivity analyses are not included.
- Local paths, input schemas, software attribution and full runtime reproducibility require author verification. No participant-level HCP workbooks are included.

- Historical consensus helpers in `legacy/` are provided for provenance only. They use different settings from the final consensus analysis and should not be used to reproduce the reported results. The MATLAB consensus implementation in step 06 uses `Start=plus`; confirm initialization against the manuscript before claiming exact reproduction.
