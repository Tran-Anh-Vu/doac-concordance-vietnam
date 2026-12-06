# Manuscript-to-code map

Manuscript 1973164 (revised 2 December 2026). Scripts are in `R/`.

| Manuscript item | Analysis script(s) | Generated output |
|---|---|---|
| Methods: data preparation and renal estimates | `01_data_preparation.R` | Derived analysis variables |
| Appendix A: primary ESC/EHRA classification | `02_concordance_algorithm.R` | Admission and discharge regimen states |
| Table 1 | `01_data_preparation.R`, `06_tables.R` | `Table_1.csv` / `.html` |
| Table 2: primary paired analysis | `03_primary_analysis.R`, `06_tables.R` | `Table_2.csv` / `.html` |
| Table 3: admission-to-discharge status matrix | `04_secondary_analysis.R`, `06_tables.R` | `Table_3.csv` / `.html` |
| Table 4: DOAC agent transition matrix | `04_secondary_analysis.R`, `06_tables.R` | `Table_4.csv` / `.html` |
| Table 5: drug-specific concordance | `04_secondary_analysis.R`, `06_tables.R` | `Table_5.csv` / `.html` |
| Table 6: discharge anticoagulation strategy by CrCl | `04_secondary_analysis.R`, `06_tables.R` | `Table_6.csv` / `.html` |
| Table 7: primary and eight sensitivity analyses | `03_primary_analysis.R`, `05_sensitivity_analysis.R`, `06_tables.R` | `Table_7.csv` / `.html` |
| Supplementary Table S1: full baseline characteristics | `06_tables.R` | `Supplementary_Table_S1.csv` / `.html` |
| Supplementary Table S2: seven nonpaired patients | `06_tables.R` | `Supplementary_Table_S2.csv` / `.html` |
| Supplementary Table S3: regimen and patient-criteria changes | `04_secondary_analysis.R`, `06_tables.R` | `Supplementary_Table_S3.csv` / `.html` |
| Supplementary Table S4: descriptive contributions to paired RD | `04_secondary_analysis.R`, `06_tables.R` | `Supplementary_Table_S4.csv` / `.html` |
| Supplementary Table S5: alternative classification matrices | `02_concordance_algorithm.R`, `05_sensitivity_analysis.R`, `06_tables.R` | `Supplementary_Table_S5.csv` / `.html` |
| Figure 1: participant flow | `07_figures.R` | `Figure_1_Participant_flow.*` |
| Figure 2: alluvial plot | `04_secondary_analysis.R`, `07_figures.R` | `Figure_2_DOAC_regimen_transitions.*` |

`validate_manuscript.R` compares calculated results with manuscript values without altering the results.

Pre-cohort screening counts in Figure 1 are taken from the manuscript; patient-level analyses use the authorised dataset.
