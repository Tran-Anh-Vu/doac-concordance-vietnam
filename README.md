# DOAC concordance in Vietnam

Analysis code for the manuscript:

**Admission-to-Discharge Transitions in Direct Oral Anticoagulant Regimen Concordance Among Patients Aged 80 Years or Older with Atrial Fibrillation: A Retrospective Paired Cohort Study from Vietnam**

*Frontiers in Cardiovascular Medicine* (Manuscript ID: 1973164).

## Repository contents

- `R/`: classification algorithm, statistical analyses, tables and figures.
- `data/`: input data requirements and data dictionary.
- `docs/`: classification rules and manuscript mapping.

## Requirements

R 4.5.2 and `exact2x2` 1.7.0.

```r
install.packages("exact2x2")
```

## Data availability

Patient-level data are not publicly available. Data requests should be directed to the corresponding author in accordance with the manuscript's Data Availability Statement. Input variables are described in [data/data_dictionary.csv](data/data_dictionary.csv).

## Running the analysis

From the repository root, run the following command with the authorised analysis dataset:

```sh
Rscript R/run_all.R --input "path/to/clean_data.csv" --strict-manuscript
```

The workflow generates Tables 1–7, Supplementary Tables S1–S5, Figures 1–2 and a manuscript comparison report in `outputs/`. Pre-cohort screening counts are taken from the manuscript.

Classification checks can be run without patient data:

```sh
Rscript R/run_all.R --self-test
```

The classification algorithm is intended for research, not clinical prescribing.
