# Analysis data

Patient-level data are not included in this repository. Requests for data access should be directed to the corresponding author in accordance with the manuscript's Data Availability Statement.

## Input dataset

The analysis requires a UTF-8 CSV file containing the 226 patients receiving a DOAC at admission. Input variables, coding and derived variables are described in [data_dictionary.csv](data_dictionary.csv).

Run from the repository root:

```sh
Rscript R/run_all.R --input "path/to/clean_data.csv"
```

The dataset must contain a unique pseudonymous study identifier. Admission and discharge regimen variables must reflect the documented prescriptions, with dose in mg per administration and frequency in administrations per day. Discharge DOAC regimen fields may be missing for the seven patients outside the paired cohort.

## Missing data

No imputation is performed. Mosteller BSA is calculated from recorded height and admission weight. Required analysis inputs must be complete within the relevant analytic populations.
