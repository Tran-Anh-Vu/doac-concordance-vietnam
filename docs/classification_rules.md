# DOAC-regimen classification

The primary algorithm follows Appendix A, based on the 2024 ESC guideline and 2021 EHRA Practical Guide. It assesses regimen concordance for research, not clinical prescribing appropriateness.

## Primary ESC/EHRA rules

| DOAC | Renal-threshold nonconcordance | Expected regimen otherwise |
|---|---|---|
| Apixaban | CrCl <15 | 2.5 mg twice daily if CrCl 15 to <30 or at least two of age ≥80 years, weight ≤60 kg and serum creatinine ≥133 µmol/L; otherwise 5 mg twice daily |
| Dabigatran | CrCl <30 | 110 mg twice daily (age ≥80 years) |
| Edoxaban | CrCl <15 | 30 mg once daily if CrCl ≤50 or weight ≤60 kg; otherwise 60 mg once daily |
| Rivaroxaban | CrCl <15 | 15 mg once daily if CrCl <50; otherwise 20 mg once daily |

CrCl is in mL/min and is not rounded before classification. The renal threshold takes priority. Concordance requires both dose strength and frequency to match; lower or higher total daily doses are classified as underdosing or overdosing. Equal daily doses with discordant components require review (none in the study).

Drug interactions were not comprehensively assessed. The additional record review identified no relevant interacting medications for edoxaban or rivaroxaban. See Appendix A for the scope and limitations.

## Alternative ACC/AHA/ACCP/HRS 2023 rules

The sensitivity analysis implements the following operational rules based on Table 7.

| DOAC | Renal-threshold nonconcordance | Expected regimen otherwise |
|---|---|---|
| Apixaban | None in this algorithm | 2.5 mg twice daily if at least two of age ≥80 years, weight ≤60 kg and serum creatinine ≥133 µmol/L; otherwise 5 mg twice daily |
| Dabigatran | CrCl <15 | 75 mg twice daily at CrCl 15–30; 150 mg twice daily above 30 |
| Edoxaban | CrCl <15 or >95 | 30 mg once daily at CrCl 15–50; 60 mg once daily above 50 to 95 |
| Rivaroxaban | None in this algorithm | 15 mg once daily at CrCl ≤50; 20 mg once daily above 50 |

These are research classification rules, not an endorsement of DOAC use in advanced kidney disease.

## Renal-function estimates

Cockcroft–Gault CrCl uses admission weight at both time points, with serum creatinine converted from µmol/L to mg/dL by dividing by 88.4:

`CrCl = (140 - age) * weight_kg / (72 * SCr_mg_dL)`

Multiply by 0.85 for women.

For the CKD-EPI 2021 sensitivity analysis, absolute eGFR replaces CrCl in the primary classifier:

`BSA = sqrt(height_cm * weight_kg / 3600)`

`absolute_eGFR = indexed_eGFR * BSA / 1.73`

BSA uses recorded height and admission weight.

## Patient-related criteria changes

A patient-criteria change is a change in the drug-specific CrCl decision state or in the serum creatinine ≥133 µmol/L criterion when apixaban is involved.

| DOAC | CrCl decision states (mL/min) |
|---|---|
| Apixaban | <15; 15 to <30; ≥30 |
| Dabigatran | <30; ≥30 |
| Edoxaban | <15; 15–50 inclusive; >50 |
| Rivaroxaban | <15; 15 to <50; ≥50 |

For agent switching, both agents are assessed at both time points. Changes in descriptive CrCl categories are reported separately.

## References

- [2024 ESC AF guideline](https://doi.org/10.1093/eurheartj/ehae176)
- [2021 EHRA Practical Guide](https://doi.org/10.1093/europace/euab065)
- [2023 ACC/AHA/ACCP/HRS AF guideline](https://doi.org/10.1161/CIR.0000000000001193)
- [2021 CKD-EPI equation](https://doi.org/10.1056/NEJMoa2102953)
- [Mosteller formula](https://doi.org/10.1056/NEJM198710223171717)
