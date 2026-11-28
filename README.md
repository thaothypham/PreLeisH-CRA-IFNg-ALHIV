# PreLeisH-CRA-IFNg-ALHIV

Custom R scripts for the analyses in:

> **The potential of whole blood interferon-gamma release assay to detect *Leishmania* exposure in people living with HIV: results from the Ethiopian PreLeisH cohort**
> Pham T-T, *et al.* *eBioMedicine* (2026). DOI: [to be added]

The scripts cover baseline statistics, overlap (Venn/Euler) diagrams, correlation analyses, Markov chain modelling and data visualisation.

---

## About the study

This is a diagnostic accuracy sub-study embedded in the **PreLeisH** prospective cohort ([ClinicalTrials.gov NCT03013673](https://clinicaltrials.gov/study/NCT03013673)), conducted in Abdurafi, northwest Ethiopia.

It evaluates a whole blood cytokine release assay (CRA) measuring IFN-γ, IL-2 and IP-10 as a tool to detect asymptomatic *Leishmania* infection in people living with HIV.

**Study groups**
- HIV controls
- Asymptomatic *Leishmania*-infected people living with HIV (AL-HIV)
- Past visceral leishmaniasis patients (pastVL; positive reference group)
- VL-HIV patients
- Non-endemic healthy volunteers (NEHV; age and sex only)

**Reference standard:** composite Leish-DB (rK39-RDT, rK39-ELISA, DAT, urine KAtex, blood PCR).

---

## Repository structure

```
PreLeisH-CRA-IFNg-ALHIV/
├── PreLeisH-CRA-IFNg-ALHIV.Rproj
├── scripts/
│   ├── 01_baseline_characteristics.R
│   ├── 02_venn_diagrams.R
│   ├── 03_correlation_analysis.R
│   └── 04_markov_chain_analysis.R
├── data/      # input data (not included; see Data availability)
└── output/    # created when the scripts run
```

| Script | Purpose | Output folder |
|---|---|---|
| `01_baseline_characteristics.R` | Socio-demographic and clinical characteristics per group; Kruskal–Wallis, Wilcoxon, Fisher's exact and chi-squared tests | `output/baseline/` |
| `02_venn_diagrams.R` | Overlap of CRA IFN-γ, IL-2 and IP-10 positivity, and of CRA vs Leish-DB positivity at M0 | `output/venn/` |
| `03_correlation_analysis.R` | Spearman correlations between CRA IFN-γ and CD4 count, rK39-ELISA, urine KAtex, DAT and blood PCR Ct | `output/correlation/` |
| `04_markov_chain_analysis.R` | First-order Markov chains of POS/NEG transitions between visits; transition heatmaps, trajectory bar plots and alluvial plots | `output/markov/` |

Each script is self-contained and can be run independently.

---

## Statistical methods (summary)

- **Continuous variables:** median (IQR); Kruskal–Wallis test (blood PCR Ct: Wilcoxon rank-sum test)
- **Categorical variables:** n (%); Fisher's exact test with Monte Carlo simulated p-values; chi-squared test where all expected counts allowed it
- **Correlations:** Spearman's rank correlation. CRA IFN-γ values of zero are retained as true negatives.
- **Temporal stability:** first-order Markov chain transition probabilities between POS and NEG results at consecutive visits

Full details are in the Methods section of the paper.

---

## Requirements

- R ≥ 4.2
- Packages:

```r
install.packages(c(
  "readxl", "writexl", "openxlsx", "dplyr", "tidyr", "purrr", "stringr",
  "ggplot2", "patchwork", "scales", "ggalluvial", "markovchain",
  "VennDiagram", "eulerr"
))
```

Each script ends with `sessionInfo()`, which prints the exact R and package versions used.

---

## How to use

1. Clone the repository:
   ```bash
   git clone https://github.com/thaothypham/PreLeisH-CRA-IFNg-ALHIV.git
   ```
2. Open `PreLeisH-CRA-IFNg-ALHIV.Rproj` in RStudio (or set the working directory to the repository root).
3. Place the input files in `data/` (file names are defined at the top of each script).
4. Run the scripts. Results are written to `output/`.

---

## Data availability

Participant-level data are **not included** in this repository, to protect participant confidentiality.

De-identified data may be made available upon reasonable request to the corresponding author, subject to approval by the relevant ethics committees and a data sharing agreement with the Institute of Tropical Medicine Antwerp.

---

## Citation

If you use these scripts, please cite the paper above.

## Contact

**Dr. Thao-Thy Pham**
Clinical Immunology Unit, Institute of Tropical Medicine Antwerp, Belgium
[email address: thaothypham@itg.be]

