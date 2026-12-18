# STAT 380 Final Project: Unintentional Drug Poisoning Deaths in U.S. Counties, 2001–2020

Repository: <https://github.com/NoahYasbin/CDC-WONDER-Multiple-Causes-of-Death>

## Reproduce the report

```bash
git clone https://github.com/NoahYasbin/CDC-WONDER-Multiple-Causes-of-Death.git
cd CDC-WONDER-Multiple-Causes-of-Death
```

Then, from a clean R session in that folder:

```bash
quarto render final_report.qmd
```

This produces `final_report.pdf` in about two minutes. The report runs `analysis.R` first if
`analysis_results.RData` is missing or older than the script. To re-run the analysis on its own:

```bash
Rscript analysis.R
```

## Files

| File | Purpose |
|---|---|
| `Unintentional_Drug_Poisoning_Deaths_by_County_Year_and_Age_2001-2020.csv` | CDC WONDER export (Multiple Cause of Death, 2001–2020), the only input |
| `analysis.R` | Wrangling, grid completion, population interpolation, every model; saves `analysis_results.RData` |
| `final_report.qmd` | Final report: figures, tables, narrative (no code shown) |
| `references.bib` | Bibliography |
| `midpoint_presentation.qmd`, `slides/` | Midpoint presentation (not needed for the report) |

## Requirements

R 4.5.1, Quarto 1.8 with a LaTeX install (`quarto install tinytex`), and these R packages:
tidyverse 2.0.0, MASS 7.3-65, sandwich 3.1.1, patchwork 1.3.2, knitr 1.50, kableExtra 1.4.0.

```r
install.packages(c("tidyverse", "MASS", "sandwich", "patchwork", "knitr", "kableExtra"))
```

Random imputation uses `set.seed(380)`, so results are identical across runs.
