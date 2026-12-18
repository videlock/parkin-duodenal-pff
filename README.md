# Duodenal α-synuclein fibrils in parkin-null and wildtype mice

This repository contains the analysis code, figures and supplementary tables for a study of duodenal α-synuclein fibrils in parkin-null and wildtype mice.

**[Browse the analysis reports](https://videlock.github.io/parkin-duodenal-pff/)** · [All eight reports with R code (PDF)](docs/analysis_reports.pdf) · [Figure S1 and Tables S1–S3 (PDF)](docs/supplement/supplementary_material.pdf)

To read offline, download and extract the repository and open `docs/index.html` in a browser. The reports include the code and results. You only need R and the study data to rerun the analyses.

## Set up the project

1. Download and extract the repository. Open a terminal in the folder containing `_quarto.yml` and `code/`. Run all terminal commands from this folder.
2. Extract `pko_tabular_data.zip` beside `code/`. Keep `pko_tabular_data/data/` and `pko_tabular_data/source_data/` intact. The Figshare dataset DOI is [10.6084/m9.figshare.35309632.v1](https://doi.org/10.6084/m9.figshare.35309632.v1).
3. Use R with Cairo PDF support and install the packages below in R. To rebuild the HTML reports and PDFs, install [Quarto](https://quarto.org/) with Typst support.

```r
install.packages(c("MASS", "tidyverse", "emmeans", "car",
                   "ggbeeswarm", "cowplot", "jsonlite", "digest", "png",
                   "knitr", "rmarkdown"))
```

The tables alone reproduce the statistical results, the supplement and a Figure 1 preview with labels in place of the micrographs. For the complete figure, extract `images.zip` so that the five PNGs are in `images/figure_crops/` and run `install.packages("magick")` in R.

## Run the analyses

Run `Rscript code/run_all.R` in the terminal or `source("code/run_all.R")` in R. This runs the models, checks the manuscript estimates and exports figures and tables. If Quarto is installed, it also rebuilds the reports. The first run includes 20,000 permutation draws and can take several minutes.

To rebuild only the reports, run `quarto render`. For a single report, supply its source path, for example `quarto render analysis/01_study_population.qmd`.

## Find a result

| Manuscript result | Quarto source file |
|---|---|
| Group sizes and available observations | [Study population](analysis/01_study_population.qmd) |
| Weight, pellets and water content | [Gastrointestinal outcomes](analysis/02_weight_and_gastrointestinal.qmd) |
| Figure 1C–D and tissue sensitivity analyses | [Brainstem pathology](analysis/03_brainstem_pathology.qmd) |
| Figure 1E–G and local associations | [Duodenal pathology](analysis/04_duodenal_pathology.qmd) |
| Gut–brain correlations | [Cross-tissue associations](analysis/05_cross_tissue_associations.qmd) |
| Figure 1H and traversal time | [Motor performance](analysis/06_motor_performance.qmd) |
| Sex contrasts and treatment-by-sex tests | [Sex as a biological variable](analysis/07_sex_as_a_biological_variable.qmd) |
| Exploratory 20,000-draw test | [Permutation analysis](analysis/08_permutation.qmd) |
| Figure assembly | [Figure 1](figures/figure_1.qmd) · [Figure S1](figures/figure_s1.qmd) |
| Supplementary material | [Figure S1 and Tables S1–S3](supplement/supplementary_material.qmd) |

## Find the outputs

Quarto writes the reports to `docs/`. Open `docs/index.html` to navigate them. The combined PDF is `docs/analysis_reports.pdf` and the supplement is `docs/supplement/supplementary_material.pdf`.

The R scripts save tables, figure exports and logs in `results/`. Start with `results/manuscript_results.txt` for the main estimates and `results/sex_estimates.csv` for exploratory contrasts.

[Detailed instructions](README.txt) cover alternative data paths, TIFF reconstruction, the permutation cache and output files. See the [data dictionary](DATA_DICTIONARY.txt), [assay notes](ASSAY_NOTES.txt), [figure map](FIGURE_MAP.csv) and [reference checks](STATUS.txt) for provenance and interpretation.
