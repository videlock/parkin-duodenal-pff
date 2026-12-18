# Duodenal α-synuclein fibrils in parkin-null and wildtype mice

**[Browse the analysis reports](https://videlock.github.io/parkin-duodenal-pff/)** · [All eight reports with R code (PDF)](docs/analysis_reports.pdf) · [Supplementary material (PDF)](docs/supplement/supplementary_material.pdf)

To read offline, download and extract the repository and open `docs/index.html` in a browser. No R installation is needed.

To reproduce the analyses, open a terminal in the extracted repository folder containing `_quarto.yml` and `code/`. After setup, run `Rscript code/run_all.R` for the full study or render a single report with a command such as `quarto render analysis/01_study_population.qmd`.

## Set up the project

1. Extract `pko_tabular_data.zip` from [Figshare](https://doi.org/10.6084/m9.figshare.35309632) alongside `code/`. The reserved DOI becomes public on publication. Reviewers can use the private download.
2. Keep both `pko_tabular_data/data/` and `pko_tabular_data/source_data/` intact. Install the packages below in R. Install [Quarto](https://quarto.org/) to render HTML and both PDFs.
3. For complete micrographs in Figure 1, extract the optional `images.zip` at the project root and install the R package `magick`. The tables alone generate all statistical results, the full supplement and a labeled Figure 1 preview.

```r
install.packages(c("MASS", "tidyverse", "emmeans", "car",
                   "ggbeeswarm", "cowplot", "jsonlite", "digest", "png",
                   "knitr", "rmarkdown"))
```

## Find a result

| Manuscript result | Interactive document |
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
| Journal supplement | [Figure S1 and Tables S1–S3](supplement/supplementary_material.qmd) |

## Reproduce the complete study

Run `Rscript code/run_all.R` in a terminal or `source("code/run_all.R")` in R. The runner executes the same model chunks used in the documents, verifies manuscript values and exports the figures and tables. With Quarto installed it also builds the reader reports. To build only the reader collection, run `quarto render` in a terminal at the project root.

## Where the files go

Quarto writes the HTML reports and PDFs directly to `docs/`. GitHub Pages serves this folder from `main`. To update the site, render with the full image set, check `docs/index.html`, then commit and push the updated reports with their sources. No copying is needed.

The R scripts save working files, figure exports, tables and logs in `results/`. This folder stays on your computer.

- Open `docs/index.html` to check the site locally.
- For Figshare, use `docs/analysis_reports.pdf`. Run `quarto render analysis_reports.qmd` to rebuild just this bookmarked PDF.
- Submit `docs/supplement/supplementary_material.pdf` with the article.
- See `results/manuscript_results.txt` for the main estimates and `results/sex_estimates.csv` for exploratory contrasts.

[Detailed instructions](README.txt) cover alternative data paths, TIFF reconstruction, the permutation cache and output files. See the [data dictionary](DATA_DICTIONARY.txt), [assay notes](ASSAY_NOTES.txt), [figure map](FIGURE_MAP.csv) and [reference checks](STATUS.txt) for provenance and interpretation.
