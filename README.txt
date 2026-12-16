DUODENAL α-SYNUCLEIN SEEDING IN PARKIN-NULL AND WILDTYPE MICE
Reproducing the analyses and Figure 1

QUICK START

1. Download and extract the parkin-duodenal-pff repository from GitHub.
   The top-level folder containing PKO.Rproj and code/ is the project folder.
   Run all commands below from that folder.

2. Download pko_tabular_data.zip from Figshare. Extract it so that
   pko_tabular_data/ sits beside code/ in the project folder.
   Keep data/ and source_data/ together inside pko_tabular_data/.
   Check that these paths exist relative to the project folder.

   code/run_all.R
   pko_tabular_data/data/per_animal_master.csv
   pko_tabular_data/source_data/Challenging Beam/inputs/beam.txt

3. Install the R packages once from the R console. The analysis was tested
   with R 4.6.2 and Cairo PDF support. See sessionInfo.txt for package versions.

   install.packages(c("MASS", "tidyverse", "emmeans", "car", "survival",
                      "ggbeeswarm", "cowplot", "jsonlite", "digest", "png"))

4. Open PKO.Rproj in RStudio. In the R console, run

   source("code/run_all.R")

   Or open a terminal in the project folder and run

   Rscript code/run_all.R

The working directory is the folder that contains code/. Do not change into
code/ or move individual CSV files. No Git, Quarto, or Python installation is
needed for the numerical analyses. The 20,000 permutations take several minutes.
Results, checksums and logs go into results/. The input tables are never edited.

DATA SOURCE

Figshare dataset identifier (reserved)   10.6084/m9.figshare.35309632
https://doi.org/10.6084/m9.figshare.35309632

The DOI resolves after publication. A reviewer with private access can use
the same folder structure. The study includes 37 mice. Brainstem endpoints
are available for 35. Mouse IDs link assays. See ASSAY_NOTES.txt,
DATA_DICTIONARY.txt and FIGURE_MAP.csv for the definitions and panel sources.

FIGURE 1

With the tables alone, results/figure1_preview.pdf and .png contain all six
quantitative panels C through H. Each unavailable micrograph in A or B has a
text label with the mouse and section ID. The inset arrows appear only when
the inset is present. A preview always has a separate filename.

For the complete figure install the image package in R.

   install.packages("magick")

Choose one way to supply images.

* Ready-made PNGs. Extract the optional images.zip from Figshare so that
  images/ sits beside code/ in the project folder. The five PNGs
  belong in images/figure_crops/ with the names listed in FIGURE_MAP.csv.

* Original section data. Put brainstem_pS129_sections/ alongside
  pko_tabular_data/. Only image_manifest.csv and the five TIFFs below are
  needed for the figure. Keep the names and capitalization unchanged.

    4691-3_XY05-01_10x.tif
    6825-2_XY13-05_10x.tif
    4723-2_XY09-01_10x.tif
    4719-1_XY01-09R_10x.tif
    6835-3_XY01-13R_10x.tif

  In a Python 3 environment install NumPy and Pillow, for example with

    python3 -m pip install numpy "Pillow>=9.1"

  When no figure crops are present and the manifest is available, run_all.R
  tries to regenerate the crops using python3. Set PKO_PYTHON to the path
  of the desired Python executable if necessary. See results/recrop.log.
  If any crops are already present, the script leaves them in place.
  To rebuild a partial set or refresh the images explicitly, run

    python3 code/recrop_representative_dmv_figshare.py brainstem_pS129_sections

After adding images to an existing analysis, only the layout needs to run
again. From the project folder use

   Rscript code/figure_layout.R

With all five images, the files are results/figure1_refined.pdf and .png.
The optional R package svglite adds SVG. Check results/figure_layout.log for
the output name from the most recent full run. An earlier complete figure
is preserved when a later run creates a preview.

CHECK THE RUN

The console should report PASS for the manuscript checks and give the path
to results/. The analysis checks the mouse labels, 120 inclusions, 369 completed
beam trials, 337 eligible traversal times, 259 DMV outlines and nine censored
IL-1β observations. A model for the lighter staining batch alone can reach
its iteration limit. The full cohort and darker-batch sensitivity models
are separate from that fit.

The reference SOURCE_MANIFEST.csv lists the harmonized inputs, the five
TIFFs, their manifest and five display PNGs. The generated source_manifest.csv
in results/ gives hashes for the tables actually analyzed. An original
master table has a different hash from the harmonized table. See the
tabular data/PROVENANCE.txt for the prior checksum.

The main results are in results/reframe_numbers.txt. The remaining outputs
include the following files and folders under results/.

  per_animal_analysis.csv   Mouse-level table with harmonized beam columns
  beam_by_mouse.csv         Trial counts and means by mouse and time point
  source_manifest.csv       Relative paths and SHA-256 hashes of model inputs
  manuscript_checks.csv     Two PFF-only correlation checks
  panels/                   Individual plots and panels.rds for figure assembly
  cross_tissue_output/      Exploratory tests, plots and sensitivity analyses
  sessionInfo.txt           Software versions from the local main analysis
  *.log                     Console output from each step of run_all.R

Scripts can also run individually from the project folder in this order.

   Rscript code/main_analysis.R
   Rscript code/manuscript_checks.R
   Rscript code/cross_tissue_analysis.R
   Rscript code/figure_layout.R

OTHER DATA LOCATIONS

The default is pko_tabular_data/ beside code/. The scripts also recognize
data_FigShare/pko_tabular_data/, a previously unpacked data/ and source_data/
pair in the project folder, and ../data_FigShare/pko_tabular_data/, in that
order. The runner prints the chosen folder. To select an external download
explicitly in RStudio, use the path to the parent of data/ and source_data/.

   Sys.setenv(PKO_TABULAR_DIR = "/path/to/pko_tabular_data")
   source("code/run_all.R")

If the runner reports a missing input, check for an extra folder created
during extraction. Supply the complete tabular folder from one version.
The optional dot-blot scans, other microscopy TIFFs and behavioral videos
are unnecessary for the models.
