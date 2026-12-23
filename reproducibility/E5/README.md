# Editorial revision reproducibility (E5–E6)

This directory contains the code used to repeat the Bangladeshi analysis in Great Britain, export the four revised figures and recover the directions of conditional associations from the fitted models. The primary Bangladeshi result in the manuscript uses the UK fit. The Great Britain analysis excludes the Northern Ireland Data Zones whose Bangladeshi counts are recorded as zero in the unified input because there is no separate category in the Northern Ireland source table.

## Inputs and full analysis

From the repository root, place the Unified UK Census Data (2021/2) `variable_tables_csv.zip` archive from the [Geographic Data Service](https://data.geods.ac.uk/dataset/unified-uk-census-data) in `data/raw/`. Place the England/Wales [ONS Census 2021 Output Area to region lookup](https://www.data.gov.uk/dataset/9bca4884-cea8-457d-8585-74fc88ed2e5c/output-area-2021-to-region-december-2021-exact-fit-lookup-in-ew) in `data/raw/OA21_RGN22_LU.csv`, with fields `OA21CD`, `RGN22CD`, `RGN22NM` and `RGN22NMW`. The spatial script obtains the [ONS population-weighted centroids](https://services1.arcgis.com/ESMARspQHYMw9BZ9/arcgis/rest/services/OA_December_2021_EW_PWC_V4/FeatureServer/0) and caches the result locally. The analysis working copy also contained the GeoDS census index archive. The analysis joins the selected thematic tables directly by their area identifier and uses the ONS lookup for English region.

The revision checks used R 4.6.0, `mgm` 1.2-15, `glmnet` 5.0, `spdep` 1.4-2 and `sf` 1.1-1. The revised plots used `ggplot2` 4.0.3. The workflow also requires `dplyr`, `tidyr`, `purrr`, `readr`, `stringr`, `tibble`, `janitor`, `qgraph`, `igraph` and `jsonlite`. Use a fresh analysis directory when recomputing from the source data. The original modelling scripts can reuse previously generated fit and edge files when both exist.

```sh
Rscript --vanilla scripts/run_all.R
```

## Revision outputs

With the core outputs in place, run the following from the repository root. The second argument is an existing output directory. The figure script reads `labels.csv` from that directory, so copy the supplied label map there first if you choose a different output directory.

```sh
Rscript --vanilla reproducibility/E5/run_sensitivity.R . reproducibility/E5
Rscript --vanilla reproducibility/E5/figures.R . reproducibility/E5
```

The sensitivity script validates the saved UK correlation row and the saved UK fit against the edge export before fitting the Great Britain model. The CSVs supplied here report the 38 Pearson comparisons and 31 possible associations with Bangladeshi density, with model-specific ranks, signs and magnitudes. The figure script exports `figure1.png` through `figure4.png` and `signs_uk.csv`, `signs_england.csv` and `signs_adjusted.csv`. These sign files contain the direction of associations with ethnic density for the corresponding saved fits. English region is a node in the England baseline and is excluded from the reported persistence comparison. Reference sample-size and persistence tables are supplied without local paths.

The archived comparisons and sign files are derived from the original saved outputs. The original model files and census extracts can be recreated locally using the pipeline and source inputs above.
