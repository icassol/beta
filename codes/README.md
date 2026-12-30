# Analysis code

R notebooks and scripts for the manuscript. They compute the fifteen parameters for every sampled pair of samples and the eight coefficients of the panel, cache the results, and generate the figures from those caches.

## Layout

The code expects the repository layout: this folder, `codes/`, next to `data/files_tsv/`. Each file locates the repository root by looking for `data/files_tsv/` in its own folder or in the folders above. Caches (`cache_*/`) and intermediate tables (`outputs_*/`) are written to the repository root, and the figures to `figures/`, also at the repository root.

## Order

Run the files in the order of their numbers. Each one reads only what the previous ones wrote.

| File | What it does |
|---|---|
| `01_parameters_and_convergence.Rmd` | Samples the pairs of each cohort and computes the fifteen parameters per pair (`calcular_metricas_par()`); writes `cache_metricas/` and the convergence of the pair sampling (`outputs_convergencia/`) |
| `02_panel_coefficients.Rmd` | Computes the eight coefficients of the panel for the same pairs, on the full table of each cohort (`cache_distancias_suppl/`), and the per-cohort correlations used by the bar figures |
| `03_shared_and_exclusive_taxa.Rmd` | Counts the shared and exclusive taxa of each pair, *a*, *b*, *c* (`cache_incidencia/`) |
| `04_correlations_by_cohort.Rmd` | Per-cohort correlations between the parameters of the two tails |
| `05a_rarefaction.Rmd` | Rarefies each cohort to its tenth percentile of depth and recomputes the parameters (`cache_rarefaccion/`) |
| `05b_rarefaction_presence_absence.Rmd` | The same for the shares of exclusive taxa, and their relation to the depth ratio |
| `05c_rarefaction_all_parameters.Rmd` | Stability of the fifteen parameters under rarefaction |
| `06_exclusive_share_manhattan_log.R` | Share of Manhattan on log-transformed counts carried by taxa present in only one sample |
| `07_partial_correlations.R` | Partial correlations between the coefficients and the two correlated axes, and the number of exclusive taxa against the axes |
| `08_figures_model.R` | Figures of the model, on one pair of the `350_hadza` cohort |
| `08_figures_bars.R` | Bar figures: parameters against parameters and against the eight coefficients, by cohort |
| `08_figures_meta.R` | Meta-analysis figure of the three axes against the eight coefficients (and its table, `fig_meta.csv`) |
| `08_figures_rarefaction.R` | Rarefaction figure |
| `vegan_25_combinations.tex` | The R statement used for each of the twenty-five transformation–coefficient combinations of the preliminary analysis |

The `.Rmd` files can be knitted from RStudio or with `rmarkdown::render()`; the `.R` files are run with `Rscript`. Notebook 01 is the slow step: computing the parameters for all cohorts from scratch takes several hours. Once the caches exist, no file recomputes them.

## Figures

`figures/`, at the repository root, contains the figures of the article.

| Figure | File | Origin |
|---|---|---|
| 1 | `fig_graph_25_combinations.png` | Preliminary analysis of the twenty-five combinations (see `vegan_25_combinations.tex`) |
| 2 | `fig_problem` | `08_figures_model.R` |
| 3 | `fig_two_layers` | `08_figures_model.R` |
| 4 | `fig_tailfit` | `08_figures_model.R` |
| 5 | `fig_neg_vs_pos` | `08_figures_bars.R` |
| 6 | `fig_pos_vs_dist` | `08_figures_bars.R` |
| 7 | `fig_meta` | `08_figures_meta.R` |
| 8 | `fig4_rarefaction` | `08_figures_rarefaction.R` |
| 9 | `fig_fibre_examples` | Practical example on the `174_healthy_fibers` cohort |
| 10 | `fig_convergence.png` | Drawn from the convergence curves written by `01_parameters_and_convergence.Rmd` |

## Reproducibility

The six smallest cohorts (up to 245 samples) use every pair of samples, so a run from scratch reproduces their parameters exactly. In the seven larger cohorts a random sample of 30,000 pairs is drawn, from which 2,000 are used in each analysis; a new run draws different pairs, and the correlations reported in the article change within the sampling error shown in the convergence analysis.

## Requirements

R 4.4.3 with the following packages (versions used): `data.table` 1.17.8, `vegan` 2.7-2, `edgeR` 4.4.2 (Bioconductor), `metafor` 5.0.1, `ggplot2` 4.0.3, `dplyr` 1.2.1, `tidyr` 1.3.1, `tibble`, `scales`, `patchwork` 1.3.2, `knitr` and `rmarkdown` 2.30.
