# Factor IV simulations

Run the commands below from the repository root.

## Install dependencies

In R, install the benchmark packages and the compatible Bioconductor release for your R version.

```r
install.packages(c("BiocManager", "remotes", "glmnet"))
BiocManager::install("DESeq2")
remotes::install_github("amishra-stats/gofar")
remotes::install_github("amishra-stats/nbfar")
```

The benchmark also uses MASS, a recommended R package. The local fits used gofar 0.1, nbfar 0.1, glmnet 5.2, MASS 7.3-65, and DESeq2 1.54.2. The installation commands select the currently available revisions. Record your package versions when comparing results.

## Replicated benchmark

Each of the eight settings uses seeds 123–132, 200 observations, 100 exposures, 40 instruments, and a rank-three generating map. Gaussian and negative binomial exposures each have a continuous outcome. Endogeneity comes from either an unobserved confounder or a shared error draw affecting five exposures. The structural coefficient is either fully aligned with the loading space or contains an orthogonal component of norm 0.8.

- `SimulationStudy_Linear_Benchmark.R` fits Gaussian Factor IV, Gaussian Ridge IV, and feature-wise OLS.
- `SimulationStudy_NB_Benchmark.R` fits NB-FAR, log-link NB Ridge IV, DESeq2, and feature-wise NB regression.
- Both fit scripts source `simulate_data.R` and `simulate_analysis.R`. They save the IV estimates with and without Benjamini–Hochberg screening at 0.05 across fitted directions.
- `SimulationStudy.Rmd` contains the separate single-run illustrations. Rendering it requires rmarkdown, ggplot2, dplyr, and tidyr in addition to the benchmark packages. Knit from the notebook directory.

Run all seeds in parallel and generate the summaries. The launcher can start up to 20 workers and reuses existing seed files. Use a fresh results directory for a full rerun.

```bash
FACTORIV_RESULTS_DIR=Simulation/output_benchmark_reproduction \
  bash Simulation/run_sparse_shared_error_benchmark.sh
```

To run one seed per family in a separate folder:

```bash
export FACTORIV_RESULTS_DIR=Simulation/output_benchmark_smoke
Rscript Simulation/SimulationStudy_Linear_Benchmark.R 123
Rscript Simulation/SimulationStudy_NB_Benchmark.R 123
```

The full launcher writes per-seed RDS files under `Linear/` and `NB/`, logs under `logs/`, and tables and figures under `plots/`. The manuscript table is `plots/main_methods_comparison.tex`, with a CSV of the same summary. The IV columns report projection RMSE with Monte Carlo standard errors. The association columns use Spearman correlations of absolute raw coefficient ranks against the absolute generating projected effects.

Regenerate the manuscript table from a completed run without refitting:

```bash
Rscript Simulation/plot_feature_rankings.R Simulation/output_benchmark_reproduction
Rscript Simulation/summarize_manuscript_benchmark.R Simulation/output_benchmark_reproduction
```

## Identification gap

`identification_gap.R` implements the two Gaussian designs described in the supplement. One varies the orthogonal component while pairing identical observed datasets. The other generates outcomes from a fixed partially aligned structural effect. Both compare squared Euclidean error against the projected and full effects across sample sizes. The oracle fit uses the generating loadings and verifies the squared identification gap within each replicate.

```bash
Rscript Simulation/identification_gap.R Simulation/output_identification_gap
```

The default run fits 150 replicates at each sample size in each design. Append an integer such as `1` for a shorter run at the same sample sizes. The script writes replicate errors, summary means and Monte Carlo standard errors, and a PDF. This driver reconstructs the documented designs with seed 123. The original run script and seeds were unavailable, so the resulting Monte Carlo values and figure layout can differ from the supplement.

The analytic identification-gap figure uses base R:

```bash
Rscript Simulation/identification_gap_theory.R Simulation/output_identification_gap/identification_gap_theory.pdf
```
