#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export FACTORIV_RESULTS_DIR="${FACTORIV_RESULTS_DIR:-Simulation/output_benchmark}"
Rscript -e 'stopifnot(all(vapply(c("gofar", "glmnet", "nbfar", "DESeq2", "MASS"), requireNamespace, logical(1), quietly = TRUE)))'

workers=()
for family in Linear NB; do
  logs="$FACTORIV_RESULTS_DIR/logs/$family"
  mkdir -p "$logs"
  started=0
  for seed in {123..132}; do
    if [[ -s "$FACTORIV_RESULTS_DIR/$family/seed_$seed.rds" ]]; then continue; fi
    Rscript "Simulation/SimulationStudy_${family}_Benchmark.R" "$seed" >> "$logs/seed_$seed.log" 2>&1 &
    workers+=("$!")
    started=$((started + 1))
  done
  echo "$family: started $started workers"
done
failed=0
for worker in "${workers[@]-}"; do
  if [[ -n "$worker" ]]; then wait "$worker" || failed=1; fi
done
if (( failed )); then
  echo "A benchmark worker failed. See $FACTORIV_RESULTS_DIR/logs." >&2
  exit 1
fi
for family in Linear NB; do
  logs="$FACTORIV_RESULTS_DIR/logs/$family"
  Rscript -e 'source("Simulation/simulate_analysis.R"); summarize_alignment(commandArgs(TRUE)[1], 123:132)' \
    "$FACTORIV_RESULTS_DIR/$family" > "$logs/summary.log" 2>&1
done

Rscript Simulation/output_analysis.R
Rscript Simulation/plot_feature_rankings.R
Rscript Simulation/plot_feature_rankings.R "$FACTORIV_RESULTS_DIR" "$FACTORIV_RESULTS_DIR/plots" pearson
if [[ "${FACTORIV_SCREEN_SCORES:-1}" == "1" ]]; then
  Rscript Simulation/summarize_manuscript_benchmark.R
fi
