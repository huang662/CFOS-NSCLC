set -euo pipefail
mkdir -p results/tables/external_benchmark
python /opt/DEEPrior/DEEPrior/DEEPrior.py \
  -i workflow/external_benchmark/deepprior_general_input.tsv \
  -f general \
  -v grch38 \
  -o results/tables/external_benchmark/deepprior_scores.csv
