#!/usr/bin/env bash
set -euo pipefail
if ls workflow/external_benchmark/oncofuse/*.jar >/dev/null 2>&1; then
  echo "Oncofuse jar detected; add the project-specific command here after verifying the license and input schema." > results/tables/external_benchmark/oncofuse_status.txt
else
  mkdir -p results/tables/external_benchmark
  echo "blocked: no legally obtained Oncofuse executable package was available in workflow/external_benchmark/oncofuse" > results/tables/external_benchmark/oncofuse_status.txt
fi
