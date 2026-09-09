#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_root="$(mktemp -d)"
trap 'rm -rf -- "${test_root}"' EXIT

run_case() {
  local sheet="$1"
  local output="$2"
  Rscript "${repo_dir}/bin/run_methylkit_summary.R" \
    --samplesheet "${repo_dir}/tests/data/${sheet}" \
    --cx-dir "${repo_dir}/tests/data" \
    --gtf "${repo_dir}/tests/data/genes.gtf" \
    --assembly toy \
    --outdir "${output}" \
    --mincov 1 \
    --cores 1 \
    --normalize-coverage false
}

run_case samplesheet_dmr.tsv "${test_root}/dmr"
test -s "${test_root}/dmr/summary_report.html"
test -s "${test_root}/dmr/tables/promoter_5mC.gene_fractions.tsv"
test -s "${test_root}/dmr/tables/gene_body_5hmC.gene_fractions.tsv"
test -s "${test_root}/dmr/dmr/dmr_manifest.tsv"
test "$(find "${test_root}/dmr/dmr" -name '*.all.tsv' | wc -l)" -eq 2

run_case samplesheet_summary_only.tsv "${test_root}/summary"
test -s "${test_root}/summary/summary_report.html"
test -s "${test_root}/summary/dmr/dmr_manifest.tsv"
test "$(find "${test_root}/summary/dmr" -name '*.all.tsv' | wc -l)" -eq 0

echo "Smoke test passed: ${test_root}"
