#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_root="$(mktemp -d)"
trap 'rm -rf -- "${test_root}"' EXIT

run_case() {
  local sheet="$1"
  local output="$2"
  local cx_dir="${3:-${repo_dir}/tests/data}"
  local mincov="${4:-1}"
  Rscript "${repo_dir}/bin/run_methylkit_summary.R" \
    --samplesheet "${repo_dir}/tests/data/${sheet}" \
    --cx-dir "${cx_dir}" \
    --gtf "${repo_dir}/tests/data/genes.gtf" \
    --assembly toy \
    --outdir "${output}" \
    --mincov "${mincov}" \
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

mkdir -p "${test_root}/generic_input"
gzip -c "${repo_dir}/tests/data/generic/control.CX_report.txt" > "${test_root}/generic_input/control.CX_report.txt.gz"
gzip -c "${repo_dir}/tests/data/generic/treated.CX_report.txt" > "${test_root}/generic_input/treated.CX_report.txt.gz"
run_case samplesheet_generic.tsv "${test_root}/generic" "${test_root}/generic_input" 10
test -s "${test_root}/generic/tables/promoter_methylation.gene_fractions.tsv"
test -s "${test_root}/generic/tables/gene_body_methylation.gene_fractions.tsv"
test "$(find "${test_root}/generic/dmr" -name '*.all.tsv' | wc -l)" -eq 2
test "$(zgrep -vc '^#' "${test_root}/generic/methylkit_db/methylation/control.txt.bgz")" -eq 4

echo "Smoke test passed: ${test_root}"
