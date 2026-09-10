#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 || "$1" != *.txt.bgz ]]; then
  echo "Usage: $0 METHYLKIT_REGION_DATABASE.txt.bgz" >&2
  exit 2
fi

database="$1"
if [[ ! -s "${database}" ]]; then
  echo "Regional database does not exist or is empty: ${database}" >&2
  exit 2
fi

database_dir="$(dirname "${database}")"
work_dir="$(mktemp -d "${database_dir}/.collapse-regions.XXXXXX")"
trap 'rm -rf -- "${work_dir}"' EXIT

header="${work_dir}/header.txt"
body="${work_dir}/body.tsv"
collapsed="${work_dir}/collapsed.tsv"
temporary_bgz="${work_dir}/output.txt.bgz"

bgzip -cd -- "${database}" | awk -v header="${header}" -v body="${body}" '
  /^#/ { print > header; next }
  { print > body }
'

LC_ALL=C sort -T "${work_dir}" -k1,1 -k2,2n -k3,3n -k4,4 "${body}" | \
  awk -F $'\t' -v OFS=$'\t' '
    function emit() {
      if (have) print chr, start, end, strand, coverage, numCs, numTs
    }
    {
      key = $1 OFS $2 OFS $3 OFS $4
      if (!have || key != previous) {
        emit()
        chr = $1; start = $2; end = $3; strand = $4
        coverage = $5; numCs = $6; numTs = $7
        previous = key; have = 1
      } else {
        coverage += $5; numCs += $6; numTs += $7
      }
    }
    END { emit() }
  ' > "${collapsed}"

{
  cat "${header}"
  cat "${collapsed}"
} | bgzip -c > "${temporary_bgz}"
tabix -f -s 1 -b 2 -e 3 "${temporary_bgz}"
mv -- "${temporary_bgz}" "${database}"
mv -- "${temporary_bgz}.tbi" "${database}.tbi"

echo "Sorted and collapsed $(wc -l < "${collapsed}") regional rows: ${database}" >&2
