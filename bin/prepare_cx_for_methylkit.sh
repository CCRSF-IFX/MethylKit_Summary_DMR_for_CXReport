#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 INPUT_CX OUTPUT_BGZ SAMPLE_ID ASSEMBLY MIN_COVERAGE" >&2
  exit 2
fi

input_cx="$1"
output_bgz="$2"
sample_id="$3"
assembly="$4"
min_coverage="$5"

if [[ ! -f "${input_cx}" ]]; then
  echo "CX report does not exist: ${input_cx}" >&2
  exit 2
fi
if [[ "${output_bgz}" != *.txt.bgz ]]; then
  echo "Output must end in .txt.bgz: ${output_bgz}" >&2
  exit 2
fi
if [[ ! "${min_coverage}" =~ ^[0-9]+$ ]] || (( min_coverage < 1 )); then
  echo "Minimum coverage must be a positive integer: ${min_coverage}" >&2
  exit 2
fi
if [[ "${sample_id}" == *$'\t'* || "${sample_id}" == *$'\n'* || "${assembly}" == *$'\t'* || "${assembly}" == *$'\n'* ]]; then
  echo "Sample ID and assembly cannot contain tabs or newlines" >&2
  exit 2
fi

output_dir="$(dirname "${output_bgz}")"
mkdir -p "${output_dir}"
work_dir="$(mktemp -d "${output_dir}/.prepare-cx.XXXXXX")"
trap 'rm -rf -- "${work_dir}"' EXIT
body_file="${work_dir}/body.tsv"
temporary_bgz="${work_dir}/output.txt.bgz"

filter_cpg() {
  awk -F $'\t' -v OFS=$'\t' -v mincov="${min_coverage}" '
    NF != 7 {
      printf "Invalid CX row at input line %d: expected 7 tab-separated columns, found %d\n", NR, NF > "/dev/stderr"
      exit 3
    }
    $6 == "CG" {
      coverage = $4 + $5
      if (coverage >= mincov) print $1, $2, $2, $3, coverage, $4, $5
    }
  '
}

echo "Streaming covered CpGs from $(basename "${input_cx}")" >&2
if [[ "${input_cx}" == *.gz ]]; then
  gzip -cd -- "${input_cx}" | filter_cpg > "${body_file}"
else
  filter_cpg < "${input_cx}" > "${body_file}"
fi

row_count="$(wc -l < "${body_file}")"
if (( row_count == 0 )); then
  echo "No CpG rows met minimum coverage ${min_coverage}: ${input_cx}" >&2
  exit 3
fi

{
  printf '#Date:%s\n' "$(date '+%Y-%m-%d %H:%M:%S')"
  printf '#Class:methylRawDB\n'
  printf '#DT:tabix\n'
  printf '#SI:%s\n' "${sample_id}"
  printf '#AS:%s\n' "${assembly}"
  printf '#CT:CpG\n'
  printf '#RS:base\n'
  printf '#NR:%s\n' "${row_count}"
  printf '#DT:tabix\n'
  cat "${body_file}"
} | bgzip -c > "${temporary_bgz}"

tabix -f -s 1 -b 2 -e 3 "${temporary_bgz}"
mv -- "${temporary_bgz}" "${output_bgz}"
mv -- "${temporary_bgz}.tbi" "${output_bgz}.tbi"
echo "Prepared ${row_count} CpGs: ${output_bgz}" >&2
