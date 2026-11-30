#!/usr/bin/env bash
# Check the four input files before running analysis_combined.R.
# Usage: bash check_inputs.sh /path/to/input_folder
set -euo pipefail

if [ "$#" -ne 1 ] || [ ! -d "$1" ]; then
  printf 'Usage: bash check_inputs.sh /path/to/input_folder\n' >&2
  exit 1
fi
input_dir=$1
for name in meta.tsv counts_matrix.mtx.gz counts_features.tsv.gz counts_barcodes.tsv.gz; do
  if [ ! -s "$input_dir/$name" ]; then
    printf 'Missing or empty file: %s\n' "$input_dir/$name" >&2
    exit 1
  fi
done

tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/dup15q-check.XXXXXX")
trap 'rm -rf "$tmp_dir"' EXIT

printf 'Checking compressed feature and barcode files...\n'
gzip -dc "$input_dir/counts_features.tsv.gz" > "$tmp_dir/features.tsv"
gzip -dc "$input_dir/counts_barcodes.tsv.gz" > "$tmp_dir/barcodes.tsv"
feature_count=$(awk 'END {print NR+0}' "$tmp_dir/features.tsv")
barcode_count=$(awk 'END {print NR+0}' "$tmp_dir/barcodes.tsv")

printf 'Checking matrix dimensions and compressed data (may take time)...\n'
gzip -dc "$input_dir/counts_matrix.mtx.gz" | awk \
  -v expected_rows="$feature_count" -v expected_cols="$barcode_count" '
  NR == 1 {
    if ($1 != "%%MatrixMarket" || $2 != "matrix" || $3 != "coordinate") {
      print "ERROR: Expected a Matrix Market coordinate matrix." > "/dev/stderr"; exit 1
    }
    next
  }
  /^%/ { next }
  !have_dims {
    rows=$1; cols=$2; declared=$3; have_dims=1
    if (rows != expected_rows || cols != expected_cols) {
      printf "ERROR: Matrix dimensions %s x %s do not match %s features and %s barcodes.\n", rows, cols, expected_rows, expected_cols > "/dev/stderr"
      exit 1
    }
    next
  }
  NF { entries++ }
  END {
    if (!have_dims) { print "ERROR: Matrix dimensions not found." > "/dev/stderr"; exit 1 }
    if (entries != declared) { printf "ERROR: Matrix contains %d entries; header declares %d.\n", entries, declared > "/dev/stderr"; exit 1 }
    printf "Matrix: %d genes x %d cells; %d nonzero entries.\n", rows, cols, entries
  }'

printf 'Checking cell identifiers against metadata...\n'
awk -F '\t' '
  FILENAME == ARGV[1] {
    sub(/\r$/, "", $1)
    if ($1 == "" || barcode_seen[$1]++) { print "ERROR: Empty or duplicate barcode." > "/dev/stderr"; exit 1 }
    barcodes[$1]=1; next
  }
  FNR == 1 {
    for (i=1; i<=NF; i++) { sub(/\r$/, "", $i); if ($i == "Cell") cell_col=i }
    if (!cell_col) { print "ERROR: Metadata has no Cell column." > "/dev/stderr"; exit 1 }
    next
  }
  {
    cell=$cell_col; sub(/\r$/, "", cell)
    if (cell == "" || metadata_seen[cell]++) { print "ERROR: Empty or duplicate metadata Cell ID." > "/dev/stderr"; exit 1 }
    if (cell in barcodes) matched++
  }
  END {
    if (!cell_col) exit 1
    for (cell in barcodes) if (!(cell in metadata_seen)) missing++
    if (missing) { printf "ERROR: %d matrix barcodes were not found in metadata.\n", missing > "/dev/stderr"; exit 1 }
    printf "Matched %d matrix cell barcodes to metadata.\n", matched
  }' "$tmp_dir/barcodes.tsv" "$input_dir/meta.tsv"

printf 'Input checks passed. You can now select these files in analysis_combined.R.\n'
