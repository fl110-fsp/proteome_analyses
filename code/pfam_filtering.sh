#!/bin/bash

# Usage: ./filter_pfam_by_uniprot.sh uniprot_ids.txt Pfam-A.regions.tsv.gz Pfam-A.regions.human.tsv

UNIPROT_IDS="$1"         # File with UniProt IDs, one per line
PFAM_REGIONS="$2"     # Path to Pfam-A.regions.tsv
OUTPUT_TSV="$3"          # Output file for filtered results


if [[ $# -ne 3 ]]; then
  echo "Usage: $0 uniprot_ids.txt Pfam-A.regions.tsv.gz Pfam-A.regions.human.tsv"
  exit 1
fi

# Check that input files exist
echo "Checking input files..."
if [[ ! -f "$UNIPROT_IDS" ]]; then
  echo "UniProt ID list not found: $UNIPROT_IDS"
  exit 2
fi
if [[ ! -f "$PFAM_REGIONS" ]]; then
  echo "Pfam regions file not found: $PFAM_REGIONS_GZ"
  exit 3
fi

# Print the header (line 1) to the output
echo "Adding header to output file..."
head -n 1 "$PFAM_REGIONS" > "$OUTPUT_TSV"

# Extract header (lines starting with #) and matching lines
echo "Filtering Pfam-A.regions.tsv for provided UniProt IDs..."
awk 'NR==FNR{a[$1]; next} /^#/ {print; next} $1 in a' "$UNIPROT_IDS" "$PFAM_REGIONS" > "$OUTPUT_TSV"

echo "Done. Filtered file written to: $OUTPUT_TSV"
