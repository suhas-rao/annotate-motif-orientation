#!/usr/bin/env bash
set -euo pipefail
# 02_summarize.sh — Generate summary statistics across all annotated narrowPeak files
#
# Environment variables:
#   OUTDIR, LIB_DIR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="${LIB_DIR:-$(cd "$SCRIPT_DIR/../lib" && pwd)}"
source "$LIB_DIR/common.sh"

SUMMARY="${OUTDIR}/summary.tsv"

log "Generating summary..."

echo -e "file\ttf_name\ttotal_peaks\tpeaks_with_motif\tfrac_with_motif\thigh_confidence\tfrac_high_confidence" > "$SUMMARY"

for ANNOTATED in "${OUTDIR}"/*_annotated.bed; do
    [[ -f "$ANNOTATED" ]] || continue
    FNAME=$(basename "$ANNOTATED" _annotated.bed)
    TF_NAME=$(echo "$FNAME" | sed 's/-human_.*//')

    TOTAL=$(wc -l < "$ANNOTATED")
    if [[ "$TOTAL" -eq 0 ]]; then
        echo -e "${FNAME}\t${TF_NAME}\t0\t0\t0.000\t0\t0.000" >> "$SUMMARY"
        continue
    fi

    WITH_HIT=$(awk -F'\t' '$16 != "no_hit"' "$ANNOTATED" | wc -l)
    HIGH_CONF=$(awk -F'\t' '$16 == "high_confidence"' "$ANNOTATED" | wc -l)

    FRAC_HIT=$(awk "BEGIN { printf \"%.3f\", $WITH_HIT / $TOTAL }")
    FRAC_HC=$(awk "BEGIN { printf \"%.3f\", $HIGH_CONF / $TOTAL }")

    echo -e "${FNAME}\t${TF_NAME}\t${TOTAL}\t${WITH_HIT}\t${FRAC_HIT}\t${HIGH_CONF}\t${FRAC_HC}" >> "$SUMMARY"
done

log "Summary written to $SUMMARY"
NFILES=$(tail -n +2 "$SUMMARY" | wc -l)
log "Summarized $NFILES annotated files"
