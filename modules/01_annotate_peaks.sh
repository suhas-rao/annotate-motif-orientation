#!/usr/bin/env bash
set -euo pipefail
# 01_annotate_peaks.sh — Pick best motif hit per peak and assign confidence
#
# Loops over all .bed files in CHIP_DIR.
#
# Environment variables:
#   CHIP_DIR, OUTDIR
#   SCORE_THRESHOLD, LOCUS_GAP_THRESHOLD, MODISCO_HITS, HIT_PVALUE (optional)
#   AWK_DIR, LIB_DIR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="${LIB_DIR:-$(cd "$SCRIPT_DIR/../lib" && pwd)}"
source "$LIB_DIR/common.sh"

# Pre-build combined sorted MODISCO BED once (shared across all files)
MODISCO_COMBINED=""
if [[ -n "${MODISCO_HITS:-}" ]]; then
    log "Building combined MODISCO BED..."
    MODISCO_COMBINED="${OUTDIR}/modisco_combined.bed"
    > "$MODISCO_COMBINED"
    IFS=',' read -ra MODISCO_FILES <<< "$MODISCO_HITS"
    for mf in "${MODISCO_FILES[@]}"; do
        if [[ "$mf" == *.gz ]]; then
            gzip -dc "$mf" >> "$MODISCO_COMBINED" 2>/dev/null || true
        else
            cat "$mf" >> "$MODISCO_COMBINED"
        fi
    done
    sort -k1,1 -k2,2n "$MODISCO_COMBINED" -o "$MODISCO_COMBINED"
    log "MODISCO BED: $(wc -l < "$MODISCO_COMBINED") hits"
fi

# With HIT_PVALUE the p-value cut is applied in the scan, so no score filter here.
if [[ -n "${HIT_PVALUE:-}" ]]; then
    EFFECTIVE_SCORE_THRESHOLD=-1e9
    log "hit-pvalue mode (p <= $HIT_PVALUE): score threshold disabled"
else
    EFFECTIVE_SCORE_THRESHOLD="$SCORE_THRESHOLD"
fi

PROCESSED=0

for BED_FILE in "${CHIP_DIR}"/*.bed; do
    [[ -f "$BED_FILE" ]] || continue
    FNAME=$(basename "$BED_FILE")
    [[ "$FNAME" == *_annotated.bed ]] && continue

    BASENAME="${FNAME%.bed}"
    WORKDIR="${OUTDIR}/${BASENAME}"

    if stage_done "$OUTDIR" "$BASENAME" "annotate_peaks"; then
        log "annotate_peaks already done for $BASENAME, skipping."
        continue
    fi

    log "Annotating peaks for $BASENAME"

    ALL_HITS="${WORKDIR}/all_hits.bed"
    ANNOTATED="${OUTDIR}/${BASENAME}_annotated.bed"

    # If no hits file or empty (TF had no motifs), output peaks with no_hit
    if [[ ! -s "$ALL_HITS" ]]; then
        log "No motif hits for $BASENAME, writing unannotated output."
        awk -F'\t' 'BEGIN{OFS="\t"} { print $0, ".", ".", ".", ".", ".", "no_hit" }' "$BED_FILE" > "$ANNOTATED"
        mark_done "$OUTDIR" "$BASENAME" "annotate_peaks"
        continue
    fi

    # Compute per-file MODISCO overlaps using pre-built combined BED
    MODISCO_ARG=""
    if [[ -n "$MODISCO_COMBINED" ]]; then
        MODISCO_PEAKS="${WORKDIR}/peaks_with_modisco.bed"
        bedtools intersect -a "$BED_FILE" -b "$MODISCO_COMBINED" -u > "$MODISCO_PEAKS"
        MODISCO_ARG="-v modisco_file=$MODISCO_PEAKS"
    fi

    # Run pick_best_hit.awk
    awk -v score_thresh="$EFFECTIVE_SCORE_THRESHOLD" \
        -v locus_gap_thresh="$LOCUS_GAP_THRESHOLD" \
        $MODISCO_ARG \
        -f "$AWK_DIR/pick_best_hit.awk" \
        "$BED_FILE" "$ALL_HITS" \
        > "$ANNOTATED"

    TOTAL=$(wc -l < "$ANNOTATED")
    WITH_HIT=$(awk -F'\t' '$16 != "no_hit"' "$ANNOTATED" | wc -l)
    HIGH_CONF=$(awk -F'\t' '$16 == "high_confidence"' "$ANNOTATED" | wc -l)
    log "Annotation complete for $BASENAME: $WITH_HIT/$TOTAL peaks with hits, $HIGH_CONF high confidence"

    mark_done "$OUTDIR" "$BASENAME" "annotate_peaks"
    ((PROCESSED++)) || true
done

# Clean up shared MODISCO file
[[ -n "$MODISCO_COMBINED" ]] && rm -f "$MODISCO_COMBINED"

log "Annotate stage complete: $PROCESSED files processed"
