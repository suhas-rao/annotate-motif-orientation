#!/usr/bin/env bash
set -euo pipefail
# 00_scan_motifs.sh — Run MOODS motif scanning for narrowPeak files
#
# Loops over all .bed files in CHIP_DIR, extracts peak sequences,
# scans each matching motif PFM (deduplicated) with MOODS,
# and produces a combined all_hits.bed file per input.
#
# Environment variables:
#   CHIP_DIR, OUTDIR, REF, PVALUE, HIT_PVALUE (optional), BG_FREQS, CONDA_ENV (optional)
#   MOTIF_METADATA, AWK_DIR, LIB_DIR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIB_DIR="${LIB_DIR:-$(cd "$SCRIPT_DIR/../lib" && pwd)}"
source "$LIB_DIR/common.sh"

# Scan threshold. Default (HIT_PVALUE set): -p HIT_PVALUE with --bg equal to the genome --lo-bg, so the cutoff
# is a true genome-background p-value per PWM (the score filter is disabled in 01_annotate_peaks.sh).
# Legacy mode (HIT_PVALUE empty): -p PVALUE with MOODS' default uniform --bg, then the score filter.
read -ra GENOME_BG <<< "${BG_FREQS:-2.977e-01 2.023e-01 2.023e-01 2.977e-01}"   # A C G T
if [[ -n "${HIT_PVALUE:-}" ]]; then
    SCAN_THRESH_ARGS=(-p "$HIT_PVALUE" --bg "${GENOME_BG[@]}")
else
    SCAN_THRESH_ARGS=(-p "$PVALUE")
fi

# Optional conda env, then make sure the tools are there
activate_env "${CONDA_ENV:-}"
require_cmd moods-dna.py
require_cmd bedtools
METADATA_DIR="$(cd "$(dirname "$MOTIF_METADATA")" && pwd)"

PROCESSED=0
SKIPPED=0

for BED_FILE in "${CHIP_DIR}"/*.bed; do
    [[ -f "$BED_FILE" ]] || continue
    FNAME=$(basename "$BED_FILE")
    [[ "$FNAME" == *_annotated.bed ]] && continue

    BASENAME="${FNAME%.bed}"
    TF_NAME=$(echo "$BASENAME" | sed 's/-human_.*//')
    WORKDIR="${OUTDIR}/${BASENAME}"

    if stage_done "$OUTDIR" "$BASENAME" "scan_motifs"; then
        log "scan_motifs already done for $BASENAME, skipping."
        continue
    fi

    # Find unique PFMs for this TF (deduplicate by pfm_path)
    MOTIF_LIST="${WORKDIR}/motif_list.tsv"
    mkdir -p "${WORKDIR}/moods_raw"
    # Relative pfm_path entries are resolved against the metadata file's directory
    awk -F'\t' -v tf="$TF_NAME" -v mdir="$METADATA_DIR" '
        NR > 1 && tolower($2) == tolower(tf) && !seen[$1]++ {
            if ($1 !~ /^\//) $1 = mdir "/" $1
            n = split($1, parts, "/")
            fname = parts[n]
            sub(/\.[^.]+$/, "", fname)
            print $1 "\t" fname
        }
    ' "$MOTIF_METADATA" > "$MOTIF_LIST"

    MOTIF_COUNT=$(wc -l < "$MOTIF_LIST")
    if [[ "$MOTIF_COUNT" -eq 0 ]]; then
        log "No motifs found for $BASENAME (TF: $TF_NAME), skipping."
        mark_done "$OUTDIR" "$BASENAME" "scan_motifs"
        ((SKIPPED++)) || true
        continue
    fi

    log "Starting motif scan for $BASENAME (TF: $TF_NAME, $MOTIF_COUNT unique PFMs)"

    # Extract peak sequences
    bedtools getfasta -fi "$REF" -bed "$BED_FILE" -fo "${WORKDIR}/peaks.fa"

    # Scan each unique PFM
    > "${WORKDIR}/all_hits.bed"
    while IFS=$'\t' read -r PFM_PATH MOTIF_ID; do
        log "  Scanning motif: $MOTIF_ID"
        RAW_OUT="${WORKDIR}/moods_raw/${MOTIF_ID}.txt"

        moods-dna.py --sep ";" -s "${WORKDIR}/peaks.fa" --batch \
            "${SCAN_THRESH_ARGS[@]}" --log-base 2 \
            --lo-bg "${GENOME_BG[@]}" \
            -m "$PFM_PATH" -o "$RAW_OUT"

        awk -v motif_id="$MOTIF_ID" -f "$AWK_DIR/moods_to_bed.awk" "$RAW_OUT" >> "${WORKDIR}/all_hits.bed"
        rm -f "$RAW_OUT"
    done < "$MOTIF_LIST"

    # Sort by peak coordinates then by score (descending)
    sort -k8,8 -k9,9n -k10,10n -k5,5rn "${WORKDIR}/all_hits.bed" -o "${WORKDIR}/all_hits.bed"

    rm -rf "${WORKDIR}/moods_raw"

    log "Motif scan complete for $BASENAME: $(wc -l < "${WORKDIR}/all_hits.bed") total hits"
    mark_done "$OUTDIR" "$BASENAME" "scan_motifs"
    ((PROCESSED++)) || true
done

log "Scan stage complete: $PROCESSED files processed, $SKIPPED skipped (no motifs)"
