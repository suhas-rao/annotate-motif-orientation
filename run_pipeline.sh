#!/usr/bin/env bash
set -euo pipefail
#
# run_pipeline.sh — annotate peak BED files with the best TF motif hit, its orientation and a confidence call.
# See README.md for the method.
#
#   bash run_pipeline.sh --chip-dir peaks/ --motif-metadata motifs.tsv --ref genome.fa --outdir results/

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export LIB_DIR="$SCRIPT_DIR/lib" MODULES_DIR="$SCRIPT_DIR/modules" AWK_DIR="$SCRIPT_DIR/awk"
source "$LIB_DIR/common.sh"

# ── Defaults ──────────────────────────────────────────────────────────────
REF=""
HIT_PVALUE="0.0001"
LEGACY=false
PVALUE="0.0001"          # legacy mode only
SCORE_THRESHOLD=7        # legacy mode only
LEGACY_OPTS_GIVEN=false
LOCUS_GAP_THRESHOLD=5
MODISCO_HITS=""
BG_FREQS="2.977e-01 2.023e-01 2.023e-01 2.977e-01"   # A C G T; GRCh38 (40.5% GC)
CONDA_ENV=""
THREADS=2
MEM="16G"
ANNOT_MEM="8G"
PARTITION=""
ACCOUNT=""
TIME="4:00:00"
START_FROM=""
END_AT=""
DRY_RUN=false

usage() {
    cat <<USAGE
Usage: bash run_pipeline.sh [OPTIONS]

Required:
  --chip-dir DIR              Directory of peak files (<TF>-human_<anything>.bed, narrowPeak-style, >=10 columns)
  --motif-metadata FILE       Motif table TSV with header: pfm_path, tf_name, motif_id, source_db
  --ref FILE                  Reference genome FASTA (indexed, .fai alongside)
  --outdir DIR                Output directory: <name>_annotated.bed per input, summary.tsv, work files

Motif scanning and calling:
  --hit-pvalue P              Keep hits with p <= P per PFM under the genome background (MOODS -p P with
                              --bg = --lo-bg = --bg-freqs) [0.0001]
  --legacy-score-threshold    Use the original threshold instead: MOODS -p --pvalue under MOODS' uniform
                              background, then drop hits scoring below --score-threshold
  --pvalue FLOAT              (legacy mode) MOODS -p cutoff, uniform background [0.0001]
  --score-threshold N         (legacy mode) min log2-odds score for a hit to count [7]
  --bg-freqs "A C G T"        Genome base composition for the log-odds background [GRCh38: "$BG_FREQS"]
  --locus-gap-threshold N     Min score gap between the best locus and the next for high confidence [5]
  --modisco-hits FILE[,FILE]  Optional BED file(s) of MoDISco seqlet hits (see README)

Execution (each stage is a SLURM job, chained with afterok dependencies):
  --conda-env NAME|PATH       Conda env (name or full prefix path) activated in the scan job; else use PATH
  --threads N / --mem M / --time T     SLURM resources for the scan job [2 / 16G / 4:00:00]
  --annot-mem M               SLURM memory for the annotate job [8G]
  --partition P / --account A SLURM partition / account [cluster default]
  --start-from STAGE          Resume from: scan_motifs|annotate_peaks|summarize
  --end-at STAGE              Stop after:  scan_motifs|annotate_peaks|summarize
  --dry-run
USAGE
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --chip-dir)            CHIP_DIR="$2"; shift 2;;
        --motif-metadata)      MOTIF_METADATA="$2"; shift 2;;
        --outdir)              OUTDIR="$2"; shift 2;;
        --ref)                 REF="$2"; shift 2;;
        --modisco-hits)        MODISCO_HITS="$2"; shift 2;;
        --pvalue)              PVALUE="$2"; LEGACY_OPTS_GIVEN=true; shift 2;;
        --score-threshold)     SCORE_THRESHOLD="$2"; LEGACY_OPTS_GIVEN=true; shift 2;;
        --hit-pvalue)          HIT_PVALUE="$2"; shift 2;;
        --legacy-score-threshold) LEGACY=true; shift;;
        --bg-freqs)            BG_FREQS="$2"; shift 2;;
        --locus-gap-threshold) LOCUS_GAP_THRESHOLD="$2"; shift 2;;
        --conda-env)           CONDA_ENV="$2"; shift 2;;
        --threads)             THREADS="$2"; shift 2;;
        --mem)                 MEM="$2"; shift 2;;
        --annot-mem)           ANNOT_MEM="$2"; shift 2;;
        --partition)           PARTITION="$2"; shift 2;;
        --account)             ACCOUNT="$2"; shift 2;;
        --time)                TIME="$2"; shift 2;;
        --start-from)          START_FROM="$2"; shift 2;;
        --end-at)              END_AT="$2"; shift 2;;
        --dry-run)             DRY_RUN=true; shift;;
        -h|--help)             usage;;
        *)                     die "Unknown option: $1";;
    esac
done

[[ -n "${CHIP_DIR:-}" ]]       || { echo "ERROR: --chip-dir required" >&2; usage; }
[[ -n "${MOTIF_METADATA:-}" ]] || { echo "ERROR: --motif-metadata required" >&2; usage; }
[[ -n "${OUTDIR:-}" ]]         || { echo "ERROR: --outdir required" >&2; usage; }
[[ -n "$REF" ]]                || { echo "ERROR: --ref required" >&2; usage; }
if $LEGACY; then
    HIT_PVALUE=""        # the modules switch on HIT_PVALUE being empty
elif $LEGACY_OPTS_GIVEN; then
    die "--pvalue / --score-threshold only apply with --legacy-score-threshold (default mode uses --hit-pvalue)"
fi
[[ -n "$HIT_PVALUE" || "$LEGACY" == true ]] || die "--hit-pvalue needs a value"
read -ra _bg <<< "$BG_FREQS"; [[ ${#_bg[@]} -eq 4 ]] || die "--bg-freqs needs 4 numbers (A C G T)"
check_dir_exists "$CHIP_DIR"
check_file_exists "$MOTIF_METADATA"
check_file_exists "$REF"
$DRY_RUN || require_cmd sbatch

mkdir -p "$OUTDIR"
OUTDIR="$(cd "$OUTDIR" && pwd)"
CHIP_DIR="$(cd "$CHIP_DIR" && pwd)"
MOTIF_METADATA="$(cd "$(dirname "$MOTIF_METADATA")" && pwd)/$(basename "$MOTIF_METADATA")"
REF="$(cd "$(dirname "$REF")" && pwd)/$(basename "$REF")"

declare -A STAGE_ORDER=([scan_motifs]=1 [annotate_peaks]=2 [summarize]=3)
for s in "$START_FROM" "$END_AT"; do [[ -z "$s" || -n "${STAGE_ORDER[$s]:-}" ]] || die "Unknown stage: $s"; done
should_run() {
    local n="${STAGE_ORDER[$1]}"
    [[ -n "$START_FROM" && "$n" -lt "${STAGE_ORDER[$START_FROM]}" ]] && return 1
    [[ -n "$END_AT" && "$n" -gt "${STAGE_ORDER[$END_AT]}" ]] && return 1
    return 0
}

export OUTDIR CHIP_DIR MOTIF_METADATA REF PVALUE SCORE_THRESHOLD LOCUS_GAP_THRESHOLD MODISCO_HITS HIT_PVALUE
export BG_FREQS CONDA_ENV
export SLURM_PARTITION="$PARTITION" SLURM_ACCOUNT="$ACCOUNT" SLURM_LOG_DIR="$OUTDIR/logs"
mkdir -p "$SLURM_LOG_DIR"

log "annotate-motif-orientation"
log "  chip-dir:        $CHIP_DIR"
log "  motif-metadata:  $MOTIF_METADATA"
log "  ref:             $REF"
log "  outdir:          $OUTDIR"
log "  background:      $BG_FREQS"
if [[ -n "$HIT_PVALUE" ]]; then
    log "  hit-pvalue:      $HIT_PVALUE (genome-background p)"
else
    log "  LEGACY threshold: MOODS p $PVALUE (uniform background), score-threshold $SCORE_THRESHOLD"
fi
log "  locus-gap:       $LOCUS_GAP_THRESHOLD"
[[ -n "$MODISCO_HITS" ]] && log "  modisco-hits:    $MODISCO_HITS"
N_FILES=$(ls -1 "$CHIP_DIR"/*.bed 2>/dev/null | grep -cv '_annotated\.bed$' || true)
log "  $N_FILES input files"

# run_stage NAME SCRIPT DEP [sbatch flags...]: submit and print the job id
run_stage() {
    local name="$1" script="$2" dep="$3"; shift 3
    if $DRY_RUN; then log "[DRY-RUN] would submit $name"; return 0; fi
    submit_job "$name" "$script" "$dep" "$@"
}

SCAN_JOB=""; ANNOT_JOB=""
if should_run scan_motifs; then
    SCAN_JOB=$(run_stage motif_scan "$MODULES_DIR/00_scan_motifs.sh" "" \
        --cpus-per-task="$THREADS" --mem="$MEM" --time="$TIME")
    [[ -n "$SCAN_JOB" ]] && log "  scan: job $SCAN_JOB"
fi
if should_run annotate_peaks; then
    ANNOT_HRS=$(( ( (N_FILES + 10 < 60 ? 60 : N_FILES + 10) + 59 ) / 60 ))   # ~1 min per file, min 1 h
    ANNOT_JOB=$(run_stage motif_annotate "$MODULES_DIR/01_annotate_peaks.sh" "$SCAN_JOB" \
        --cpus-per-task=1 --mem="$ANNOT_MEM" --time="${ANNOT_HRS}:00:00")
    [[ -n "$ANNOT_JOB" ]] && log "  annotate: job $ANNOT_JOB"
fi
if should_run summarize; then
    SUM_JOB=$(run_stage motif_summarize "$MODULES_DIR/02_summarize.sh" "${ANNOT_JOB:-$SCAN_JOB}" \
        --cpus-per-task=1 --mem=2G --time=00:15:00)
    [[ -n "$SUM_JOB" ]] && log "  summarize: job $SUM_JOB"
fi
log "Pipeline submission complete."
