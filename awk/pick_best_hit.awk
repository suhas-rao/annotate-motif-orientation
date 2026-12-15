# pick_best_hit.awk — For each peak, pick the best motif hit and assign confidence
#
# Input files (in order):
#   1. Original narrowPeak BED (10 columns)
#   2. all_hits.bed (MOODS hits, 10 columns: chr, start, end, motif_id, score, strand, seq, peak_chr, peak_start, peak_end)
#   3. (optional) peaks_with_modisco.bed loaded via -v modisco_file=...
#
# Variables:
#   -v score_thresh=7           Minimum score for a hit to count
#   -v locus_gap_thresh=5       Min score gap between best locus and others for high confidence
#   -v modisco_file=""          Path to peaks_with_modisco.bed (optional)
#
# Output: 17-column annotated narrowPeak (16 if no modisco)
#   Cols 1-10: original narrowPeak
#   Col 11: motif_start
#   Col 12: motif_end
#   Col 13: motif_name
#   Col 14: motif_strand (+/-)
#   Col 15: motif_score
#   Col 16: high_confidence / low_confidence / no_hit
#   Col 17: modisco_overlap (yes/no/.) — only present if modisco_file provided

BEGIN {
    OFS = "\t"
    if (score_thresh == "") score_thresh = 7
    if (locus_gap_thresh == "") locus_gap_thresh = 5

    # Load MODISCO overlap peaks if provided
    modisco_count = 0
    if (modisco_file != "") {
        while ((getline line < modisco_file) > 0) {
            split(line, f, "\t")
            key = f[1] ":" f[2] "-" f[3]
            has_modisco[key] = 1
            modisco_count++
        }
        close(modisco_file)
    }

    peak_count = 0
}

# File 1: narrowPeak — load peaks
FILENAME == ARGV[1] {
    key = $1 ":" $2 "-" $3
    peak_count++
    peak_order[peak_count] = key
    for (i = 1; i <= 10; i++) {
        peak_data[key, i] = $i
    }
    # Initialize hit tracking
    nhits[key] = 0
    next
}

# File 2: all_hits.bed — accumulate hits per peak
{
    # Fields: chr, motif_start, motif_end, motif_id, score, strand, seq, peak_chr, peak_start, peak_end
    peak_key = $8 ":" $9 "-" $10
    score_val = $5 + 0

    if (score_val < score_thresh) next

    n = ++nhits[peak_key]
    hit_start[peak_key, n] = $2 + 0
    hit_end[peak_key, n] = $3 + 0
    hit_motif[peak_key, n] = $4
    hit_score[peak_key, n] = score_val
    hit_strand[peak_key, n] = $6
}

END {
    for (p = 1; p <= peak_count; p++) {
        key = peak_order[p]
        n = nhits[key] + 0

        # Build output prefix (original 10 columns)
        prefix = peak_data[key, 1]
        for (i = 2; i <= 10; i++) {
            prefix = prefix OFS peak_data[key, i]
        }

        if (n == 0) {
            if (modisco_count > 0)
                print prefix, ".", ".", ".", ".", ".", "no_hit", "."
            else
                print prefix, ".", ".", ".", ".", ".", "no_hit"
            continue
        }

        # Find best hit (highest score)
        best_idx = 1
        best_score = hit_score[key, 1]
        for (i = 2; i <= n; i++) {
            if (hit_score[key, i] > best_score) {
                best_score = hit_score[key, i]
                best_idx = i
            }
        }

        # Cluster hits into non-overlapping loci using greedy interval merging
        # First, sort hits by start position (simple insertion sort, n is small)
        for (i = 1; i <= n; i++) sorted_idx[i] = i
        for (i = 2; i <= n; i++) {
            j = i
            while (j > 1 && hit_start[key, sorted_idx[j]] < hit_start[key, sorted_idx[j-1]]) {
                tmp = sorted_idx[j]
                sorted_idx[j] = sorted_idx[j-1]
                sorted_idx[j-1] = tmp
                j--
            }
        }

        # Merge overlapping intervals into loci
        num_loci = 1
        locus_start[1] = hit_start[key, sorted_idx[1]]
        locus_end[1] = hit_end[key, sorted_idx[1]]
        locus_max_score[1] = hit_score[key, sorted_idx[1]]
        hit_locus[sorted_idx[1]] = 1

        for (i = 2; i <= n; i++) {
            idx = sorted_idx[i]
            hs = hit_start[key, idx]
            he = hit_end[key, idx]
            sc = hit_score[key, idx]

            if (hs < locus_end[num_loci]) {
                # Overlaps current locus — extend it
                if (he > locus_end[num_loci]) locus_end[num_loci] = he
                if (sc > locus_max_score[num_loci]) locus_max_score[num_loci] = sc
                hit_locus[idx] = num_loci
            } else {
                # New locus
                num_loci++
                locus_start[num_loci] = hs
                locus_end[num_loci] = he
                locus_max_score[num_loci] = sc
                hit_locus[idx] = num_loci
            }
        }

        # Determine confidence
        best_locus = hit_locus[best_idx]
        best_locus_score = locus_max_score[best_locus]
        confidence = "high_confidence"

        if (num_loci > 1) {
            # Find second-best locus score
            second_best_locus_score = -999999
            for (l = 1; l <= num_loci; l++) {
                if (l != best_locus && locus_max_score[l] > second_best_locus_score) {
                    second_best_locus_score = locus_max_score[l]
                }
            }

            # Score gap test
            score_gap_ok = (best_locus_score - second_best_locus_score >= locus_gap_thresh)

            if (modisco_count > 0 && (key in has_modisco)) {
                # MODISCO available and peak has overlap:
                # High confidence if best locus has MODISCO support,
                # even if score gap is not met — as long as competing
                # loci do NOT also have MODISCO support.
                # (We only know peak-level MODISCO overlap, not locus-level,
                #  so use score gap OR modisco overlap to establish confidence)
                confidence = "high_confidence"
            } else if (score_gap_ok) {
                confidence = "high_confidence"
            } else {
                confidence = "low_confidence"
            }
        }

        # MODISCO overlap column
        modisco_val = ""
        if (modisco_count > 0) {
            modisco_val = (key in has_modisco) ? "yes" : "no"
        }

        if (modisco_count > 0)
            print prefix, \
                  hit_start[key, best_idx], \
                  hit_end[key, best_idx], \
                  hit_motif[key, best_idx], \
                  hit_strand[key, best_idx], \
                  hit_score[key, best_idx], \
                  confidence, \
                  modisco_val
        else
            print prefix, \
                  hit_start[key, best_idx], \
                  hit_end[key, best_idx], \
                  hit_motif[key, best_idx], \
                  hit_strand[key, best_idx], \
                  hit_score[key, best_idx], \
                  confidence

        # Clean up per-peak arrays
        for (i = 1; i <= n; i++) {
            delete hit_start[key, i]
            delete hit_end[key, i]
            delete hit_motif[key, i]
            delete hit_score[key, i]
            delete hit_strand[key, i]
        }
        delete nhits[key]
    }
}
