#!/usr/bin/env python3
"""
align_pfm_strands.py — Strand-align PFMs within each TF group.

For each TF with multiple PFMs, picks a reference (longest PFM) and aligns
all others by checking if forward or reverse-complement orientation gives
better correlation. Flips PFMs that are on the wrong strand.

Usage:
    python align_pfm_strands.py \
        --metadata combined_metadata.tsv \
        --output-dir /path/to/aligned_pfms/ \
        --output-metadata combined_metadata_aligned.tsv
"""

import argparse
import os
import sys
import shutil
from collections import defaultdict
import numpy as np


def read_pfm(path):
    """Read a PFM file (4 rows x N columns) into a numpy array."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rows.append([float(x) for x in line.split()])
    if len(rows) != 4:
        raise ValueError(f"Expected 4 rows in PFM, got {len(rows)}: {path}")
    return np.array(rows)


def write_pfm(path, pfm):
    """Write a PFM array back to file, preserving integer format if possible."""
    with open(path, "w") as f:
        for row in pfm:
            vals = []
            for v in row:
                if v == int(v):
                    vals.append(str(int(v)))
                else:
                    vals.append(f"{v:.6f}")
            f.write("\t".join(vals) + "\n")


def reverse_complement_pfm(pfm):
    """Reverse complement a PFM: reverse columns, swap A<->T and C<->G."""
    # Rows are A, C, G, T (indices 0, 1, 2, 3)
    # RC: swap A(0)<->T(3), C(1)<->G(2), then reverse column order
    rc = pfm[[3, 2, 1, 0], ::-1]
    return rc.copy()


def pfm_to_prob(pfm):
    """Normalize PFM columns to probability vectors."""
    col_sums = pfm.sum(axis=0, keepdims=True)
    col_sums[col_sums == 0] = 1  # avoid division by zero
    return pfm / col_sums


def best_alignment_score(ref_prob, query_prob):
    """Compute the best ungapped alignment score using mean Euclidean distance
    (TOMTOM-style), sliding the shorter motif along the longer one.
    Also allows the shorter motif to partially overhang the longer one
    (with a minimum overlap requirement).

    Returns negative mean Euclidean distance (higher = more similar)."""
    ref_len = ref_prob.shape[1]
    query_len = query_prob.shape[1]

    # Ensure ref is the longer one for sliding
    swapped = False
    if query_len > ref_len:
        ref_prob, query_prob = query_prob, ref_prob
        ref_len, query_len = query_len, ref_len
        swapped = True

    min_overlap = max(4, query_len // 2)
    best_score = -np.inf

    # Slide query along ref, allowing partial overhang
    # query_start ranges from -(query_len - min_overlap) to (ref_len - min_overlap)
    for query_start in range(-(query_len - min_overlap), ref_len - min_overlap + 1):
        # Determine overlapping columns
        overlap_start_ref = max(0, query_start)
        overlap_end_ref = min(ref_len, query_start + query_len)
        overlap_len = overlap_end_ref - overlap_start_ref

        if overlap_len < min_overlap:
            continue

        overlap_start_query = overlap_start_ref - query_start

        # Mean Euclidean distance over overlapping columns
        total_dist = 0.0
        for j in range(overlap_len):
            diff = ref_prob[:, overlap_start_ref + j] - query_prob[:, overlap_start_query + j]
            total_dist += np.sqrt((diff * diff).sum())

        mean_dist = total_dist / overlap_len
        score = -mean_dist  # negate so higher = more similar
        if score > best_score:
            best_score = score

    return best_score


def should_flip(ref_pfm, query_pfm):
    """Return True if query should be reverse-complemented to match ref."""
    ref_prob = pfm_to_prob(ref_pfm)
    query_prob = pfm_to_prob(query_pfm)
    query_rc_prob = pfm_to_prob(reverse_complement_pfm(query_pfm))

    fwd_score = best_alignment_score(ref_prob, query_prob)
    rc_score = best_alignment_score(ref_prob, query_rc_prob)

    return rc_score > fwd_score, fwd_score, rc_score


def main():
    parser = argparse.ArgumentParser(description="Strand-align PFMs within each TF")
    parser.add_argument("--metadata", required=True, help="Combined metadata TSV")
    parser.add_argument("--output-dir", required=True, help="Output directory for aligned PFMs")
    parser.add_argument("--output-metadata", required=True, help="Output metadata TSV with updated paths")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Read metadata
    entries = []
    with open(args.metadata) as f:
        header = f.readline().rstrip("\n")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            entries.append({
                "pfm_path": fields[0],
                "tf_name": fields[1],
                "motif_id": fields[2],
                "source_db": fields[3],
            })

    # Group by tf_name -> set of unique pfm_paths
    tf_groups = defaultdict(dict)  # tf_name -> {pfm_path: entry}
    for e in entries:
        tf_groups[e["tf_name"]][e["pfm_path"]] = e

    # Identify which PFMs are shared across TFs
    pfm_to_tfs = defaultdict(set)
    for e in entries:
        pfm_to_tfs[e["pfm_path"]].add(e["tf_name"])
    shared_pfms = {p for p, tfs in pfm_to_tfs.items() if len(tfs) > 1}

    total_pfms = 0
    flipped_pfms = 0
    tfs_processed = 0
    # Per-(tf_name, pfm_path) -> output_path
    tf_pfm_output = {}  # (tf_name, pfm_path) -> output_path

    for tf_name, pfm_dict in sorted(tf_groups.items()):
        unique_pfms = list(pfm_dict.keys())
        tfs_processed += 1

        # Read all PFMs for this TF
        pfm_data = {}
        for p in unique_pfms:
            try:
                pfm_data[p] = read_pfm(p)
            except Exception as e:
                print(f"WARNING: Could not read {p}: {e}", file=sys.stderr)

        if not pfm_data:
            continue

        # Reference = longest PFM, tiebreak by path
        ref_path = max(pfm_data.keys(), key=lambda p: (pfm_data[p].shape[1], p))
        ref_pfm = pfm_data[ref_path]

        for pfm_path, pfm in pfm_data.items():
            base_name = os.path.basename(pfm_path)

            # For shared PFMs, create per-TF copies with TF prefix
            if pfm_path in shared_pfms:
                out_name = f"{tf_name}__{base_name}"
            else:
                out_name = base_name
            out_path = os.path.join(args.output_dir, out_name)

            total_pfms += 1

            if len(pfm_data) == 1 or pfm_path == ref_path:
                # Single PFM or reference — copy as-is
                shutil.copy2(pfm_path, out_path)
                tf_pfm_output[(tf_name, pfm_path)] = out_path
                continue

            flip, fwd_r, rc_r = should_flip(ref_pfm, pfm)
            if flip:
                flipped_pfms += 1
                rc_pfm = reverse_complement_pfm(pfm)
                write_pfm(out_path, rc_pfm)
                tf_pfm_output[(tf_name, pfm_path)] = out_path
                print(f"FLIP  {tf_name}\t{base_name}\tfwd_r={fwd_r:.3f}\trc_r={rc_r:.3f}", file=sys.stderr)
            else:
                shutil.copy2(pfm_path, out_path)
                tf_pfm_output[(tf_name, pfm_path)] = out_path

    # Write updated metadata
    with open(args.output_metadata, "w") as f:
        f.write(header + "\n")
        for e in entries:
            out_path = tf_pfm_output.get(
                (e["tf_name"], e["pfm_path"]),
                e["pfm_path"],  # fallback if somehow missing
            )
            f.write(f"{out_path}\t{e['tf_name']}\t{e['motif_id']}\t{e['source_db']}\n")

    print(f"\nSummary:", file=sys.stderr)
    print(f"  TFs processed: {tfs_processed}", file=sys.stderr)
    print(f"  Total PFM copies written: {total_pfms}", file=sys.stderr)
    print(f"  PFMs flipped: {flipped_pfms}", file=sys.stderr)
    print(f"  Shared PFMs (with per-TF copies): {len(shared_pfms)}", file=sys.stderr)
    print(f"  Output dir: {args.output_dir}", file=sys.stderr)
    print(f"  Output metadata: {args.output_metadata}", file=sys.stderr)


if __name__ == "__main__":
    main()
