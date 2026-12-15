# moods_to_bed.awk — Convert MOODS semicolon-delimited output to genomic BED
#
# Input: MOODS output with --sep ";" from bedtools getfasta sequences
#   Fields: seq_header;motif_file;position;strand;score;sequence[;iupac]
#   seq_header format from bedtools getfasta: "chr:start-end"
#
# Output (tab-separated):
#   chr  motif_start  motif_end  motif_id  score  strand  sequence  peak_chr  peak_start  peak_end
#
# Usage:
#   awk -v motif_id="AC0001" -f moods_to_bed.awk moods_output.txt

BEGIN { FS = ";" }
{
    # Parse sequence header: "chr1:1000-2000" or ">chr1:1000-2000"
    header = $1
    gsub(/^>/, "", header)
    # Split on : and - to get chr, peak_start, peak_end
    n = split(header, parts, /[:-]/)
    chr = parts[1]
    peak_start = int(parts[2])

    pos = int($3)
    strand = $4
    score = $5 + 0
    seq = $6

    motif_len = length(seq)
    genomic_start = peak_start + pos
    genomic_end = genomic_start + motif_len

    # Use motif_id from -v variable if set, otherwise derive from motif filename
    mid = motif_id
    if (mid == "") {
        mid = $2
        # Strip path and extension
        sub(/.*\//, "", mid)
        sub(/\.pfm$/, "", mid)
    }

    print chr "\t" genomic_start "\t" genomic_end "\t" mid "\t" score "\t" strand "\t" seq "\t" chr "\t" peak_start "\t" parts[3]
}
