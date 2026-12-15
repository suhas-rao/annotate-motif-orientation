# annotate-motif-orientation

Annotate peaks (ChIP-seq peaks, DHSs, or any genomic intervals) with the best-matching
motif of a transcription factor, the **strand** (orientation) of that motif, and a
**confidence** call for whether the motif site is unambiguous.

It was built to orient CTCF sites at chromatin loop anchors, but it works for any TF that
has position frequency matrices (PFMs).

For each peak file the pipeline:

1. scans the peak sequences with every PFM of the file's TF (MOODS);
2. picks the single best-scoring hit and reports its position, motif, strand and score;
3. groups all hits into non-overlapping loci and calls the peak `high_confidence` if the
   best locus clearly beats every other locus, `low_confidence` otherwise, and `no_hit`
   if nothing passes the threshold;
4. writes a per-file summary.

> **The PFMs must be strand-aligned beforehand.** The pipeline reports the strand of each hit
> relative to its PFM as written and does not reorient PFMs itself. If a TF has several PFMs,
> run `tools/align_pfm_strands.py` once first (see
> [Strand convention and PFM alignment](#strand-convention-and-pfm-alignment)); otherwise
> strand calls from different PFMs are not comparable.

---

## Requirements

| tool | used for |
|---|---|
| bash ≥ 4, GNU coreutils, awk | pipeline logic |
| [bedtools](https://bedtools.readthedocs.io) | sequence extraction (`getfasta`), MoDISco overlap |
| [MOODS](https://github.com/jhkorhonen/MOODS) (`moods-dna.py`, MOODS-python ≥ 1.9.4) | motif scanning |
| SLURM (`sbatch`) | each stage runs as a job |
| Python 3 + numpy | only for `tools/align_pfm_strands.py` |

`moods-dna.py` and `bedtools` must be on `PATH` inside the jobs. Either have them on `PATH`
when you launch, or put them in a conda environment and pass `--conda-env` with its name or, more robustly, its full path (the job may see a different conda installation than your shell). Jobs are
submitted with `--export=ALL`, so they inherit the launching shell's environment.

The reference FASTA needs a `.fai` index (`samtools faidx genome.fa`).

---

## Quick start

```bash
bash run_pipeline.sh \
  --chip-dir       example/peaks \
  --motif-metadata example/motifs/metadata.tsv \
  --ref            /path/to/GRCh38.fa \
  --outdir         results/ \
  [--conda-env moods] [--partition <partition>]
```

The example is 500 GM12878 CTCF ChIP-seq peaks on chr22 and the JASPAR CTCF matrix
MA0139.1 (one PFM, so no alignment needed). Results appear as
`results/CTCF-human_GM12878_ENCFF796WRU_chr22_annotated.bed` plus `results/summary.tsv`
(see [Outputs](#outputs)). Expected summary: 500 peaks,
470 with a motif hit, 439 `high_confidence` (441 / 422 with `--legacy-score-threshold`).

---

## Inputs

### 1. Peak files (`--chip-dir`)

Every `*.bed` in the directory is processed, except files already named `*_annotated.bed`.

- **The TF is taken from the file name.** Everything before `-human_` is the TF:
  `CTCF-human_GM12878_ENCFF796WRU.bed` → `CTCF`.
  The TF is matched case-insensitively against the `tf_name` column of the motif table.
  A file whose TF has no motifs is passed through with every peak labelled `no_hit`.
- **At least 10 tab-separated columns** (narrowPeak layout). Columns 1–3 are the interval;
  columns 4–10 are carried through unchanged and are not used. For a plain BED, pad columns
  4–10 with placeholders (e.g. `. 0 . 0 0 -1 0`).
- **Each interval must be unique** (peaks are keyed by `chrom:start-end`).

### 2. Motif table (`--motif-metadata`)

A TSV with a header row and these columns:

| column | content |
|---|---|
| `pfm_path` | path to a PFM file; relative paths are resolved against the table's own directory |
| `tf_name` | TF the PFM belongs to; must match the peak-file prefix |
| `motif_id` | free text, not used by the pipeline |
| `source_db` | free text, not used by the pipeline |

The same PFM listed several times for one TF is scanned once. The output reports the motif by
the PFM's **file name without extension**.

**PFM format**: 4 whitespace-separated rows (A, C, G, T), one column per motif position,
holding counts or probabilities. MOODS converts each matrix to log-odds (see below).

### 3. Reference genome (`--ref`)

FASTA with `.fai` index, in the same coordinate system as the peaks.

### 4. MoDISco hits (optional, `--modisco-hits`)

One or more BED files (comma-separated, may be `.gz`) of MoDISco seqlet or pattern hits for
this TF; only columns 1–3 are used. See step 2 of the method for what they change.

---

## Method

### Step 1 — Scan (`modules/00_scan_motifs.sh`)

For each peak file:

1. Collect the TF's PFMs from the motif table.
2. Extract the sequence of **every whole peak interval** (`bedtools getfasta`; the summit,
   column 10, is not used).
3. Scan each PFM over all peak sequences with MOODS, both strands:

   ```
   moods-dna.py --batch --log-base 2 --lo-bg <A C G T> <threshold options> -m <pfm>
   ```

   - **Scoring.** Each PFM becomes a log2-odds matrix against a genome background
     (`--lo-bg`, default A/T 0.2977, C/G 0.2023, the GRCh38 composition; set it with
     `--bg-freqs`). MOODS adds a total pseudocount of 0.01 per column. A hit's **score** is
     the sum of the matrix entries for the matched bases, i.e. log2 of the likelihood ratio
     motif vs background.
   - **Threshold.** By default MOODS keeps hits with p ≤ `--hit-pvalue` (1e-4), with the
     p-value computed under the same genome background (`--bg` = `--lo-bg`). The cut is
     therefore one p-value for every PFM, per position and strand, on sequence of genome
     composition. See [Threshold modes](#threshold-modes) for the original score-based
     threshold.
4. Convert MOODS output to genomic coordinates: motif start = peak start + MOODS position,
   motif end = start + motif width. Hits from all PFMs are pooled into one
   `all_hits.bed` per peak file.

### Step 2 — Best hit and confidence (`modules/01_annotate_peaks.sh` → `awk/pick_best_hit.awk`)

For each peak, using all hits that pass the threshold:

1. **Best hit** = the single hit with the highest score, over every PFM and both strands.
   It supplies the reported motif position, name, strand and score. On an exact tie the hit
   listed first is kept.
2. **Loci.** Hits are sorted by start and merged into loci by greedy interval merging: a hit
   that overlaps the current locus (start < locus end) joins and extends it, regardless of
   strand or PFM. A locus's score is the maximum score of its hits. Several PFMs matching the
   same site, or a palindromic site matched on both strands, therefore count as one locus.
3. **Confidence**:

   | situation | call |
   |---|---|
   | no hits | `no_hit` |
   | one locus | `high_confidence` |
   | ≥ 2 loci and best-locus score − second-best-locus score ≥ `--locus-gap-threshold` (default 5, i.e. a 32-fold likelihood ratio) | `high_confidence` |
   | ≥ 2 loci and the peak overlaps any MoDISco hit (only with `--modisco-hits`) | `high_confidence` |
   | otherwise | `low_confidence` |

   `low_confidence` therefore means the peak contains two or more separate motif sites that
   score within the gap of each other, so which one the TF uses is ambiguous. The reported
   hit is still the top-scoring one.

### Step 3 — Summary (`modules/02_summarize.sh`)

Per annotated file: number of peaks, number and fraction with a motif hit, number and
fraction `high_confidence`.

### Threshold modes

| | default: `--hit-pvalue P` (P = 1e-4) | `--legacy-score-threshold` |
|---|---|---|
| MOODS call | `-p P --bg <genome background>`: threshold computed under the **same** background used for scoring | `-p <--pvalue>` (default 1e-4): threshold computed under MOODS' default **uniform** background |
| score filter in step 2 | none | hits with score < `--score-threshold` (default 7) are dropped |
| what a passing hit means | p ≤ P per PFM, per position, on genome-composition sequence | score ≥ max(7, the per-PFM score that has p = 1e-4 on uniform sequence) |

The legacy mode is the pipeline's original threshold, kept so earlier results can be
reproduced exactly. Its two settings don't correspond to one p-value:

- **The scan usually decides, not the score.** For typical CTCF matrices the uniform-
  background p = 1e-4 cut sits at a score of about 8–13, above 7, so the score filter rarely
  removes anything. Under a genome-composition background that cut is stricter than 1e-4,
  about 2e-5 to 6e-5 for the CTCF matrices we tested.
- **A fixed score means a different p-value for every PFM.** Matrices differ in width and
  information content, so score 7 is p ≈ 1e-4 for one PFM and p ≈ 1e-5 for another.

At the same nominal 1e-4 the default mode is therefore more permissive than the legacy mode:
expect more hits and more `low_confidence` peaks. On 44,217 GM12878 CTCF ChIP-seq peaks
(ENCFF796WRU, JASPAR MA0139.1) the default gives 89.5% with a hit / 83.3% high-confidence,
the legacy mode 80.5% / 77.2%. `--pvalue` and `--score-threshold` are rejected unless
`--legacy-score-threshold` is given.

### Strand convention and PFM alignment

The reported strand is the MOODS strand of the best hit **relative to the PFM as written**.
Strand is only comparable across PFMs, and so across peaks whose best hits come from
different PFMs, if every PFM of a TF is written in the same orientation.

`tools/align_pfm_strands.py` does this for each TF:

- It takes the longest PFM as the reference.
- For every other PFM it compares the forward and the reverse complement against the
  reference with an ungapped sliding alignment (mean Euclidean distance between column
  probability vectors, minimum overlap max(4, half the shorter motif)).
- It writes the reverse complement when that matches better, along with a new motif table
  pointing at the aligned copies.

This is a separate, one-off preparation step; the pipeline itself never aligns. Run it on
any new motif collection, pass the motif table it writes to `--motif-metadata`, and check the
result against a known reference matrix. For CTCF we use JASPAR MA0139.1 forward
(`TGGCCACCAGGGGGCGCTA`) as `+`.

---

## Outputs

Inside `--outdir`:

```
<peak_file_basename>_annotated.bed    the annotated peaks (one per input file; columns below)
summary.tsv                           one row per annotated file
<peak_file_basename>/
    all_hits.bed           every hit that passed the MOODS threshold (before the score filter)
    motif_list.tsv         PFMs scanned for this file
    peaks.fa               extracted peak sequences
    .done_scan_motifs, .done_annotate_peaks    resume sentinels
logs/                      SLURM stdout/stderr per stage
```

The input directory is only read, never written to.

`<basename>_annotated.bed`:

| column | content |
|---|---|
| 1–10 | the input row, unchanged |
| 11 | best hit start (0-based, BED) |
| 12 | best hit end |
| 13 | motif (PFM file name without extension) |
| 14 | strand (`+`/`-`) relative to the PFM as written |
| 15 | score (log2-odds) |
| 16 | `high_confidence` / `low_confidence` / `no_hit` |
| 17 | `yes`/`no` peak overlaps a MoDISco hit (only with `--modisco-hits`) |

`no_hit` rows have `.` in columns 11–15.

`all_hits.bed` columns: chrom, motif start, motif end, motif, score, strand, matched sequence,
peak chrom, peak start, peak end.

---

## Options

| option | default | meaning |
|---|---|---|
| `--chip-dir DIR` | required | peak files |
| `--motif-metadata FILE` | required | motif table |
| `--ref FILE` | required | reference FASTA |
| `--outdir DIR` | required | output directory (annotated files, summary, work files) |
| `--hit-pvalue P` | 1e-4 | per-PFM p-value cut under the genome background |
| `--legacy-score-threshold` | off | use the original threshold (the two options below) instead |
| `--pvalue P` | 1e-4 | (legacy) MOODS p-value under a uniform background |
| `--score-threshold S` | 7 | (legacy) minimum score |
| `--bg-freqs "A C G T"` | GRCh38 | background composition for scoring and for the `--hit-pvalue` cut |
| `--locus-gap-threshold G` | 5 | score gap for `high_confidence` |
| `--modisco-hits F[,F]` | none | MoDISco BED file(s) |
| `--conda-env NAME\|PATH` | none | conda env (name or full prefix path) activated in the scan job |
| `--threads`, `--mem`, `--time` | 2, 16G, 4:00:00 | scan job resources |
| `--annot-mem` | 8G | annotate job memory (raise for >10⁵ peaks with many PFMs) |
| `--partition`, `--account` | cluster default | SLURM partition / account |
| `--start-from`, `--end-at` | | `scan_motifs` / `annotate_peaks` / `summarize` |
| `--dry-run` | | log what would be submitted |

**Resuming.** A stage that has finished for a file leaves a `.done_<stage>` sentinel and is
skipped on rerun. Delete the sentinel (or the file's folder in `--outdir`) to redo it.

---

## Behaviours to be aware of

- **The whole peak is scanned and the summit is ignored.** In a broad peak the best hit can
  be far from where the factor binds. This is the main reason two methods disagree on which
  site a peak uses.
- **The best hit compares raw scores across PFMs.** Wider or more informative PFMs reach
  higher scores, so with many PFMs the choice between two *different* sites leans toward
  sites matched by those PFMs. Within one site it hardly matters, because overlapping hits
  form one locus.
- **Loci merge by chaining.** A run of pairwise-overlapping hits forms a single locus, so
  two adjacent sites bridged by a long PFM's hit count as one locus. The peak can then be
  `high_confidence` although it contains two sites.
- **MoDISco support is peak-level, not locus-level.** Any MoDISco hit anywhere in the peak
  makes a multi-locus peak `high_confidence`, whichever locus it supports.
- **A hit is a sequence match, not evidence of binding.** On non-ChIP intervals such as DHSs,
  many peaks get a hit without being bound by the TF.

---

## Helper tools

- `tools/align_pfm_strands.py --metadata in.tsv --output-dir aligned/ --output-metadata out.tsv`
  strand-aligns the PFMs of each TF (see
  [Strand convention and PFM alignment](#strand-convention-and-pfm-alignment)). It reads and
  writes the same four-column motif table the pipeline takes.

---

## Example data

- `example/motifs/CTCF_MA0139.1.pfm`: JASPAR 2022 matrix MA0139.1 (CTCF), JASPAR,
  CC BY 4.0.
- `example/peaks/CTCF-human_GM12878_ENCFF796WRU_chr22.bed`: the 500 highest-signal chr22 peaks of
  ENCODE GM12878 CTCF ChIP-seq peak file ENCFF796WRU (GRCh38).

---

## License

MIT; see `LICENSE`. The example motif is from JASPAR (CC BY 4.0) and the example peaks are
from ENCODE.
