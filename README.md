# pfk13-sanger-qc: reproducible QC and variant calling for *Plasmodium falciparum* kelch13 (PfK13) Sanger traces

A small, scripted pipeline that turns raw Sanger sequencing traces (`.ab1`) of the
*Plasmodium falciparum* **kelch13** gene (PfK13, PF3D7_1343700) into documented,
quality-filtered **artemisinin resistance marker** calls, including **mixed
(wild-type/mutant) infections**.

It replaces by-eye trimming and alignment-based calling (e.g. in FinchTV or
BioEdit) with fixed, stated rules, so every call can be traced back to a Phred
value, a peak-height ratio and a chromatogram, and every run can be repeated
exactly.

What it does for each trace:

* quality-trims both ends with the Mott (modified-Richardson) algorithm;
* maps every base to the 3D7 PfK13 coding sequence (either strand);
* calls each codon of the propeller domain (453-714 by default) only if all
  three bases have Phred >= 20;
* detects mixed bases from the four dye-channel peak heights and reports the
  minor-allele codon, so mixed WT/mutant infections are explicit;
* flags noisy traces, low-quality codons and dye-blob artefacts instead of
  silently counting them;
* writes per-sample QC, per-codon calls, a variant/mixed event list, mutation
  prevalence (with and without mixed infections), a threshold sensitivity
  table, a codon quality heat-map and a chromatogram for every reported codon.

## Install

Python 3.11 or newer.

```bash
git clone https://github.com/Festus-David-Lutaaya/pfk13-sanger-qc.git
cd pfk13-sanger-qc
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Usage

Put your `.ab1` files in one folder and run:

```bash
python3 pfk13_sanger_qc.py --ab1-dir path/to/traces --out path/to/results
```

Options:

| Option | Default | Meaning |
|---|---|---|
| `--ab1-dir` | required | Folder containing the `.ab1` files |
| `--out` | required | Output folder; `tables/` and `figures/` are created inside it |
| `--ref` | `reference/PF3D7_1343700_K13_CDS_3D7.fasta` | Reference CDS in FASTA format |
| `--config` | `config/default.toml` | Parameter file (see below) |
| `--no-plots` | off | Skip figures (faster) |
| `--<parameter>` | from config | Override any config value, e.g. `--mixed-ratio 0.25 --codon-start 440` |

**Sample IDs.** By default the sample ID is the file name without `.ab1`. If your
sequencing provider adds plate/well/primer suffixes, set `sample_id_regex` in the
config (or `--sample-id-regex`); group 1 of the match is used as the ID, for
example `"^(.+?)_Plate"`.

**Reads.** Forward and reverse reads are both accepted (the strand is detected
automatically) but each file is analysed on its own; reads are not merged into
contigs. The read must span the codons you want to call.

**Other regions.** The bundled reference is the full PfK13 CDS, so other codon
ranges only need `codon_start`/`codon_end`. For another gene, pass its CDS with
`--ref` and adjust the codon range.

## Parameters

All parameters live in [`config/default.toml`](config/default.toml). Copy it,
edit it and pass it with `--config` to keep a documented setting for your own
project. The values actually used are written to `tables/run_parameters.json`
on every run.

| Parameter | Default | Meaning |
|---|---|---|
| `error_limit` | 0.01 | Mott trimming limit (0.01 = Phred 20) |
| `min_trim_len` | 300 | Trimmed reads shorter than this are FAILED |
| `min_q` | 20 | Every base of a codon must have Phred >= this for the codon to be called |
| `codon_start`, `codon_end` | 453, 714 | Codon range analysed (PfK13 propeller domain) |
| `mixed_ratio` | 0.30 | Secondary/primary peak-height ratio that defines a mixed base |
| `noise_fold` | 3.0 | The ratio must also be >= 3x the local background |
| `noise_window` | 10 | +/- bases used for the local background (median ratio) |
| `max_mixed_sites` | 2 | More mixed bases than this in the analysed codons marks the trace NOISY |
| `sensitivity_ratios` | 0.20 ... 0.50 | Mixed calls are re-counted at each of these ratios |
| `dye_blob_start`, `dye_blob_end` | 60, 90 | Read positions where BigDye v3.1 dye blobs appear; mixed calls there are flagged |
| `match_score` ... `extend_gap_score` | 2, -3, -5, -2 | Local alignment scores |
| `sample_id_regex` | empty | How to derive the sample ID from the file name |

## Methods

1. **Base calls and quality.** The unedited KB basecaller calls (`PBAS2`),
   Phred values (`PCON2`), peak positions (`PLOC2`) and the four raw dye
   channels (`DATA9-12`) are read from each `.ab1` with Biopython.
2. **Quality trimming (Mott algorithm).** Each base gets the score
   `error_limit - 10^(-Q/10)`; the maximum-scoring contiguous segment is kept.
   This is the rule used by phred (`-trim_alt`), Geneious and Biopython. No
   post-alignment trimming is done: a codon is analysed only if all three bases
   lie inside the trimmed segment and align to the reference.
3. **Mapping.** The trimmed read is aligned locally (Smith-Waterman) to the
   reference CDS on both strands and the better strand is kept. Each read base
   gets a CDS coordinate.
4. **Peak heights.** At each called peak, the maximum of each dye channel is
   taken within +/- one third of the local peak spacing. The secondary/primary
   ratio is the second-highest channel divided by the highest. The secondary
   signal counts only if it is a true local maximum, not the shoulder of a
   neighbouring peak.
5. **Mixed bases.** A base is mixed when ratio >= `mixed_ratio`, ratio >=
   `noise_fold` x the local background ratio, and the secondary signal is a true
   peak. The minor codon is built from the secondary base, so each mixed codon is
   classed as mixed WT/mutant, mixed synonymous or mixed mutant/mutant.
6. **Codon calls.** Each codon is compared with the reference and classed as
   reference, synonymous or non-synonymous, using the primary peaks.
7. **Trace-level QC.** PfK13 is highly conserved, so more than
   `max_mixed_sites` mixed bases in one read indicates a noisy or contaminated
   trace rather than biology; such traces are marked NOISY. Reads with fewer than
   `min_trim_len` good bases are FAILED. Traces covering every codon are PASS,
   others PARTIAL.
8. **Flags.** An event is *not scored* if any base of the codon has Phred <
   `min_q`, the trace is NOISY, or a mixed call falls in the dye-blob window.
   Flagged events are still listed, with chromatograms, so they can be reviewed.
9. **Prevalence.** Denominator = QC-passed traces (PASS or PARTIAL) with the
   codon called. The main estimate counts a mixed WT/mutant infection as mutant
   (the infection carries the resistance allele); a pure-only estimate is given
   alongside.
10. **Chromatograms.** For every codon that differs from the reference or has a
    mixed peak, a plot of the four channels with base calls, peak ratios and
    Phred bars is saved for visual confirmation.

Results are deterministic: the same traces, reference and parameters always
give the same tables.

## Outputs

| File | Content |
|---|---|
| `tables/per_sample_qc.tsv` | Raw and trimmed length, trim coordinates, mean Phred, strand, CDS span, indels, codons called, mixed sites, QC status |
| `tables/per_codon_calls.tsv` | Every sample x codon: trace codon and amino acid, Phred of each base, read position, peak ratio, mixed flags at each sensitivity threshold |
| `tables/variant_and_mixed_events.tsv` | Every non-reference or mixed codon, with flags, final call and chromatogram file |
| `tables/mutation_prevalence.tsv` | Per mutation: n scored, pure, mixed, flagged, prevalence with and without mixed |
| `tables/variant_position_quality.tsv` | Phred at each variant codon across all samples and in the mutant samples |
| `tables/synonymous_changes.tsv` | Synonymous changes that passed all filters |
| `tables/mixed_threshold_sensitivity.tsv` | Mixed codons and samples at each ratio threshold |
| `tables/run_parameters.json` | Parameters, reference and package versions of the run |
| `tables/all_tables.xlsx` | All tables in one workbook (needs `openpyxl`) |
| `figures/codon_quality_heatmap.png` | Minimum Phred of every codon in every sample |
| `figures/chromatograms/*.png` | One plot per reported codon |

Always look at the chromatograms of reported variants before publishing
them, and confirm low-frequency or unexpected mutations by re-sequencing or
reverse reads where possible.

## Reference sequence

`reference/PF3D7_1343700_K13_CDS_3D7.fasta` is the *P. falciparum* 3D7 kelch13
coding sequence (NCBI RefSeq XM_001350122.1, 2,181 nt, 726 aa + stop).

## Tests

The tests build synthetic `.ab1` traces from the reference (wild type, a pure
C580Y, a mixed R539T and a too-short read) and check the calls end to end. No
real data is needed.

```bash
pip install -r requirements-dev.txt
python3 -m pytest
```

## Citation and licence

MIT licence, copyright (c) 2026 Festus David Lutaaya. If you use this pipeline
in a publication, please cite this repository.
