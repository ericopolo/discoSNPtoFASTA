# dsr2usnps.pl

Perl script to convert a discoSnpRAD-style VCF (and any other VCF following the same conventions) into SNP-concatenated FASTA sequences per sample.

It produces two FASTA files:

* `<input.vcf>.haplo.fasta`: one sequence per sample, encoding heterozygous sites with IUPAC ambiguity codes.
* `<input.vcf>.diplo.fasta`: two sequences per sample (diploid expansion), writing REF in “copy 1” and ALT in “copy 2” for heterozygous sites.

Before converting, the script also sorts variant records by `Cluster=<integer>` (when present) and prints the size of the largest cluster to stdout.

## Requirements

* Perl (no external modules; only `strict` is used)
* Read access to the input VCF and write permission in the same directory (a temporary file is created)

## Input assumptions

This script was written for VCFs where:

* Variant lines contain `Cluster=<number>` somewhere in the line (typically in INFO), and the script will sort by that number.
* SNP records of interest start with `SNP_higher_path` (only lines matching `^SNP_higher_path` are converted).
* The header contains the `#CHROM` line with standard VCF columns, including `REF`, `ALT`, `FORMAT`, followed by sample columns.
* Sample genotype strings contain `0/0`, `0/1`, `1/1` (or phased `0|1`, etc.). Missing alleles use `.` (e.g., `./.`).

## Usage

Small help (arguments):

```text
perl dsr2usnps.pl <input.vcf> [labels.txt]

<input.vcf>    VCF file to be converted
[labels.txt]   Optional. One label per line, used to rename samples.
              The number of lines must match the number of samples in the VCF.
```

Examples:

Use sample names from the VCF:

```bash
perl dsr2usnps.pl data.vcf
```

Rename samples using a label file:

```bash
perl dsr2usnps.pl data.vcf labels.txt
```

You can also make it executable:

```bash
chmod +x dsr2usnps.pl
./dsr2usnps.pl data.vcf labels.txt
```

## Outputs

Given `data.vcf`, the script writes:

* `data.vcf.haplo.fasta`
* `data.vcf.diplo.fasta`

It also creates a temporary file `data.vcf.temp` during execution and deletes it at the end.

Stdout includes a line like:

```text
 MAIOR CLUSTER = <N> SNPs
```

(where `<N>` is the maximum number of SNP records sharing the same `Cluster` ID).

## How genotypes are encoded

For each SNP, one character is appended per sample, producing concatenated SNP strings.

Homozygotes:

* `0/0` or `0|0` → `REF`
* `1/1` or `1|1` → `ALT`

Missing genotypes:

* any genotype containing `.` (e.g., `./.`, `0/.`, `./1`) → `?`

Heterozygotes (haplo FASTA):

Heterozygotes are encoded with IUPAC ambiguity codes based on the REF/ALT pair:

* A/C → M
* A/G → R
* A/T → W
* C/G → S
* C/T → Y
* G/T → K

Heterozygotes (diplo FASTA):

For heterozygotes, the script writes:

* “copy 1” gets `REF`
* “copy 2” gets `ALT`

Important: the diploid FASTA writes the same header (`>sampleID`) twice per sample (one per copy), without adding suffixes like `_1` and `_2`.

## What the script does internally

1. Cluster sorting step
   Reads the VCF and separates lines with `Cluster=<n>`. These lines are sorted numerically by `n` and written back into a temporary VCF (`<input>.temp`) together with all non-cluster lines.

2. VCF → FASTA conversion step
   Parses the `#CHROM` header to find `REF`, `ALT`, and the first sample column (right after `FORMAT`). Then processes only records starting with `SNP_higher_path`, extracting genotypes and concatenating per-sample sequences.

## Notes and limitations

* Only biallelic SNP coding is supported (alleles `0`, `1`, and `.`). Multi-allelic genotypes (e.g., `2`) are not handled.
* Only records whose first field starts with `SNP_higher_path` are converted.
* Missing data is encoded as `?` (not `N`).
* Diploid output does not preserve phase and does not distinguish `0/1` from `1/0` (it always writes REF in copy 1 and ALT in copy 2).
* The “Cluster sorting” is based only on the integer captured from `Cluster=<n>`.
