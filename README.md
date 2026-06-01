# japalityCIB

`japalityCIB` is a small Rust command-line tool for safely merging paired-end FASTQ files from the same biological sample sequenced on two platforms, such as Illumina and BGI/Huada.

It is designed for metagenomic and microbiome workflows where the same sample has been sequenced more than once and the downstream analysis should use a single combined paired-end FASTQ dataset.

## What it does

- Recursively scans an Illumina result folder and a BGI/Huada result folder.
- Detects complete paired-end FASTQ sets.
- Merges Illumina R1 with BGI/Huada R1.
- Merges Illumina R2 with BGI/Huada R2.
- Writes gzip-compressed paired-end outputs.
- Writes a manifest describing every input file used in the merge.
- Validates FASTQ line counts by default.
- Supports dry-run mode before writing output.
- Streams large files without loading the full FASTQ into memory.

## What it does not do

`japalityCIB` is intentionally focused on safe FASTQ concatenation. It does not perform:

- adapter trimming
- quality filtering
- read deduplication
- host or contaminant removal
- platform bias correction
- taxonomic classification
- read normalization

Run quality control and downstream analysis with your preferred tools after the merge.

## Supported input files

The tool supports:

- `.fastq`
- `.fq`
- `.fastq.gz`
- `.fq.gz`

Common paired-end naming styles are detected, including:

- `sample_R1.fastq.gz` / `sample_R2.fastq.gz`
- `sample_1.fq.gz` / `sample_2.fq.gz`
- `sample-r1.fastq` / `sample-r2.fastq`
- `sample.1.fq` / `sample.2.fq`

## Installation

Install Rust first if it is not already available:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

Build the release binary:

```bash
cargo build --release
```

The binary will be created at:

```bash
target/release/japalityCIB
```

## Quick start

Always run a dry run first:

```bash
./target/release/japalityCIB \
  --illumina /path/to/illumina_result \
  --bgi /path/to/bgi_or_huada_result \
  --out /path/to/merged_fastq \
  --sample sample_name \
  --dry-run
```

If the detected R1/R2 files are correct, run the merge:

```bash
./target/release/japalityCIB \
  --illumina /path/to/illumina_result \
  --bgi /path/to/bgi_or_huada_result \
  --out /path/to/merged_fastq \
  --sample sample_name \
  --output-prefix sample_illumina_bgi_merged
```

Output files:

```text
sample_illumina_bgi_merged_R1.fastq.gz
sample_illumina_bgi_merged_R2.fastq.gz
sample_illumina_bgi_merged_merge_manifest.tsv
```

## When sample names differ

Vendors often use different file names for the same sample. Use platform-specific filters when needed:

```bash
./target/release/japalityCIB \
  --illumina /path/to/illumina_result \
  --bgi /path/to/bgi_or_huada_result \
  --out /path/to/merged_fastq \
  --illumina-sample illumina_keyword \
  --bgi-sample bgi_keyword \
  --output-prefix merged_sample
```

## Options

| Option | Description |
|---|---|
| `--illumina <DIR>` | Illumina result folder to scan recursively. |
| `--bgi <DIR>` | BGI/Huada result folder to scan recursively. |
| `-o, --out <DIR>` | Output folder for merged FASTQ files and manifest. |
| `--sample <TEXT>` | Shared sample keyword used to select matching FASTQ pairs. |
| `--illumina-sample <TEXT>` | Illumina-specific sample keyword. Overrides `--sample` for Illumina. |
| `--bgi-sample <TEXT>` | BGI/Huada-specific sample keyword. Overrides `--sample` for BGI/Huada. |
| `--output-prefix <TEXT>` | Output filename prefix. |
| `--dry-run` | Show the merge plan without writing output files. |
| `--force` | Overwrite existing output files. |
| `--no-validate-fastq` | Skip FASTQ line-count validation for faster trusted merges. |

## Manifest

Each merge writes a tab-separated manifest:

```text
source  mate  input_path  input_bytes  fastq_lines  fastq_records  output_path
```

This makes the merged dataset traceable and reproducible.

## Important notes

- Only merge FASTQ files from the same biological sample.
- Keep R1 and R2 separate; do not merge R1 with R2.
- Merging increases read depth but does not remove platform-specific bias.
- For platform comparison studies, analyze Illumina and BGI/Huada separately as well as together.
- For production workflows, perform QC before and after merging.

## Development

Run checks:

```bash
cargo check
cargo test
```

Format code:

```bash
cargo fmt
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE).
