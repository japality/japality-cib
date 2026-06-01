use anyhow::{Context, Result, anyhow, bail};
use clap::Parser;
use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::thread;
use walkdir::WalkDir;

#[derive(Parser, Debug)]
#[command(
    name = "japalityCIB",
    version,
    about = "Merge matched Illumina and BGI paired-end FASTQ files for the same sample."
)]
struct Cli {
    /// Illumina analysis result folder, e.g. analysis_result_A250400410429-1
    #[arg(long, value_name = "DIR")]
    illumina: PathBuf,

    /// BGI/Huada result folder, e.g. F25A040013217-01_WEIxcnbhM
    #[arg(long, value_name = "DIR")]
    bgi: PathBuf,

    /// Output folder for merged FASTQ files and manifest
    #[arg(short, long, value_name = "DIR")]
    out: PathBuf,

    /// Optional sample keyword used when a folder contains multiple FASTQ pairs
    #[arg(long, value_name = "TEXT")]
    sample: Option<String>,

    /// Optional Illumina-specific sample keyword; overrides --sample for Illumina
    #[arg(long, value_name = "TEXT")]
    illumina_sample: Option<String>,

    /// Optional BGI/Huada-specific sample keyword; overrides --sample for BGI
    #[arg(long, value_name = "TEXT")]
    bgi_sample: Option<String>,

    /// Output file prefix. Defaults to the sample keyword, otherwise japalityCIB_merged
    #[arg(long, value_name = "TEXT")]
    output_prefix: Option<String>,

    /// Print what would be merged without writing output FASTQ files
    #[arg(long)]
    dry_run: bool,

    /// Overwrite existing output files
    #[arg(long)]
    force: bool,

    /// Skip FASTQ record counting and line-count validation during merge
    #[arg(long)]
    no_validate_fastq: bool,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
enum ReadMate {
    R1,
    R2,
}

impl ReadMate {
    fn suffix(self) -> &'static str {
        match self {
            Self::R1 => "R1",
            Self::R2 => "R2",
        }
    }
}

#[derive(Debug, Clone)]
struct FastqFile {
    path: PathBuf,
    mate: ReadMate,
    compressed: bool,
    bytes: u64,
}

#[derive(Debug, Clone)]
struct FastqPair {
    sample_key: String,
    r1: FastqFile,
    r2: FastqFile,
}

#[derive(Debug)]
struct MergeStats {
    source: &'static str,
    mate: ReadMate,
    input_path: PathBuf,
    input_bytes: u64,
    output_path: PathBuf,
    fastq_lines: Option<u64>,
    fastq_records: Option<u64>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    run(cli)
}

fn run(cli: Cli) -> Result<()> {
    let illumina_filter = cli.illumina_sample.as_deref().or(cli.sample.as_deref());
    let bgi_filter = cli.bgi_sample.as_deref().or(cli.sample.as_deref());
    let illumina_pair = select_pair("Illumina", &cli.illumina, illumina_filter)?;
    let bgi_pair = select_pair("BGI", &cli.bgi, bgi_filter)?;
    let output_prefix = cli
        .output_prefix
        .clone()
        .or_else(|| cli.sample.clone())
        .unwrap_or_else(|| "japalityCIB_merged".to_string());

    println!("japalityCIB merge plan");
    println!("  Illumina sample key: {}", illumina_pair.sample_key);
    println!("  BGI sample key:      {}", bgi_pair.sample_key);
    println!("  Output prefix:       {}", output_prefix);
    println!("  Output folder:       {}", cli.out.display());
    println!();
    print_pair("Illumina", &illumina_pair);
    print_pair("BGI", &bgi_pair);

    if cli.dry_run {
        println!();
        println!("Dry run only: no FASTQ files were written.");
        return Ok(());
    }

    fs::create_dir_all(&cli.out)
        .with_context(|| format!("failed to create output directory {}", cli.out.display()))?;

    let r1_out = cli.out.join(format!("{output_prefix}_R1.fastq.gz"));
    let r2_out = cli.out.join(format!("{output_prefix}_R2.fastq.gz"));
    let manifest_out = cli.out.join(format!("{output_prefix}_merge_manifest.tsv"));
    ensure_output_available(&r1_out, cli.force)?;
    ensure_output_available(&r2_out, cli.force)?;
    ensure_output_available(&manifest_out, cli.force)?;

    let validate_fastq = !cli.no_validate_fastq;
    let r1_inputs = [("Illumina", &illumina_pair.r1), ("BGI", &bgi_pair.r1)];
    let r2_inputs = [("Illumina", &illumina_pair.r2), ("BGI", &bgi_pair.r2)];
    let (mut stats, r2_stats) = thread::scope(|scope| {
        let r1_handle =
            scope.spawn(|| merge_mate(ReadMate::R1, &r1_inputs, &r1_out, validate_fastq));
        let r2_handle =
            scope.spawn(|| merge_mate(ReadMate::R2, &r2_inputs, &r2_out, validate_fastq));

        let r1_stats = r1_handle
            .join()
            .map_err(|_| anyhow!("R1 merge worker panicked"))??;
        let r2_stats = r2_handle
            .join()
            .map_err(|_| anyhow!("R2 merge worker panicked"))??;
        Ok::<_, anyhow::Error>((r1_stats, r2_stats))
    })?;
    stats.extend(r2_stats);
    write_manifest(&manifest_out, &stats)?;

    println!();
    println!("Merged FASTQ files written:");
    println!("  {}", r1_out.display());
    println!("  {}", r2_out.display());
    println!("Manifest:");
    println!("  {}", manifest_out.display());
    Ok(())
}

fn print_pair(label: &str, pair: &FastqPair) {
    println!("{label}:");
    println!("  R1 {}", pair.r1.path.display());
    println!("  R2 {}", pair.r2.path.display());
}

fn ensure_output_available(path: &Path, force: bool) -> Result<()> {
    if path.exists() && !force {
        bail!(
            "output file already exists: {} (use --force to overwrite)",
            path.display()
        );
    }
    Ok(())
}

fn select_pair(label: &'static str, root: &Path, sample_filter: Option<&str>) -> Result<FastqPair> {
    if !root.exists() {
        bail!("{label} folder does not exist: {}", root.display());
    }
    let pairs = discover_pairs(root)?;
    if pairs.is_empty() {
        bail!(
            "no complete paired-end FASTQ set found under {}",
            root.display()
        );
    }

    let filtered: Vec<_> = if let Some(filter) = sample_filter {
        let filter_lc = filter.to_lowercase();
        pairs
            .into_iter()
            .filter(|pair| {
                pair.sample_key.to_lowercase().contains(&filter_lc)
                    || pair
                        .r1
                        .path
                        .to_string_lossy()
                        .to_lowercase()
                        .contains(&filter_lc)
                    || pair
                        .r2
                        .path
                        .to_string_lossy()
                        .to_lowercase()
                        .contains(&filter_lc)
            })
            .collect()
    } else {
        pairs
    };

    match filtered.len() {
        0 => bail!(
            "{label} folder contains FASTQ pairs, but none matched --sample {}",
            sample_filter.unwrap_or("")
        ),
        1 => Ok(filtered.into_iter().next().unwrap()),
        _ => {
            let candidates = filtered
                .iter()
                .map(|pair| format!("  - {}", pair.sample_key))
                .collect::<Vec<_>>()
                .join("\n");
            bail!(
                "{label} folder contains multiple FASTQ pairs. Use --sample to choose one:\n{}",
                candidates
            )
        }
    }
}

fn discover_pairs(root: &Path) -> Result<Vec<FastqPair>> {
    let mut grouped: BTreeMap<String, BTreeMap<ReadMate, FastqFile>> = BTreeMap::new();

    for entry in WalkDir::new(root).follow_links(false) {
        let entry = entry.with_context(|| format!("failed to walk {}", root.display()))?;
        if !entry.file_type().is_file() {
            continue;
        }
        let path = entry.path();
        if let Some((sample_key, mate, compressed)) = parse_fastq_name(path) {
            let bytes = entry
                .metadata()
                .with_context(|| format!("failed to read metadata for {}", path.display()))?
                .len();
            let fastq = FastqFile {
                path: path.to_path_buf(),
                mate,
                compressed,
                bytes,
            };
            grouped.entry(sample_key).or_default().insert(mate, fastq);
        }
    }

    let mut pairs = Vec::new();
    for (sample_key, mates) in grouped {
        if let (Some(r1), Some(r2)) = (mates.get(&ReadMate::R1), mates.get(&ReadMate::R2)) {
            pairs.push(FastqPair {
                sample_key,
                r1: r1.clone(),
                r2: r2.clone(),
            });
        }
    }
    Ok(pairs)
}

fn parse_fastq_name(path: &Path) -> Option<(String, ReadMate, bool)> {
    let file_name = path.file_name()?.to_string_lossy();
    let lower = file_name.to_lowercase();
    let compressed = lower.ends_with(".gz");
    let stem = strip_fastq_extensions(&file_name)?;
    let stem_lower = stem.to_lowercase();

    let patterns = [
        ("_r1_", ReadMate::R1),
        ("_r2_", ReadMate::R2),
        ("_r1", ReadMate::R1),
        ("_r2", ReadMate::R2),
        (".r1", ReadMate::R1),
        (".r2", ReadMate::R2),
        ("-r1", ReadMate::R1),
        ("-r2", ReadMate::R2),
        ("_1", ReadMate::R1),
        ("_2", ReadMate::R2),
        (".1", ReadMate::R1),
        (".2", ReadMate::R2),
        ("-1", ReadMate::R1),
        ("-2", ReadMate::R2),
    ];

    for (pattern, mate) in patterns {
        if stem_lower.ends_with(pattern) {
            let sample_key = stem[..stem.len() - pattern.len()]
                .trim_matches(['_', '-', '.'])
                .to_string();
            if !sample_key.is_empty() {
                return Some((sample_key, mate, compressed));
            }
        }
    }

    None
}

fn strip_fastq_extensions(file_name: &str) -> Option<String> {
    let lower = file_name.to_lowercase();
    for suffix in [".fastq.gz", ".fq.gz", ".fastq", ".fq"] {
        if lower.ends_with(suffix) {
            return Some(file_name[..file_name.len() - suffix.len()].to_string());
        }
    }
    None
}

fn merge_mate(
    mate: ReadMate,
    inputs: &[(&'static str, &FastqFile)],
    output_path: &Path,
    validate_fastq: bool,
) -> Result<Vec<MergeStats>> {
    let output = File::create(output_path)
        .with_context(|| format!("failed to create {}", output_path.display()))?;
    let mut writer = BufWriter::new(output);
    let mut stats = Vec::new();
    let all_inputs_gzipped = inputs.iter().all(|(_, fastq)| fastq.compressed);

    for (source, fastq) in inputs {
        if fastq.mate != mate {
            bail!(
                "internal mate mismatch for {}: expected {:?}, found {:?}",
                fastq.path.display(),
                mate,
                fastq.mate
            );
        }
        let fastq_stats = if all_inputs_gzipped {
            if validate_fastq {
                let stats = count_fastq_records(fastq)
                    .with_context(|| format!("failed while validating {}", fastq.path.display()))?;
                copy_raw_file_to_writer(fastq, &mut writer)
                    .with_context(|| format!("failed while merging {}", fastq.path.display()))?;
                stats
            } else {
                copy_raw_file_to_writer(fastq, &mut writer)
                    .with_context(|| format!("failed while merging {}", fastq.path.display()))?;
                (None, None)
            }
        } else {
            copy_fastq_to_gzip_writer(fastq, &mut writer, validate_fastq)
                .with_context(|| format!("failed while merging {}", fastq.path.display()))?
        };
        stats.push(MergeStats {
            source,
            mate,
            input_path: fastq.path.clone(),
            input_bytes: fastq.bytes,
            output_path: output_path.to_path_buf(),
            fastq_lines: fastq_stats.0,
            fastq_records: fastq_stats.1,
        });
    }

    writer
        .flush()
        .with_context(|| format!("failed to finish output {}", output_path.display()))?;
    Ok(stats)
}

fn copy_fastq_to_gzip_writer<W: Write>(
    fastq: &FastqFile,
    writer: &mut W,
    validate_fastq: bool,
) -> Result<(Option<u64>, Option<u64>)> {
    let mut gz_writer = GzEncoder::new(writer, Compression::default());
    let stats = copy_fastq_to_writer(fastq, &mut gz_writer, validate_fastq)?;
    gz_writer.finish()?;
    Ok(stats)
}

fn copy_fastq_to_writer<W: Write>(
    fastq: &FastqFile,
    writer: &mut W,
    validate_fastq: bool,
) -> Result<(Option<u64>, Option<u64>)> {
    let input = File::open(&fastq.path)
        .with_context(|| format!("failed to open {}", fastq.path.display()))?;
    let reader: Box<dyn Read> = if fastq.compressed {
        Box::new(MultiGzDecoder::new(input))
    } else {
        Box::new(input)
    };
    let mut reader = BufReader::new(reader);
    let mut buffer = [0_u8; 1024 * 1024];
    let mut line_count = 0_u64;
    let mut last_byte = None;

    loop {
        let read = reader.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        if validate_fastq {
            line_count += bytecount_newlines(&buffer[..read]);
            last_byte = Some(buffer[read - 1]);
        }
        writer.write_all(&buffer[..read])?;
    }

    if validate_fastq {
        if last_byte != Some(b'\n') {
            line_count += 1;
            writer.write_all(b"\n")?;
        }
        if line_count % 4 != 0 {
            bail!(
                "{} has {} FASTQ lines, which is not divisible by 4",
                fastq.path.display(),
                line_count
            );
        }
        Ok((Some(line_count), Some(line_count / 4)))
    } else {
        Ok((None, None))
    }
}

fn copy_raw_file_to_writer<W: Write>(fastq: &FastqFile, writer: &mut W) -> Result<()> {
    let input = File::open(&fastq.path)
        .with_context(|| format!("failed to open {}", fastq.path.display()))?;
    let mut reader = BufReader::new(input);
    io::copy(&mut reader, writer)?;
    Ok(())
}

fn count_fastq_records(fastq: &FastqFile) -> Result<(Option<u64>, Option<u64>)> {
    let mut sink = io::sink();
    copy_fastq_to_writer(fastq, &mut sink, true)
}

fn bytecount_newlines(bytes: &[u8]) -> u64 {
    bytes.iter().filter(|byte| **byte == b'\n').count() as u64
}

fn write_manifest(path: &Path, stats: &[MergeStats]) -> Result<()> {
    let file =
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "source\tmate\tinput_path\tinput_bytes\tfastq_lines\tfastq_records\toutput_path"
    )?;
    for stat in stats {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            stat.source,
            stat.mate.suffix(),
            stat.input_path.display(),
            stat.input_bytes,
            stat.fastq_lines
                .map(|value| value.to_string())
                .unwrap_or_else(|| "NA".to_string()),
            stat.fastq_records
                .map(|value| value.to_string())
                .unwrap_or_else(|| "NA".to_string()),
            stat.output_path.display()
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use tempfile::TempDir;

    #[test]
    fn parses_common_fastq_names() {
        let cases = [
            ("sample_R1.fastq.gz", "sample", ReadMate::R1, true),
            ("sample_R2.fq.gz", "sample", ReadMate::R2, true),
            ("ChaXiaoSu_1.fq.gz", "ChaXiaoSu", ReadMate::R1, true),
            ("ChaXiaoSu_2.fq.gz", "ChaXiaoSu", ReadMate::R2, true),
            ("abc-1.fastq", "abc", ReadMate::R1, false),
        ];
        for (name, sample, mate, compressed) in cases {
            let parsed = parse_fastq_name(Path::new(name)).unwrap();
            assert_eq!(parsed, (sample.to_string(), mate, compressed));
        }
    }

    #[test]
    fn merges_gzipped_pairs() -> Result<()> {
        let tmp = TempDir::new()?;
        let illumina = tmp.path().join("illumina");
        let bgi = tmp.path().join("bgi");
        let out = tmp.path().join("out");
        fs::create_dir_all(&illumina)?;
        fs::create_dir_all(&bgi)?;
        write_gz_fastq(
            &illumina.join("sample_R1.fastq.gz"),
            b"@i/1\nACGT\n+\nIIII\n",
        )?;
        write_gz_fastq(
            &illumina.join("sample_R2.fastq.gz"),
            b"@i/2\nTGCA\n+\nIIII\n",
        )?;
        write_gz_fastq(&bgi.join("sample_1.fq.gz"), b"@b/1\nAAAA\n+\nIIII\n")?;
        write_gz_fastq(&bgi.join("sample_2.fq.gz"), b"@b/2\nCCCC\n+\nIIII\n")?;

        run(Cli {
            illumina,
            bgi,
            out: out.clone(),
            sample: Some("sample".to_string()),
            illumina_sample: None,
            bgi_sample: None,
            output_prefix: Some("merged".to_string()),
            dry_run: false,
            force: false,
            no_validate_fastq: false,
        })?;

        assert!(out.join("merged_R1.fastq.gz").exists());
        assert!(out.join("merged_R2.fastq.gz").exists());
        assert!(out.join("merged_merge_manifest.tsv").exists());
        Ok(())
    }

    fn write_gz_fastq(path: &Path, content: &[u8]) -> Result<()> {
        let file = File::create(path)?;
        let mut writer = GzEncoder::new(file, Compression::default());
        writer.write_all(content)?;
        writer.finish()?;
        Ok(())
    }
}
