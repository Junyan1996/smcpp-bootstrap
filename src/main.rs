mod segments;
mod summary;

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Tracks = BTreeMap<String, PathBuf>;

const HELP: &str = "smcpp-bootstrap (-chr | -seg) --manifest INPUTS.tsv --out DIR --mu RATE
  [--pair POP1:POP2 ...]

Options:
  --smcpp PATH          SMC++ executable or executable wrapper [smc++]
  --generation-time N   Years per generation [1]
  --replicates N        Number of bootstrap replicates [100]
  --seed N              Deterministic seed [1]
  --block-bp N          Segment length in bases, -seg only [5000000]
  --cores N             Threads per SMC++ fit [1]
  --estimate-arg ARG    Additional estimate argument, repeat for each token
  --split-arg ARG       Additional split argument, repeat for each token
  --help                Show usage
";

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Chromosome,
    Segment,
}

struct Options {
    mode: Mode,
    manifest: PathBuf,
    out: PathBuf,
    smcpp: String,
    mu: f64,
    generation: f64,
    replicates: usize,
    seed: u64,
    block: u64,
    cores: usize,
    pairs: Vec<(String, String)>,
    estimate_args: Vec<String>,
    split_args: Vec<String>,
}

fn identifier(id: &str) -> bool {
    !id.is_empty()
        && id != "."
        && id != ".."
        && id
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"._-".contains(&c))
}

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

impl Options {
    fn parse(mode: &str, mut args: impl Iterator<Item = String>) -> Result<Self> {
        let mode = match mode {
            "-chr" | "--chr" => Mode::Chromosome,
            "-seg" | "--seg" => Mode::Segment,
            _ => return Err("choose -chr or -seg as the first argument".into()),
        };
        let mut options = Self {
            mode,
            manifest: PathBuf::new(),
            out: PathBuf::new(),
            smcpp: "smc++".into(),
            mu: 0.0,
            generation: 1.0,
            replicates: 100,
            seed: 1,
            block: 5_000_000,
            cores: 1,
            pairs: Vec::new(),
            estimate_args: Vec::new(),
            split_args: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        while let Some(flag) = args.next() {
            if !matches!(flag.as_str(), "--pair" | "--estimate-arg" | "--split-arg")
                && !seen.insert(flag.clone())
            {
                return Err(format!("repeated option {flag}").into());
            }
            let value = args
                .next()
                .ok_or_else(|| format!("{flag} requires a value"))?;
            match flag.as_str() {
                "--manifest" => options.manifest = value.into(),
                "--out" => options.out = value.into(),
                "--smcpp" => options.smcpp = value,
                "--mu" => options.mu = value.parse()?,
                "--generation-time" => options.generation = value.parse()?,
                "--replicates" => options.replicates = value.parse()?,
                "--seed" => options.seed = value.parse()?,
                "--block-bp" => options.block = value.parse()?,
                "--cores" => options.cores = value.parse()?,
                "--estimate-arg" => options.estimate_args.push(value),
                "--split-arg" => options.split_args.push(value),
                "--pair" => {
                    let (a, b) = value.split_once(':').ok_or("--pair requires POP1:POP2")?;
                    if !identifier(a) || !identifier(b) || a == b {
                        return Err(format!("invalid population pair {value}").into());
                    }
                    let unordered = |a: &str, b: &str| {
                        if a < b {
                            format!("{a}:{b}")
                        } else {
                            format!("{b}:{a}")
                        }
                    };
                    if options
                        .pairs
                        .iter()
                        .any(|(x, y)| unordered(x, y) == unordered(a, b))
                    {
                        return Err(format!("duplicate population pair {value}").into());
                    }
                    options.pairs.push((a.into(), b.into()));
                }
                _ => return Err(format!("unknown option {flag}").into()),
            }
        }
        if options.manifest.as_os_str().is_empty()
            || options.out.as_os_str().is_empty()
            || !positive(options.mu)
            || !positive(options.generation)
            || options.replicates < 2
            || options.block == 0
            || options.cores == 0
        {
            return Err("provide --manifest, --out, positive --mu and parameters, and at least two replicates".into());
        }
        if options.mode == Mode::Chromosome && seen.contains("--block-bp") {
            return Err("--block-bp requires -seg".into());
        }
        Ok(options)
    }
}

fn read_manifest(path: &Path) -> Result<BTreeMap<String, Tracks>> {
    let path = fs::canonicalize(path)?;
    let base = path.parent().ok_or("manifest has no parent directory")?;
    let contents = fs::read_to_string(&path)?;
    let mut lines = contents.lines();
    if lines.next() != Some("contig\ttrack\tpath") {
        return Err("manifest header must be contig<TAB>track<TAB>path".into());
    }
    let mut contigs: BTreeMap<String, Tracks> = BTreeMap::new();
    for (index, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 3
            || fields[2].is_empty()
            || !identifier(fields[0])
            || !fields[1].split(':').all(identifier)
            || fields[1].matches(':').count() > 1
        {
            return Err(format!("invalid manifest row {}", index + 2).into());
        }
        let file = fs::canonicalize(base.join(fields[2]))
            .map_err(|e| format!("manifest row {}: {}: {e}", index + 2, fields[2]))?;
        if !file.is_file() {
            return Err(format!("not a file: {}", file.display()).into());
        }
        let tracks = contigs.entry(fields[0].into()).or_default();
        if tracks.insert(fields[1].into(), file).is_some() {
            return Err(format!("duplicate contig/track: {} {}", fields[0], fields[1]).into());
        }
    }
    let first = contigs.values().next().ok_or("manifest has no data rows")?;
    for (chrom, tracks) in &contigs {
        if !tracks.keys().eq(first.keys()) {
            return Err(format!("{chrom}: track set differs from the first contig").into());
        }
    }
    Ok(contigs)
}

struct Random(u64);

impl Random {
    fn index(&mut self, length: usize) -> usize {
        let size = length as u64;
        let threshold = size.wrapping_neg() % size;
        loop {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut value = self.0;
            value = (value ^ (value >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            value = (value ^ (value >> 27)).wrapping_mul(0x94d049bb133111eb);
            value ^= value >> 31;
            if value >= threshold {
                return (value % size) as usize;
            }
        }
    }
}

#[derive(Debug)]
struct Unit {
    chrom: String,
    start: u64,
    end: Option<u64>,
    tracks: Tracks,
}

fn stage(out: &Path, units: &[&Unit]) -> Result<TracksByDraw> {
    let dir = out.join("inputs");
    fs::create_dir(&dir)?;
    let mut draw = File::create(out.join("draw.tsv"))?;
    writeln!(draw, "draw\tcontig\tstart_0\tend_exclusive")?;
    let mut tracks: TracksByDraw = BTreeMap::new();
    for (index, unit) in units.iter().enumerate() {
        let end = unit.end.map(|n| n.to_string()).unwrap_or_default();
        writeln!(draw, "{}\t{}\t{}\t{end}", index + 1, unit.chrom, unit.start)?;
        for (track_index, (track, source)) in unit.tracks.iter().enumerate() {
            let suffix = if source.extension().is_some_and(|x| x == "gz") {
                ".smc.gz"
            } else {
                ".smc"
            };
            let target = dir.join(format!("d{:05}-t{track_index:03}{suffix}", index + 1));
            #[cfg(unix)]
            std::os::unix::fs::symlink(source, &target)?;
            #[cfg(not(unix))]
            if fs::hard_link(source, &target).is_err() {
                fs::copy(source, &target)?;
            }
            tracks.entry(track.clone()).or_default().push(target);
        }
    }
    Ok(tracks)
}

type TracksByDraw = BTreeMap<String, Vec<PathBuf>>;

fn execute(command: &mut Command, logfile: &Path) -> Result<()> {
    let mut log = File::create(logfile)?;
    writeln!(log, "{command:?}")?;
    let status = command
        .env("MPLBACKEND", "Agg")
        .stdout(Stdio::from(log.try_clone()?))
        .stderr(Stdio::from(log))
        .status()
        .map_err(|e| format!("cannot start SMC++: {e}; see {}", logfile.display()))?;
    if !status.success() {
        return Err(format!("SMC++ exited {status}; see {}", logfile.display()).into());
    }
    Ok(())
}

fn fit(options: &Options, dir: &Path, units: &[&Unit], pops: &[String]) -> Result<()> {
    fs::create_dir(dir)?;
    let input = stage(dir, units)?;
    for subdir in ["estimate", "split", "plot", "log"] {
        fs::create_dir(dir.join(subdir))?;
    }
    let mut models = BTreeMap::new();
    for (i, pop) in pops.iter().enumerate() {
        let key = format!("population-{:02}", i + 1);
        let model_dir = dir.join("estimate").join(&key);
        execute(
            Command::new(&options.smcpp)
                .args(["estimate", "--cores"])
                .arg(options.cores.to_string())
                .args(&options.estimate_args)
                .arg("-o")
                .arg(&model_dir)
                .arg(options.mu.to_string())
                .args(&input[pop]),
            &dir.join("log").join(format!("{key}.estimate.log")),
        )?;
        let model = model_dir.join("model.final.json");
        plot(options, dir, &key, &model)?;
        models.insert(pop, model);
    }
    for (i, (a, b)) in options.pairs.iter().enumerate() {
        let key = format!("pair-{:02}", i + 1);
        let model_dir = dir.join("split").join(&key);
        execute(
            Command::new(&options.smcpp)
                .args(["split", "--cores"])
                .arg(options.cores.to_string())
                .args(&options.split_args)
                .arg("-o")
                .arg(&model_dir)
                .arg(&models[a])
                .arg(&models[b])
                .args(&input[a])
                .args(&input[b])
                .args(&input[&format!("{a}:{b}")])
                .args(&input[&format!("{b}:{a}")]),
            &dir.join("log").join(format!("{key}.split.log")),
        )?;
        plot(options, dir, &key, &model_dir.join("model.final.json"))?;
    }
    fs::remove_dir_all(dir.join("inputs"))?;
    Ok(())
}

fn plot(options: &Options, dir: &Path, key: &str, model: &Path) -> Result<()> {
    if !model.is_file() {
        return Err(format!("missing SMC++ model: {}", model.display()).into());
    }
    execute(
        Command::new(&options.smcpp)
            .args(["plot", "-c", "-g"])
            .arg(options.generation.to_string())
            .arg(dir.join("plot").join(format!("{key}.pdf")))
            .arg(model),
        &dir.join("log").join(format!("{key}.plot.log")),
    )
}

fn run(mut options: Options) -> Result<()> {
    let contigs = read_manifest(&options.manifest)?;
    let tracks = contigs.values().next().unwrap();
    let populations: Vec<_> = tracks
        .keys()
        .filter(|p| !p.contains(':'))
        .cloned()
        .collect();
    if populations.is_empty() {
        return Err("manifest needs at least one marginal population track".into());
    }
    for (a, b) in &options.pairs {
        for key in [a.clone(), b.clone(), format!("{a}:{b}"), format!("{b}:{a}")] {
            if !tracks.contains_key(&key) {
                return Err(format!("missing track {key} for pair {a}:{b}").into());
            }
        }
    }
    let needed: BTreeSet<_> = populations
        .iter()
        .cloned()
        .chain(
            options
                .pairs
                .iter()
                .flat_map(|(a, b)| [format!("{a}:{b}"), format!("{b}:{a}")]),
        )
        .collect();
    let whole: Vec<_> = contigs
        .into_iter()
        .map(|(chrom, mut tracks)| {
            tracks.retain(|key, _| needed.contains(key));
            Unit {
                chrom,
                start: 0,
                end: None,
                tracks,
            }
        })
        .collect();
    if options.mode == Mode::Chromosome && whole.len() < 2 {
        return Err("chromosome bootstrap needs at least two contigs".into());
    }
    fs::create_dir(&options.out).map_err(|e| {
        format!(
            "cannot create a new output directory {}: {e}",
            options.out.display()
        )
    })?;
    options.out = fs::canonicalize(&options.out)?;
    let mut settings = File::create(options.out.join("run.txt"))?;
    writeln!(
        settings,
        "version={}\nargv={:?}",
        env!("CARGO_PKG_VERSION"),
        env::args_os().collect::<Vec<_>>()
    )?;
    let (pool, fixed) = if options.mode == Mode::Segment {
        segments::build(&whole, &options.out, options.block)?
    } else {
        (Vec::new(), Vec::new())
    };
    let units = if options.mode == Mode::Segment {
        &pool
    } else {
        &whole
    };
    let mut rng = Random(options.seed);
    eprintln!("Fitting the unresampled data");
    fit(
        &options,
        &options.out.join("original"),
        &whole.iter().collect::<Vec<_>>(),
        &populations,
    )?;
    for rep in 1..=options.replicates {
        eprintln!("Fitting bootstrap replicate {rep}/{}", options.replicates);
        let sample: Vec<_> = (0..units.len())
            .map(|_| &units[rng.index(units.len())])
            .chain(fixed.iter())
            .collect();
        fit(
            &options,
            &options.out.join(format!("boot-{rep:04}")),
            &sample,
            &populations,
        )?;
    }
    summary::write(&options, &populations)?;
    if options.mode == Mode::Segment {
        fs::remove_dir_all(options.out.join("segments"))?;
    }
    eprintln!("Results: {}", options.out.join("summary").display());
    Ok(())
}

fn main() {
    let mut args = env::args().skip(1);
    let first = args.next();
    if first.as_deref() == Some("--version") {
        println!("smcpp-bootstrap {}", env!("CARGO_PKG_VERSION"));
        return;
    }
    if first
        .as_deref()
        .map_or(true, |arg| arg == "--help" || arg == "-h")
    {
        print!("{HELP}");
        return;
    }
    if let Err(error) = Options::parse(&first.unwrap(), args).and_then(run) {
        let _ = writeln!(io::stderr(), "smcpp-bootstrap: {error}");
        std::process::exit(1);
    }
}
