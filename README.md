# SMC++ bootstrap

A Rust command-line workflow for chromosome and fixed-length segment bootstraps. It starts from prepared SMC++ files and produces original and bootstrap fits, per-fit PDF plots, and summary SVGs and TSVs.

## Download

- [Linux x86-64 executable archive](downloads/smcpp-bootstrap-0.1.0-linux-x86_64.tar.gz) and [SHA-256 checksum](downloads/smcpp-bootstrap-0.1.0-linux-x86_64.tar.gz.sha256). Extract the archive with `tar -xzf smcpp-bootstrap-0.1.0-linux-x86_64.tar.gz`. The executable requires glibc 2.28 or newer and runs without a Rust installation.
- You need an available SMC++ executable and, for compressed inputs in segment mode, `gzip`. SMC++ may be called through an executable container wrapper.
- To build from source, run `cargo build --release`. The Rust wrapper has no crates.io dependencies.

## Prepare the input manifest

Use one tab-separated row per contig and track. Paths are relative to the manifest or absolute. Population names in the manifest must match their SMC++ metadata. This example has two marginal tracks and both orientations of the joint track.

```tsv
contig	track	path
chr1	A	smc/chr1.A.smc.gz
chr1	B	smc/chr1.B.smc.gz
chr1	A:B	smc/chr1.A_B.smc.gz
chr1	B:A	smc/chr1.B_A.smc.gz
chr2	A	smc/chr2.A.smc.gz
chr2	B	smc/chr2.B.smc.gz
chr2	A:B	smc/chr2.A_B.smc.gz
chr2	B:A	smc/chr2.B_A.smc.gz
```

Generate the tracks with [`smc++ vcf2smc`](https://github.com/popgenmethods/smcpp#vcf2smc), using the same reference contig coordinates, length, and compatible callability masks for all tracks on each contig. Segment mode treats the first SMC span as starting at coordinate zero and checks equal total spans within each contig. Prepare zero-origin tracks with matched contig extents before running segment mode.

## Run

```bash
./smcpp-bootstrap -chr --manifest inputs.tsv --out chr-run \
  --mu 1.25e-8 --generation-time 2 --pair A:B --replicates 100 --seed 42 --cores 8

./smcpp-bootstrap -seg --manifest inputs.tsv --out seg-run --block-bp 5000000 \
  --mu 1.25e-8 --generation-time 2 --pair A:B --replicates 100 --seed 42 --cores 8
```

Use a new, unused output directory for each run. Supply `--smcpp /path/to/smc++` if SMC++ is outside `PATH`. Repeat `--pair` for additional pairs or omit it for population-size inference alone. Pass in each token of any additional estimator options separately. For example, `--estimate-arg --timepoints --estimate-arg 100 --estimate-arg 50000` pins the estimate time range. Run `./smcpp-bootstrap --help` for the full option list.

- **`-chr`** draws as many whole contigs as there are original contigs, uniformly and with replacement. Total physical length can vary between replicates.
- **`-seg`** divides the span-encoded tracks into fixed-length blocks and resamples the full blocks uniformly with replacement. Each chromosome's terminal remainder is included once per replicate, so total physical length is constant. Chromosomes shorter than the block length are included unchanged. The segment inventory records remaining bases per contig. Each draw is a separate SMC++ input, which avoids a false adjacency between blocks.

Each replicate shares one set of draw coordinates across the required population and joint-frequency tracks. The workflow refits the marginal models within the replicate and passes them to `smc++ split`. Repeated draws are passed as separate input filenames. The original fit uses the unsplit original contigs in both modes.

## Outputs

- `original/` and `boot-0001/` onward contain SMC++ models, PDFs, curve CSVs, logs, and the exact draw list. Paths are indexed by the alphabetically sorted marginal population IDs and the requested pair order. The summary tables identify populations and pairs by name.
- `summary/ne.tsv` and the population SVGs report pointwise 2.5%, median, and 97.5% bootstrap values on the common positive time range. Interpolation uses log time and linear effective population size.
- `summary/split-replicates.tsv`, `summary/split.tsv`, and `summary/split.svg` give the replicate split estimates and percentile intervals in years. The workflow converts coalescent units using the model's `2 × N0` scale and the supplied generation time.

The workflow stops on a failed fit and preserves the log and available files for diagnosis. Segment mode temporarily stores uncompressed blocks. SMC++ may filter short or uninformative inputs before fitting, including short terminal remainders. Use a block size that retains meaningful linkage, and compare results across block sizes and against whole-contig resampling for a new dataset. Percentile bands are pointwise and depend on the demographic model, masking, and bootstrap design.

## Tests

```bash
cargo test
python tests/smoke.py "$PWD/target/release/smcpp-bootstrap" smc++ test-output
```

The smoke test uses the SMC++ Python environment with `pysam`. It generates three synthetic contigs, converts both marginal and both joint tracks using real SMC++, and exercises each bootstrap mode through fitting, split estimation, plots and summaries. Two replicates are sufficient for the smoke test. Use a larger number to estimate interval tails in a real analysis.
