"""Run real SMC++ on synthetic VCFs. Use the Python bundled with SMC++."""
import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import xml.etree.ElementTree as ET

import pysam

CONTIG_BP = 470_000
BLOCK_BP = 120_000


def convert(smcpp, base):
    rng = random.Random(81412)
    samples = ["a1", "a2", "a3", "b1", "b2", "b3"]
    manifest = []
    populations = ("A:a1,a2,a3", "B:b1,b2,b3")
    for chrom in ("1", "2", "3"):
        vcf = base / ("chr" + chrom + ".vcf")
        with vcf.open("w") as output:
            output.write("##fileformat=VCFv4.2\n")
            output.write(f"##contig=<ID={chrom},length={CONTIG_BP}>\n")
            output.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            output.write("\t".join(samples) + "\n")
            for position in sorted(rng.sample(range(2, CONTIG_BP), 310)) + [CONTIG_BP]:
                p = rng.choice([0.12, 0.25, 0.45])
                q = p if rng.random() < 0.45 else rng.choice([0.12, 0.25, 0.65])
                gt = []
                for f in [p] * 3 + [q] * 3:
                    alleles = [str(int(rng.random() < f)) for _ in range(2)]
                    gt.append("/".join(alleles))
                if all(x == "0/0" for x in gt) or all(x == "1/1" for x in gt):
                    gt[0] = "0/1"
                    gt[3] = "0/1"
                output.write(f"{chrom}\t{position}\t.\tA\tC\t60\tPASS\t.\tGT\t")
                output.write("\t".join(gt) + "\n")
        vcfgz = str(vcf) + ".gz"
        pysam.tabix_compress(str(vcf), vcfgz, force=True)
        pysam.tabix_index(vcfgz, preset="vcf", force=True)
        for track, args in zip(
            ("A", "B", "A:B", "B:A"),
            [(populations[0],), (populations[1],), populations, populations[::-1]],
        ):
            name = f"chr{chrom}-{track.replace(':', '_')}.smc.gz"
            subprocess.run([smcpp, "vcf2smc", vcfgz, str(base / name), chrom, *args], check=True)
            manifest.append((chrom, track, name))
    path = base / "inputs.tsv"
    with path.open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(("contig", "track", "path"))
        writer.writerows(manifest)
    return path


def verify(out, mode):
    summary = out / "summary"
    for name in ["population-01", "population-02", "split"]:
        assert ET.parse(summary / (name + ".svg")).getroot().tag.endswith("svg")
    for fit in ("original", "boot-0001", "boot-0002"):
        for name in ("population-01", "population-02", "pair-01"):
            pdf = out / fit / "plot" / (name + ".pdf")
            with pdf.open("rb") as stream:
                assert stream.read(5) == b"%PDF-", pdf
    for table, count in [("ne.tsv", 240), ("split.tsv", 1), ("split-replicates.tsv", 2)]:
        with (summary / table).open() as source:
            assert len(list(csv.DictReader(source, delimiter="\t"))) == count, table
    seen_duplicate = False
    for replicate in ("boot-0001", "boot-0002"):
        with (out / replicate / "draw.tsv").open() as source:
            draws = list(csv.DictReader(source, delimiter="\t"))
        keys = [(r["contig"], r["start_0"], r["end_exclusive"]) for r in draws]
        seen_duplicate |= len(set(keys)) < len(keys)
        if mode == "-seg":
            assert sum(int(end) - int(start) for _, start, end in keys) == 3 * CONTIG_BP
            assert all(int(end) - int(start) in (BLOCK_BP, CONTIG_BP % BLOCK_BP)
                       for _, start, end in keys)
        else:
            assert len(keys) == 3
    assert seen_duplicate, "seed should exercise sampling with replacement"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary")
    parser.add_argument("smcpp")
    parser.add_argument("output", type=Path)
    parser.add_argument("--reuse-inputs", action="store_true")
    args = parser.parse_args()
    os.environ["MPLBACKEND"] = "Agg"
    base = args.output.resolve()
    base.mkdir(exist_ok=True)
    manifest = base / "inputs.tsv" if args.reuse_inputs else convert(args.smcpp, base)
    for mode in ("-chr", "-seg"):
        out = base / mode[1:]
        command = [args.binary, mode, "--manifest", str(manifest), "--out", str(out),
                   "--mu", "1.25e-8", "--generation-time", "2", "--pair", "A:B",
                   "--replicates", "2", "--seed", "1", "--smcpp", args.smcpp,
                   "--estimate-arg", "--em-iterations", "--estimate-arg", "1",
                   "--estimate-arg", "--knots", "--estimate-arg", "4",
                   "--estimate-arg", "--timepoints", "--estimate-arg", "100",
                   "--estimate-arg", "30000"]
        if mode == "-seg":
            command.extend(["--block-bp", str(BLOCK_BP)])
        subprocess.run(command, check=True)
        verify(out, mode)
        print(f"PASS {mode}: estimate, split, PDFs, TSVs and SVG summaries", flush=True)


if __name__ == "__main__":
    main()
