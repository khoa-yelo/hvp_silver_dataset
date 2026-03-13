"""
Downsample FASTQs so all technologies within a sample match the
lowest-depth technology (by total bp).

Manifest TSV:
    sample	tech	fastq_path
    sample01	PacBio	/data/sample01_pacbio.fastq.gz
    sample01	Illumina-150	/data/sample01_ilm_R1.fastq.gz
    sample01	Illumina-150	/data/sample01_ilm_R2.fastq.gz
    sample01	Ultima	/data/sample01_ultima.fastq.gz
    sample01	G800	/data/sample01_g800.fastq.gz

Optional depths TSV (-d) to skip scanning:
    fastq_path	total_bp	num_reads
    /data/sample01_pacbio.fastq.gz	5000000	500

Usage:
    python downsample.py manifest.tsv -o downsampled/
    python downsample.py manifest.tsv -d depths.tsv -o downsampled/
"""

import argparse, os, subprocess, sys
import pandas as pd
from pathlib import Path


def scan(fq):
    """total_bp and num_reads via seqtk comp."""
    cmd = f"seqtk comp '{fq}' | awk '{{s+=$2; n++}} END {{print s, n}}'"
    out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
    bp, nr = out.stdout.strip().split()
    return int(bp), int(nr)


def subsample(inpath, outpath, nreads, seed):
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    cmd = f"seqtk sample -s{seed} '{inpath}' {nreads} | gzip -1 > '{outpath}'"
    subprocess.run(cmd, shell=True, check=True)


def copy_fq(inpath, outpath):
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    if inpath.endswith(".gz"):
        subprocess.run(f"cp '{inpath}' '{outpath}'", shell=True, check=True)
    else:
        subprocess.run(f"gzip -c '{inpath}' > '{outpath}'", shell=True, check=True)


def outname(fq):
    name = Path(fq).name
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(ext):
            return name[:-len(ext)] + ".subsampled.fastq.gz"
    return name + ".subsampled.fastq.gz"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", help="TSV: sample, tech, fastq_path")
    ap.add_argument("-d", "--depths", help="TSV: fastq_path, total_bp, num_reads")
    ap.add_argument("-o", "--outdir", default="downsampled")
    ap.add_argument("-s", "--seed", type=int, default=42)
    args = ap.parse_args()

    # --- load manifest ---
    df = pd.read_csv(args.manifest, sep="\t")
    for col in ("sample", "tech", "fastq_path"):
        df[col] = df[col].str.strip()

    # --- get per-file depths ---
    if args.depths:
        depths = pd.read_csv(args.depths, sep="\t")
        depths["fastq_path"] = depths["fastq_path"].str.strip()
        df = df.merge(depths[["fastq_path", "total_bp", "num_reads"]], on="fastq_path", how="left")
        missing = df[df["total_bp"].isna()]
        if len(missing):
            sys.exit(f"ERROR: missing depths for:\n{missing['fastq_path'].tolist()}")
        print(f"Loaded depths for {len(df)} files", file=sys.stderr)
    else:
        print("Scanning FASTQs ...", file=sys.stderr)
        stats = []
        for fq in df["fastq_path"]:
            print(f"  {Path(fq).name}", end=" ... ", flush=True, file=sys.stderr)
            bp, nr = scan(fq)
            print(f"{bp:,} bp, {nr:,} reads", file=sys.stderr)
            stats.append((bp, nr))
        df[["total_bp", "num_reads"]] = stats

    # --- compute tech-level totals and min bp per sample ---
    tech_totals = df.groupby(["sample", "tech"])["total_bp"].transform("sum")
    min_bp = tech_totals.groupby(df["sample"]).transform("min")
    df["tech_total_bp"] = tech_totals
    df["target_bp"] = min_bp
    df["frac"] = (min_bp / tech_totals).clip(upper=1.0)
    df["target_reads"] = (df["num_reads"] * df["frac"]).round().astype(int).clip(lower=1)

    # --- print summary per sample ---
    summary = df.groupby(["sample", "tech"]).agg(
        tech_bp=("tech_total_bp", "first"),
        target=("target_bp", "first"),
        frac=("frac", "first"),
        n_files=("fastq_path", "count"),
    ).reset_index()

    for sample, grp in summary.groupby("sample"):
        print(f"\n=== {sample} (target: {grp['target'].iloc[0]:,} bp) ===", file=sys.stderr)
        for _, r in grp.iterrows():
            tag = " <-- min" if r["frac"] >= 0.9999 else f"  frac={r['frac']:.4f}"
            print(f"  {r['tech']:20s} {r['tech_bp']:>12,} bp  ({r['n_files']} file(s)){tag}", file=sys.stderr)

    # --- subsample ---
    for _, row in df.iterrows():
        out = os.path.join(args.outdir, row["sample"], row["tech"], outname(row["fastq_path"]))
        if row["frac"] >= 0.9999:
            copy_fq(row["fastq_path"], out)
        else:
            subsample(row["fastq_path"], out, row["target_reads"], args.seed)

    print(f"\nDone -> {args.outdir}/", file=sys.stderr)


if __name__ == "__main__":
    main()
