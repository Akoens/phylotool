#!/usr/bin/env python3
"""Time phylotool's stages and score its alignment and tree against a simulated truth.

For each grid point: simulate into benchmark/work/<taxa>_<length>_<seed>/, time msa, distance,
tree and run, then compute the SP score of the alignment and the RF distance of the tree.
MAFFT and IQ-TREE are compared when they are on PATH; their cells stay empty otherwise.
Every FASTA file in data/ gets one extra row: timings and tool comparisons, no truth. A protein
file is compared with IQ-TREE under the Poisson model, a DNA file under Jukes-Cantor, so both tools
use the same model as phylotool. --grid none runs only the files in data/.

--balibase RV11,RV12,... (or all) adds one row per BAliBASE 3.0 reference set (Thompson et al.,
2005): phylotool msa and MAFFT on the unaligned sequences, both scored with the SP score against the
curated reference alignment. Run benchmark/fetch_balibase.py first. The simulated grid has a known
truth; BAliBASE and data/ are real data, to see what phylotool does with it and to find holes.

Usage: python3 benchmark/bench.py --phylotool PATH --grid small|full|none [--balibase all] --out FILE.csv
"""
import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys
import time

import rf
import simulate
import sp_score

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
BALIBASE_DIR = os.path.join(HERE, "work", "balibase", "bb3_release")
BALIBASE_REFS = ["RV11", "RV12", "RV20", "RV30", "RV40", "RV50"]
COLUMNS = ["dataset", "taxa", "length", "seed", "status", "t_msa", "t_distance", "t_tree", "t_run",
           "sp_phylotool", "rf_phylotool", "t_mafft", "sp_mafft", "t_iqtree", "rf_iqtree",
           "rf_phylotool_vs_iqtree"]

GRIDS = {
    "none": [],
    "small": [(taxa, length, 1) for taxa in (5, 10) for length in (200, 500)],
    "none": [],
    "full": [(taxa, length, seed) for taxa in (10, 20, 40, 80) for length in (500, 1000, 2000)
             for seed in (1, 2, 3)] + [(100, 5000, 1)],
}


def is_protein(seqs):
    """phylotool's detection rule: protein when any sequence holds a letter that is never DNA."""
    return any(set(s.upper()) & set("EFILPQ") for s in seqs.values())


def timed(cmd, stdout=None):
    """Runs cmd; returns (exit code, seconds)."""
    start = time.perf_counter()
    code = subprocess.run(cmd, stdout=stdout, stderr=subprocess.DEVNULL, check=False).returncode
    return code, time.perf_counter() - start


def read_tree(path):
    with open(path) as f:
        return rf.parse_newick(f.read())


def iqtree_binary():
    return next((b for b in ("iqtree2", "iqtree3", "iqtree") if shutil.which(b)), None)


def bench(phylotool, seqs, work, row, truth_aln=None, truth_tree=None):
    """Fills row for one dataset. Files go to work; the truth arguments are paths or None."""
    aln, phy, nwk = (os.path.join(work, n) for n in ("phylotool.aln.fasta", "phylotool.phy", "phylotool.nwk"))
    stages = [("msa", [phylotool, "msa", seqs, "-o", aln]),
              ("distance", [phylotool, "distance", aln, "-o", phy]),
              ("tree", [phylotool, "tree", phy, "-o", nwk]),
              ("run", [phylotool, "run", seqs, "-o", os.path.join(work, "phylotool.run.nwk")])]
    row["status"] = "ok"
    for stage, cmd in stages:
        code, seconds = timed(cmd)
        if code != 0:
            # exit code 1 is bad input data: here, distances the model cannot correct (saturated)
            row["status"] = "saturated" if code == 1 else "error"
            break
        row["t_" + stage] = f"{seconds:.3f}"

    if os.path.exists(aln) and row.get("t_msa") and truth_aln:
        row["sp_phylotool"] = f"{sp_score.sp_score(sp_score.read_fasta(truth_aln), sp_score.read_fasta(aln)):.4f}"
    has_tree = row["status"] == "ok"
    if has_tree and truth_tree:
        row["rf_phylotool"] = rf.rf(read_tree(truth_tree), read_tree(nwk))[0]

    if shutil.which("mafft"):
        mafft_aln = os.path.join(work, "mafft.aln.fasta")
        with open(mafft_aln, "w") as out:
            code, seconds = timed(["mafft", "--auto", "--quiet", seqs], stdout=out)
        if code == 0:
            row["t_mafft"] = f"{seconds:.3f}"
            if truth_aln:
                row["sp_mafft"] = f"{sp_score.sp_score(sp_score.read_fasta(truth_aln), sp_score.read_fasta(mafft_aln)):.4f}"

    iqtree = iqtree_binary()
    if iqtree and row.get("t_msa"):
        prefix = os.path.join(work, "iq")
        model = ["-m", "Poisson", "-st", "AA"] if is_protein(sp_score.read_fasta(seqs)) else ["-m", "JC"]
        code, seconds = timed([iqtree, "-s", aln, *model, "-nt", "1", "-redo", "-quiet", "-pre", prefix],
                              stdout=subprocess.DEVNULL)
        if code == 0:
            row["t_iqtree"] = f"{seconds:.3f}"
            iq = read_tree(prefix + ".treefile")
            if truth_tree:
                row["rf_iqtree"] = rf.rf(read_tree(truth_tree), iq)[0]
            if has_tree:
                row["rf_phylotool_vs_iqtree"] = rf.rf(read_tree(nwk), iq)[0]
    return row


def balibase_sets(root, refs):
    """(name, tfa, msf) per test. The truncated BBS files where a reference has them, else the
    full-length BB files (RV40 has no BBS files on purpose: it tests terminal extensions)."""
    out = []
    for ref in refs:
        tfas = sorted(glob.glob(os.path.join(root, ref, "BBS*.tfa"))) or sorted(glob.glob(os.path.join(root, ref, "BB*.tfa")))
        for tfa in tfas:
            name = os.path.splitext(os.path.basename(tfa))[0]
            out.append((f"{ref}/{name}", tfa, os.path.splitext(tfa)[0] + ".msf"))
    return out


def bench_balibase(phylotool, name, tfa, msf, work):
    """One row for one BAliBASE set: time and SP score of phylotool msa and of MAFFT."""
    os.makedirs(work, exist_ok=True)
    seqs = sp_score.read_fasta(tfa)
    row = {"dataset": "balibase", "seed": name, "taxa": len(seqs), "length": max(map(len, seqs.values()))}
    reference = sp_score.read_msf(msf)
    aln = os.path.join(work, "phylotool.aln.fasta")
    code, seconds = timed([phylotool, "msa", "--alphabet", "protein", tfa, "-o", aln])
    if code != 0:
        row["status"] = "saturated" if code == 1 else "error"
        return row
    row["status"] = "ok"
    row["t_msa"] = f"{seconds:.3f}"
    row["sp_phylotool"] = f"{sp_score.sp_score(reference, sp_score.read_fasta(aln)):.4f}"
    if shutil.which("mafft"):
        mafft_aln = os.path.join(work, "mafft.aln.fasta")
        with open(mafft_aln, "w") as out:
            code, seconds = timed(["mafft", "--auto", "--quiet", tfa], stdout=out)
        if code == 0:
            row["t_mafft"] = f"{seconds:.3f}"
            row["sp_mafft"] = f"{sp_score.sp_score(reference, sp_score.read_fasta(mafft_aln)):.4f}"
    return row


def main():
    p = argparse.ArgumentParser(description="Time phylotool and score it against a simulated truth.")
    p.add_argument("--phylotool", required=True, help="path to the phylotool start script")
    p.add_argument("--grid", choices=sorted(GRIDS), required=True)
    p.add_argument("--balibase", default="", help="BAliBASE references to run: RV11,RV12,... or all")
    p.add_argument("--out", required=True, help="CSV file to write")
    a = p.parse_args()

    rows = []
    for taxa, length, seed in GRIDS[a.grid]:
        work = os.path.join(HERE, "work", f"{taxa}_{length}_{seed}")
        simulate.simulate(taxa, length, seed, work)
        row = {"dataset": "simulated", "taxa": taxa, "length": length, "seed": seed}
        rows.append(bench(a.phylotool, os.path.join(work, "seqs.fasta"), work, row,
                          os.path.join(work, "true.aln.fasta"), os.path.join(work, "true.nwk")))
        print(f"{taxa} taxa, {length} bases, seed {seed}: {row['status']}", flush=True)

    for path in sorted(glob.glob(os.path.join(DATA_DIR, "*.fasta"))):
        name = os.path.splitext(os.path.basename(path))[0]
        seqs = sp_score.read_fasta(path)
        work = os.path.join(HERE, "work", name)
        os.makedirs(work, exist_ok=True)
        row = {"dataset": name, "taxa": len(seqs), "length": max(map(len, seqs.values()))}
        rows.append(bench(a.phylotool, os.path.abspath(path), work, row))
        print(f"{name}: {row['status']}", flush=True)

    refs = BALIBASE_REFS if a.balibase == "all" else [r for r in a.balibase.split(",") if r]
    if refs and not os.path.isdir(BALIBASE_DIR):
        sys.exit("BAliBASE not found; run python3 benchmark/fetch_balibase.py first")
    for name, tfa, msf in balibase_sets(BALIBASE_DIR, refs):
        rows.append(bench_balibase(a.phylotool, name, tfa, msf, os.path.join(HERE, "work", "bali", name)))
        print(f"{name}: {rows[-1]['status']}", flush=True)

    with open(a.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
