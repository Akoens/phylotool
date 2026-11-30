#!/usr/bin/env python3
"""Turn benchmark/results.csv into the Markdown tables of docs/benchmark.md.

Usage: python3 benchmark/report.py RESULTS.csv
"""
import csv
import math
import sys
from collections import defaultdict

STAGES = ["msa", "distance", "tree", "run"]
NOT_INSTALLED = "not installed"


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _mean(values):
    values = [float(v) for v in values if v not in ("", None)]
    return sum(values) / len(values) if values else None


def _cell(value, digits, missing="-"):
    return missing if value is None else f"{value:.{digits}f}"


def _table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def _grid(rows):
    """Simulated rows grouped by (taxa, length), in grid order."""
    groups = defaultdict(list)
    for r in rows:
        if r["dataset"] == "simulated":
            groups[(int(r["taxa"]), int(r["length"]))].append(r)
    return sorted(groups.items())


def _installed(rows, column):
    return any(r[column] not in ("", None) for r in rows)


def accuracy_table(rows):
    mafft = _installed(rows, "sp_mafft")
    out = []
    for (taxa, length), group in _grid(rows):
        out.append([taxa, length, len(group), _cell(_mean(r["sp_phylotool"] for r in group), 4),
                    _cell(_mean(r["sp_mafft"] for r in group), 4) if mafft else NOT_INSTALLED])
    return _table(["taxa", "length", "runs", "SP phylotool", "SP MAFFT"], out)


def _rf_fraction(group, column):
    return _mean(float(r[column]) / (2 * (int(r["taxa"]) - 3)) for r in group if r[column] not in ("", None))


def tree_table(rows):
    iqtree = _installed(rows, "rf_iqtree")
    out = []
    for (taxa, length), group in _grid(rows):
        out.append([taxa, length, _cell(_rf_fraction(group, "rf_phylotool"), 3),
                    _cell(_rf_fraction(group, "rf_iqtree"), 3) if iqtree else NOT_INSTALLED,
                    _cell(_rf_fraction(group, "rf_phylotool_vs_iqtree"), 3) if iqtree else NOT_INSTALLED])
    return _table(["taxa", "length", "phylotool vs truth", "IQ-TREE vs truth", "phylotool vs IQ-TREE"], out)


def speed_table(rows):
    mafft, iqtree = _installed(rows, "t_mafft"), _installed(rows, "t_iqtree")
    out = []
    for (taxa, length), group in _grid(rows):
        cells = [_cell(_mean(r["t_" + s] for r in group), 2) for s in STAGES]
        cells.append(_cell(_mean(r["t_mafft"] for r in group), 2) if mafft else NOT_INSTALLED)
        cells.append(_cell(_mean(r["t_iqtree"] for r in group), 2) if iqtree else NOT_INSTALLED)
        out.append([taxa, length] + cells)
    return _table(["taxa", "length"] + STAGES + ["MAFFT", "IQ-TREE"], out)


def growth_exponent(sizes, times):
    """Least-squares slope of log(time) against log(size)."""
    xs, ys = [math.log(s) for s in sizes], [math.log(t) for t in times]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def growth_table(rows):
    grid = dict(_grid(rows))
    # the largest taxa count measured at more than one length, and the reverse
    by_taxa, by_length = defaultdict(list), defaultdict(list)
    for taxa, length in grid:
        by_taxa[taxa].append(length)
        by_length[length].append(taxa)
    taxa_max = max(t for t, ls in by_taxa.items() if len(ls) > 1)
    length_max = max(length for length, ts in by_length.items() if len(ts) > 1)
    out = []
    for stage in STAGES:
        def exponent(points):
            pairs = [(size, _mean(r["t_" + stage] for r in group)) for size, group in points]
            pairs = [(s, t) for s, t in pairs if t]
            return _cell(growth_exponent(*zip(*pairs)), 2) if len(pairs) > 1 else "-"
        out.append([stage, exponent((length, grid[(taxa_max, length)]) for length in sorted(by_taxa[taxa_max])),
                    exponent((taxa, grid[(taxa, length_max)]) for taxa in sorted(by_length[length_max]))])
    return _table(["stage", f"vs length at {taxa_max} taxa", f"vs taxa at {length_max} bases"], out)


def balibase_table(rows):
    """Per BAliBASE reference set: count, mean SP and time for both tools, and how often phylotool
    scores at least as well as MAFFT."""
    groups = defaultdict(list)
    for r in rows:
        if r["dataset"] == "balibase" and r["status"] == "ok":
            groups[r["seed"].split("/")[0]].append(r)
    out = []
    for ref, group in sorted(groups.items()):
        both = [r for r in group if r["sp_mafft"]]
        out.append([ref, len(group), _cell(_mean(r["sp_phylotool"] for r in group), 4),
                    _cell(_mean(r["sp_mafft"] for r in group), 4) if both else NOT_INSTALLED,
                    _cell(_mean(r["t_msa"] for r in group), 3), _cell(_mean(r["t_mafft"] for r in group), 3),
                    sum(float(r["sp_phylotool"]) >= float(r["sp_mafft"]) for r in both)])
    return _table(["reference", "sets", "SP phylotool", "SP MAFFT", "msa (s)", "MAFFT (s)",
                   "sets phylotool >= MAFFT"], out)


def real_table(rows):
    out = []
    for r in rows:
        if r["dataset"] in ("simulated", "balibase"):
            continue
        most = 2 * (int(r["taxa"]) - 3)
        vs = r["rf_phylotool_vs_iqtree"]
        out.append([r["dataset"], r["taxa"], r["length"], r["status"], r["t_run"] or "-", r["t_mafft"] or NOT_INSTALLED,
                    r["t_iqtree"] or NOT_INSTALLED, f"{vs} of {most}" if vs else "-"])
    return _table(["dataset", "taxa", "longest", "status", "run (s)", "MAFFT (s)", "IQ-TREE (s)",
                   "RF phylotool vs IQ-TREE"], out)


def report(rows):
    failed = [r for r in rows if r["status"] != "ok"]
    failed_text = f"Rows with a status other than `ok`: {len(failed)}."
    if failed:
        failed_text += "\n\n" + _table(["dataset", "taxa", "length", "seed", "status"],
                                       [[r["dataset"], r["taxa"], r["length"], r["seed"], r["status"]] for r in failed])
    return "\n\n".join([
        "### Alignment accuracy (mean SP score)", accuracy_table(rows),
        "### Tree accuracy (mean RF / max)", tree_table(rows),
        "### Speed (mean seconds)", speed_table(rows),
        "### Growth (exponent of time against size)", growth_table(rows),
        "### Alignment accuracy on BAliBASE (real proteins)", balibase_table(rows),
        "### Real data", real_table(rows),
        "### Failed rows", failed_text,
    ]) + "\n"


def main(argv):
    if len(argv) != 2:
        sys.exit("usage: report.py RESULTS.csv")
    print(report(load(argv[1])), end="")


if __name__ == "__main__":
    main(sys.argv)
