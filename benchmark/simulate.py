#!/usr/bin/env python3
"""Simulate a DNA family with a known true alignment and tree.

Writes DIR/seqs.fasta (unaligned, ids t1 to tN), DIR/true.aln.fasta and DIR/true.nwk.

- Tree: N leaves; two random nodes are joined under a new parent until one is left. Each child
  branch gets length expovariate(1 / branch).
- Sequences: the root is L random bases. Along a branch of length t a site changes to one of the
  other three bases with probability 0.75 * (1 - exp(-4t/3)) (Jukes-Cantor). With probability
  indel * t an indel starts at the site: half insertions, half deletions, length 1 to 3.
- True alignment: every site carries a unique column id in one global ordered list. An insertion
  adds new ids right after its site; a deletion removes the site from that lineage only.

Usage: python3 benchmark/simulate.py --taxa N --length L --seed S --out DIR [--branch 0.03] [--indel 0.05]
"""
import argparse
import math
import os
import random

BASES = "ACGT"


def _random_tree(rng, taxa, branch):
    """A node is [name, length, children]."""
    nodes = [[f"t{i}", 0.0, []] for i in range(1, taxa + 1)]
    while len(nodes) > 1:
        i, j = sorted(rng.sample(range(len(nodes)), 2), reverse=True)
        a, b = nodes.pop(i), nodes.pop(j)
        for child in (b, a):
            child[1] = rng.expovariate(1 / branch)
        nodes.append(["", 0.0, [b, a]])
    return nodes[0]


def _evolve(rng, sites, t, indel, order, next_id):
    """sites: list of (column id, base). Returns the descendant sites and the next free column id."""
    change = 0.75 * (1 - math.exp(-4 * t / 3))
    out = []
    skip = 0
    for col, base in sites:
        if skip:
            skip -= 1
            continue
        if rng.random() < change:
            base = rng.choice([b for b in BASES if b != base])
        if rng.random() < indel * t:
            size = rng.randint(1, 3)
            if rng.random() < 0.5:
                skip = size - 1  # deletion of this site and the next size - 1
                continue
            out.append((col, base))
            at = order.index(col) + 1
            for k in range(size):
                order.insert(at + k, next_id)
                out.append((next_id, rng.choice(BASES)))
                next_id += 1
            continue
        out.append((col, base))
    return out, next_id


def _newick(node):
    name, _, children = node
    if children:
        name = "(" + ",".join(_newick(c) + f":{c[1]:.6f}" for c in children) + ")"
    return name


def simulate(taxa, length, seed, out, branch=0.03, indel=0.05):
    rng = random.Random(seed)
    root = _random_tree(rng, taxa, branch)
    order = list(range(length))
    root_sites = [(i, rng.choice(BASES)) for i in range(length)]
    next_id = length

    leaf_sites = {}
    stack = [(root, root_sites)]
    while stack:
        node, sites = stack.pop()
        name, _, children = node
        if not children:
            leaf_sites[name] = sites
        for child in reversed(children):
            child_sites, next_id = _evolve(rng, sites, child[1], indel, order, next_id)
            stack.append((child, child_sites))

    names = [f"t{i}" for i in range(1, taxa + 1)]
    by_col = {name: dict(leaf_sites[name]) for name in names}
    used = [col for col in order if any(col in by_col[name] for name in names)]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "seqs.fasta"), "w") as f:
        for name in names:
            f.write(f">{name}\n{''.join(base for _, base in leaf_sites[name])}\n")
    with open(os.path.join(out, "true.aln.fasta"), "w") as f:
        for name in names:
            f.write(f">{name}\n{''.join(by_col[name].get(col, '-') for col in used)}\n")
    with open(os.path.join(out, "true.nwk"), "w") as f:
        f.write(_newick(root) + ";\n")


def main():
    p = argparse.ArgumentParser(description="Simulate a DNA family with a known true alignment and tree.")
    p.add_argument("--taxa", type=int, required=True)
    p.add_argument("--length", type=int, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--branch", type=float, default=0.03)
    p.add_argument("--indel", type=float, default=0.05)
    a = p.parse_args()
    simulate(a.taxa, a.length, a.seed, a.out, a.branch, a.indel)


if __name__ == "__main__":
    main()
