#!/usr/bin/env python3
"""Sum-of-pairs score: the fraction of residue pairs aligned in TRUE that TEST also aligns.

Rows match by id (first word of the header). Case is ignored, because MAFFT writes lowercase.

Usage: python3 benchmark/sp_score.py TRUE.fasta TEST.fasta
"""
import sys
from collections import Counter


def read_fasta(path):
    """Returns {id: sequence} in file order, uppercase, with line breaks removed."""
    records, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif line and name is not None:
                records[name].append(line.upper())
    return {k: "".join(v) for k, v in records.items()}


def read_msf(path):
    """Returns {name: row} of a GCG MSF alignment (as in BAliBASE), uppercase, with '.' and '~' as '-'.

    The header lists the names on 'Name:' lines and ends at the '//' line. After it come blocks
    of 'name residues residues ...' lines, with the residues split into groups by spaces.
    """
    rows, in_body = {}, False
    with open(path) as f:
        for line in f:
            words = line.split()
            if not in_body:
                if words[:1] == ["Name:"]:
                    rows[words[1]] = []
                in_body = words[:1] == ["//"]
            elif words and words[0] in rows:
                rows[words[0]].append("".join(words[1:]))
    return {k: "".join(v).upper().replace(".", "-").replace("~", "-") for k, v in rows.items()}


def _residue_columns(row):
    """The column of each residue of a gapped row, in residue order."""
    return [c for c, ch in enumerate(row) if ch != "-"]


def sp_score(true_rows, test_rows):
    """Both arguments map id to gapped row. Returns a value from 0 to 1."""
    ids = sorted(true_rows)
    if sorted(test_rows) != ids:
        raise ValueError("TRUE and TEST hold different ids")
    test_cols = {}
    for name in ids:
        test_cols[name] = _residue_columns(test_rows[name])
        if len(test_cols[name]) != len(_residue_columns(true_rows[name])):
            raise ValueError("record " + name + " has a different number of residues in TEST")

    # A pair aligned in TRUE is aligned in TEST when both residues land in the same TEST column,
    # so each TRUE column is counted by grouping its residues on their TEST column.
    next_residue = dict.fromkeys(ids, 0)
    total = matched = 0
    length = len(true_rows[ids[0]])
    for c in range(length):
        landed = Counter()
        for name in ids:
            if true_rows[name][c] != "-":
                landed[test_cols[name][next_residue[name]]] += 1
                next_residue[name] += 1
        k = sum(landed.values())
        total += k * (k - 1) // 2
        matched += sum(v * (v - 1) // 2 for v in landed.values())
    return matched / total if total else 1.0


def main(argv):
    if len(argv) != 3:
        sys.exit("usage: sp_score.py TRUE.fasta TEST.fasta")
    print(f"{sp_score(read_fasta(argv[1]), read_fasta(argv[2])):.4f}")


if __name__ == "__main__":
    main(sys.argv)
