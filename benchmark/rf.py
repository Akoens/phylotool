#!/usr/bin/env python3
"""Robinson-Foulds distance between two unrooted trees with the same leaves.

A split is the set of leaves on the side of an internal edge that lacks the alphabetically
smallest leaf. Splits with one leaf on a side are left out. rf is the number of splits found in
one tree only, max is 2 * (n - 3).

Usage: python3 benchmark/rf.py A.nwk B.nwk   prints rf=<int> max=<int>
"""
import sys


def parse_newick(text):
    """Returns the root node. A node is (label, children); a leaf has no children."""
    pos = 0

    def skip():
        nonlocal pos
        while pos < len(text) and text[pos].isspace():
            pos += 1

    def label():
        nonlocal pos
        skip()
        if pos < len(text) and text[pos] == "'":
            out = []
            pos += 1
            while True:
                if text[pos] == "'":
                    if pos + 1 < len(text) and text[pos + 1] == "'":
                        out.append("'")
                        pos += 2
                        continue
                    pos += 1
                    return "".join(out)
                out.append(text[pos])
                pos += 1
        start = pos
        while pos < len(text) and text[pos] not in "(),:;[" and not text[pos].isspace():
            pos += 1
        return text[start:pos]

    def length():
        nonlocal pos
        skip()
        if pos < len(text) and text[pos] == ":":
            pos += 1
            skip()
            while pos < len(text) and text[pos] not in "(),;" and not text[pos].isspace():
                pos += 1

    def node():
        nonlocal pos
        skip()
        children = []
        if text[pos] == "(":
            pos += 1
            children.append(node())
            skip()
            while text[pos] == ",":
                pos += 1
                children.append(node())
                skip()
            if text[pos] != ")":
                raise ValueError(f"expected ')' at position {pos}")
            pos += 1
        name = label()
        length()
        return (name, children)

    root = node()
    skip()
    if pos >= len(text) or text[pos] != ";":
        raise ValueError("tree does not end with ';'")
    return root


def leaves(tree):
    """Leaf labels from left to right."""
    name, children = tree
    if not children:
        return [name]
    return [leaf for child in children for leaf in leaves(child)]


def splits(tree):
    everything = frozenset(leaves(tree))
    smallest = min(everything)
    out = set()

    def walk(node, is_root):
        name, children = node
        if not children:
            return frozenset([name])
        below = frozenset().union(*(walk(child, False) for child in children))
        if not is_root:
            side = everything - below if smallest in below else below
            if 2 <= len(side) <= len(everything) - 2:
                out.add(side)
        return below

    walk(tree, True)
    return out


def rf(a, b):
    """Returns (rf, max)."""
    names = sorted(leaves(a))
    if names != sorted(leaves(b)):
        raise ValueError("trees have different leaves")
    return len(splits(a) ^ splits(b)), 2 * (len(names) - 3)


def main(argv):
    if len(argv) != 3:
        sys.exit("usage: rf.py A.nwk B.nwk")
    trees = []
    for path in argv[1:]:
        with open(path) as f:
            trees.append(parse_newick(f.read()))
    d, most = rf(*trees)
    print(f"rf={d} max={most}")


if __name__ == "__main__":
    main(sys.argv)
