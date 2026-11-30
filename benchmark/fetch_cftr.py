#!/usr/bin/env python3
"""Download CFTR protein sequences of 6 vertebrates from UniProt into a FASTA file on stdout.

Source: UniProtKB/Swiss-Prot (reviewed entries) via the UniProt REST API (The UniProt Consortium,
2025). CFTR (cystic fibrosis transmembrane conductance regulator) is about 1,480 residues long,
which makes this a long-protein test next to the short cytochrome c set.

Usage: python3 benchmark/fetch_cftr.py > data/cftr_6species.fasta
"""
import time
import urllib.request

# From mammals to a shark, so the expected tree is easy to check by eye.
ENTRIES = [
    ("Homo sapiens", "P13569"), ("Mus musculus", "P26361"), ("Bos taurus", "P35071"),
    ("Xenopus laevis", "P26363"), ("Danio rerio", "Q1LX78"), ("Squalus acanthias", "P26362"),
]


def main():
    for species, accession in ENTRIES:
        time.sleep(0.4)  # be gentle with the public API
        url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
        with urllib.request.urlopen(url, timeout=30) as r:
            _, *lines = r.read().decode().strip().splitlines()
        print(f">{species.replace(' ', '_')} {accession}\n{''.join(lines)}")


if __name__ == "__main__":
    main()
