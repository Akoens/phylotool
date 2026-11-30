#!/usr/bin/env python3
"""Download cytochrome c protein sequences from UniProt into a FASTA file on stdout.

Source: UniProtKB/Swiss-Prot (reviewed entries), one per species, via the UniProt REST API.
Cytochrome c is the classic protein phylogeny (Fitch and Margoliash 1967): about 104 residues,
conserved from yeast to human. A record is skipped when it holds letters other than the 20 amino
acids, because phylotool rejects those.

Usage: python3 benchmark/fetch_cytc.py > data/cytochrome_c.fasta
"""
import re
import sys
import time
import urllib.parse
import urllib.request

SEARCH = "https://rest.uniprot.org/uniprotkb/search"

# Grouped by lineage, so the expected clusters in the tree are easy to check by eye.
SPECIES = [
    # Mammals
    "Homo sapiens", "Macaca mulatta", "Equus caballus", "Bos taurus", "Sus scrofa",
    "Canis lupus familiaris", "Oryctolagus cuniculus", "Mus musculus",
    # Birds and reptiles
    "Gallus gallus", "Anas platyrhynchos", "Chelydra serpentina", "Crotalus adamanteus",
    # Amphibian and fish
    "Rana catesbeiana", "Thunnus alalunga",
    # Insect
    "Drosophila melanogaster",
    # Fungi
    "Saccharomyces cerevisiae", "Neurospora crassa",
    # Plants
    "Arabidopsis thaliana", "Triticum aestivum", "Oryza sativa",
]

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


def search(species):
    """FASTA text of up to 10 reviewed entries named cytochrome c for one species."""
    query = (f'protein_name:"cytochrome c" AND organism_name:"{species}" AND reviewed:true'
             " AND length:[100 TO 115]")
    params = urllib.parse.urlencode({"query": query, "format": "fasta", "size": 10})
    time.sleep(0.4)  # be gentle with the public API
    with urllib.request.urlopen(SEARCH + "?" + params, timeout=30) as r:
        return r.read().decode()


def records(fasta):
    """(header, sequence) pairs of a FASTA text."""
    for block in fasta.split(">")[1:]:
        header, *lines = block.strip().splitlines()
        yield header, "".join(lines)


def main():
    for species in SPECIES:
        for header, seq in records(search(species)):
            # The search also finds cytochrome c oxidase subunits; the entry name tells them apart.
            accession, entry = header.split()[0].split("|")[1:3]
            if not re.match(r"CYC\d?_", entry):
                continue
            if not set(seq) <= AMINO_ACIDS:
                print(f"skipped {species}: {entry} holds letters other than the 20 amino acids", file=sys.stderr)
                continue
            print(f">{species.replace(' ', '_')} {accession}\n{seq}")
            break
        else:
            print(f"skipped {species}: no clean cytochrome c record", file=sys.stderr)


if __name__ == "__main__":
    main()
