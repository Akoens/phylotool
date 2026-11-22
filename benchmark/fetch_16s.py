#!/usr/bin/env python3
"""Download 16S rRNA reference sequences from NCBI into a FASTA file on stdout.

Source: NCBI RefSeq Targeted Loci, BioProject 33175 (bacteria) and 33317 (archaea).
A record is skipped when it is shorter than 1200 bases or holds symbols other than
A, C, G, T, N, because phylotool rejects those.

Usage: python3 benchmark/fetch_16s.py > data/bacteria_16s.fasta
"""
import json
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# Grouped by phylum, so the expected clusters in the tree are easy to check by eye.
SPECIES = [
    # Proteobacteria
    "Escherichia coli", "Salmonella enterica", "Vibrio cholerae", "Pseudomonas aeruginosa",
    "Neisseria meningitidis", "Helicobacter pylori", "Rhizobium leguminosarum",
    # Firmicutes
    "Bacillus subtilis", "Staphylococcus aureus", "Streptococcus pneumoniae",
    "Listeria monocytogenes", "Clostridium botulinum", "Lactobacillus acidophilus",
    # Actinobacteria
    "Mycobacterium tuberculosis", "Streptomyces coelicolor", "Corynebacterium diphtheriae",
    # Other bacterial phyla
    "Bacteroides fragilis", "Borrelia burgdorferi", "Chlamydia trachomatis",
    "Deinococcus radiodurans", "Thermus aquaticus",
    # Archaea, as an outgroup
    "Methanocaldococcus jannaschii", "Halobacterium salinarum", "Sulfolobus acidocaldarius",
]


def get(endpoint, **params):
    params["tool"] = "phylotool"
    time.sleep(0.4)  # NCBI allows 3 requests per second without an API key
    with urllib.request.urlopen(EUTILS + endpoint + "?" + urllib.parse.urlencode(params), timeout=30) as r:
        return r.read().decode()


def main():
    for name in SPECIES:
        term = f'"{name}"[Organism] AND (33175[BioProject] OR 33317[BioProject])'
        found = json.loads(get("esearch.fcgi", db="nuccore", retmode="json", retmax=5, term=term))
        for uid in found["esearchresult"]["idlist"]:
            header, *lines = get("efetch.fcgi", db="nuccore", id=uid, rettype="fasta", retmode="text").strip().splitlines()
            seq = "".join(lines).upper()
            if len(seq) >= 1200 and set(seq) <= set("ACGTN"):
                print(f">{name.replace(' ', '_')} {header[1:].split()[0]}\n{seq}")
                break
        else:
            print(f"skipped {name}: no clean record", file=sys.stderr)


if __name__ == "__main__":
    main()
