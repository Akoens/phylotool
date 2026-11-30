# Benchmark

How accurate and how fast phylotool is, measured against a simulated truth and against MAFFT and IQ-TREE on the same data (SDD section 5.2). Every number below comes out of `benchmark/results.csv` through `benchmark/report.py`.

## Setup

- CPU: AMD Ryzen 5 7640U, 6 cores, 12 threads (`lscpu`)
- Memory: 14 GB (`free -g`)
- Java: OpenJDK 21.0.2 (the start script runs the Java in `JAVA_HOME`)
- phylotool: commit `3d45cb8` for the simulated grid (26 November 2026); commit `06bd841` for the real-data rows (30 November 2026), rerun with `--grid none` after protein support was added. The commits between them do not change DNA output.
- MAFFT v7.526, run as `mafft --auto`
- IQ-TREE 3.1.4, run on phylotool's alignment as `iqtree3 -m JC -nt 1` for DNA and `iqtree3 -m Poisson -st AA -nt 1` for protein, so it uses the same model as phylotool

Commands:

```bash
./gradlew installDist
P=$(find app/build/install -name phylotool -type f)
python3 benchmark/bench.py --phylotool "$P" --grid full --out benchmark/results.csv
python3 benchmark/report.py benchmark/results.csv
```

The simulated grid (`benchmark/simulate.py`) evolves DNA along a random tree with Jukes-Cantor substitutions and indels (mean branch length 0.03, indel rate 0.05): 10, 20, 40 and 80 taxa at 500, 1,000 and 2,000 bases, three seeds each, plus one family of 100 taxa at 5,000 bases. The real data is every FASTA file in `data/`: two 16S rRNA sets (DNA) and one cytochrome c set (protein).

- **SP score:** the fraction of residue pairs aligned in the true alignment that the tool also aligns; 1 is perfect.
- **RF / max:** the Robinson-Foulds distance to the other tree divided by its maximum, 2 × (taxa − 3); 0 is the same topology.
- **Times** are wall-clock seconds per command, including about 0.15 s to start the JVM.

## Results

### Alignment accuracy (mean SP score)

| taxa | length | runs | SP phylotool | SP MAFFT |
|---|---|---|---|---|
| 10 | 500 | 3 | 0.9920 | 0.9950 |
| 10 | 1000 | 3 | 0.9919 | 0.9934 |
| 10 | 2000 | 3 | 0.9909 | 0.9941 |
| 20 | 500 | 3 | 0.9778 | 0.9875 |
| 20 | 1000 | 3 | 0.9826 | 0.9808 |
| 20 | 2000 | 3 | 0.9800 | 0.9888 |
| 40 | 500 | 3 | 0.9753 | 0.9810 |
| 40 | 1000 | 3 | 0.9746 | 0.9776 |
| 40 | 2000 | 3 | 0.9687 | 0.9797 |
| 80 | 500 | 3 | 0.9641 | 0.9785 |
| 80 | 1000 | 3 | 0.9611 | 0.9704 |
| 80 | 2000 | 3 | 0.9671 | 0.9751 |
| 100 | 5000 | 1 | 0.9645 | 0.9711 |

### Tree accuracy (mean RF / max)

| taxa | length | phylotool vs truth | IQ-TREE vs truth | phylotool vs IQ-TREE |
|---|---|---|---|---|
| 10 | 500 | 0.095 | 0.095 | 0.000 |
| 10 | 1000 | 0.095 | 0.048 | 0.048 |
| 10 | 2000 | 0.095 | 0.048 | 0.048 |
| 20 | 500 | 0.059 | 0.000 | 0.059 |
| 20 | 1000 | 0.059 | 0.039 | 0.020 |
| 20 | 2000 | 0.039 | 0.020 | 0.020 |
| 40 | 500 | 0.081 | 0.081 | 0.081 |
| 40 | 1000 | 0.045 | 0.027 | 0.054 |
| 40 | 2000 | 0.045 | 0.018 | 0.027 |
| 80 | 500 | 0.121 | 0.091 | 0.069 |
| 80 | 1000 | 0.087 | 0.043 | 0.087 |
| 80 | 2000 | 0.048 | 0.035 | 0.039 |
| 100 | 5000 | 0.041 | 0.010 | 0.052 |

### Speed (mean seconds)

| taxa | length | msa | distance | tree | run | MAFFT | IQ-TREE |
|---|---|---|---|---|---|---|---|
| 10 | 500 | 0.58 | 0.18 | 0.15 | 0.58 | 0.23 | 0.13 |
| 10 | 1000 | 0.46 | 0.16 | 0.15 | 0.58 | 0.51 | 0.16 |
| 10 | 2000 | 0.95 | 0.17 | 0.15 | 1.07 | 1.77 | 0.21 |
| 20 | 500 | 0.69 | 0.16 | 0.14 | 0.61 | 0.56 | 0.55 |
| 20 | 1000 | 0.93 | 0.18 | 0.15 | 0.95 | 1.72 | 0.81 |
| 20 | 2000 | 2.28 | 0.18 | 0.14 | 2.19 | 6.58 | 1.31 |
| 40 | 500 | 0.99 | 0.19 | 0.16 | 1.11 | 1.82 | 1.59 |
| 40 | 1000 | 2.12 | 0.20 | 0.15 | 2.27 | 6.53 | 2.65 |
| 40 | 2000 | 5.26 | 0.21 | 0.15 | 5.42 | 26.22 | 4.75 |
| 80 | 500 | 1.87 | 0.22 | 0.17 | 2.46 | 7.11 | 4.00 |
| 80 | 1000 | 5.40 | 0.24 | 0.17 | 5.44 | 26.63 | 7.00 |
| 80 | 2000 | 17.13 | 0.28 | 0.16 | 17.38 | 108.39 | 12.27 |
| 100 | 5000 | 190.72 | 0.54 | 0.17 | 194.50 | 28.91 | 39.25 |

### Growth (exponent of time against size)

| stage | vs length at 80 taxa | vs taxa at 2000 bases |
|---|---|---|
| msa | 1.60 | 1.37 |
| distance | 0.17 | 0.25 |
| tree | -0.06 | 0.02 |
| run | 1.41 | 1.34 |

### Real data

| dataset | taxa | longest | status | run (s) | MAFFT (s) | IQ-TREE (s) | RF phylotool vs IQ-TREE |
|---|---|---|---|---|---|---|---|
| bacteria_16s | 23 | 1552 | ok | 1.587 | 5.742 | 1.594 | 10 of 40 |
| bacteria_16s_2 | 6 | 1552 | ok | 0.516 | 0.429 | 0.085 | 0 of 6 |
| cytochrome_c | 20 | 114 | ok | 0.606 | 0.117 | 0.943 | 12 of 34 |

### Failed rows

Rows with a status other than `ok`: 0.

## Expected and measured growth

| stage | expected cost | expected exponent vs length | measured vs length | expected exponent vs taxa | measured vs taxa |
|---|---|---|---|---|---|
| msa (pairwise alignment) | taxa² × length² | 2 | 1.60 | 2 | 1.37 |
| distance | taxa² × length | 1 | 0.17 | 2 | 0.25 |
| tree (neighbour joining) | taxa³ | 0 | -0.06 | 3 | 0.02 |

The measured exponents come from the growth table above (at 80 taxa, and at 2,000 bases).

## Real data

- `bacteria_16s` (23 sequences of 16S rRNA, 20 bacteria and 3 archaea): `run` takes 1.587 s. The three archaea (*Methanocaldococcus*, *Halobacterium*, *Sulfolobus*) form one group in phylotool's tree, as they do in IQ-TREE's.
- `bacteria_16s_2` (6 GenBank 16S rRNA genes): `run` takes 0.516 s, and the tree has the same topology as IQ-TREE's (RF 0 of 6). *E. coli* and *Pseudomonas* pair up, and the three *Bacillus* species cluster.
- `cytochrome_c` (cytochrome c from 20 species, UniProt Swiss-Prot, 103 to 114 residues): `run` takes 0.606 s, against 0.943 s for IQ-TREE; RF 12 of 34 against IQ-TREE's tree. In phylotool's tree the two fungi (*Saccharomyces*, *Neurospora*) pair up, and the three plants (*Arabidopsis*, wheat, rice) form one group; fungi and plants then join each other, with *Drosophila* next to them. Chicken and duck pair up and join the turtle, and frog and tuna pair up. The rattlesnake lands next to human and macaque, away from the other reptiles; its cytochrome c is a known outlier in the classic analysis of this protein (Fitch and Margoliash 1967). Cow and pig have identical sequences (distance 0).

## Findings

1. phylotool's alignments stay within about 0.01 SP of MAFFT at every grid point (0.9645 against 0.9711 at 100 taxa and 5,000 bases), and both lose a little accuracy as taxa grow (phylotool from 0.9920 at 10 taxa to 0.9641 at 80 taxa, 500 bases).
2. IQ-TREE's maximum-likelihood trees are as close or closer to the truth than phylotool's neighbour-joining trees at every grid point, for example 0.059 against 0.000 RF / max at 20 taxa and 500 bases, and 0.041 against 0.010 at 100 taxa and 5,000 bases.
3. On the largest input phylotool's `msa` takes 190.72 s against 28.91 s for MAFFT, while at 80 taxa and 2,000 bases phylotool is faster (17.13 s against 108.39 s). MAFFT `--auto` picks its strategy by data size, which probably explains this jump; this benchmark did not record which strategy it chose.
4. The `msa` stage grows with exponent 1.60 against length and 1.37 against taxa, below the expected 2, because the parallel pairwise stage and fixed costs weigh more at small sizes. `distance` and `tree` stay between 0.14 and 0.54 s, which is mostly JVM start, so the grid is too small to show their growth.

## Limits

- Jukes-Cantor (DNA) assumes equal base frequencies and equal substitution rates; Poisson (protein) assumes the same for the 20 amino acids. Neither models rate differences between sites.
- Gaps are linear for the DNA rows (-2 per position, the default) and affine for the protein row (-11 to open, -1 to extend, the protein default).
- Cytochrome c is short (about 105 residues), so its tree rests on few sites; bootstrap support (`run --bootstrap`) shows how firm each branch is.
- The guide tree for the multiple alignment is UPGMA, which assumes a molecular clock.
- Pairwise alignment keeps a traceback of length × length bytes, so memory grows with length squared (25 MB per alignment at 5,000 bases, one per core during the pairwise stage).
- All runs are on one laptop with a single seed set; the 100 × 5,000 point was run once.
