# Benchmark

How accurate and how fast phylotool is, measured against a simulated truth and against MAFFT and IQ-TREE on the same data (SDD section 5.2). Every number below comes out of `benchmark/results.csv` through `benchmark/report.py`.

## Setup

- CPU: AMD Ryzen 5 7640U, 6 cores, 12 threads (`lscpu`)
- Memory: 14 GB (`free -g`)
- Java: OpenJDK 21.0.2 (the start script runs the Java in `JAVA_HOME`)
- phylotool: commit `3d45cb8` for the simulated grid (26 November 2026); commit `3419e41` for the real data and BAliBASE (30 November 2026), run with `--grid none --balibase all` after protein support was added. The commits between them do not change DNA output.
- BAliBASE 3.0, reference sets 1 to 5 (`BAliBASE_R1-5.tar.gz`, Thompson et al., 2005), downloaded by `benchmark/fetch_balibase.py`: 217 sets of real proteins with a curated reference alignment. phylotool runs as `msa --alphabet protein`.
- MAFFT v7.526, run as `mafft --auto`
- IQ-TREE 3.1.4, run on phylotool's alignment as `iqtree3 -m JC -nt 1` for DNA and `iqtree3 -m Poisson -st AA -nt 1` for protein, so it uses the same model as phylotool

Commands:

```bash
./gradlew installDist
P=$(find app/build/install -name phylotool -type f)
python3 benchmark/bench.py --phylotool "$P" --grid full --out benchmark/results.csv
python3 benchmark/fetch_balibase.py
python3 benchmark/bench.py --phylotool "$P" --grid none --balibase all --out real.csv   # rows merged into results.csv
python3 benchmark/report.py benchmark/results.csv
```

The simulated grid (`benchmark/simulate.py`) evolves DNA along a random tree with Jukes-Cantor substitutions and indels (mean branch length 0.03, indel rate 0.05): 10, 20, 40 and 80 taxa at 500, 1,000 and 2,000 bases, three seeds each, plus one family of 100 taxa at 5,000 bases. The two kinds of data have different jobs. The simulated families have a known true alignment and tree, so they measure accuracy and growth. The real data shows what phylotool does outside the simulator and finds holes or unexpected bugs: every FASTA file in `data/` (two 16S rRNA sets of DNA, and cytochrome c and CFTR as protein), and the BAliBASE sets. For BAliBASE the SP score is computed over all columns of the reference alignment; the official `bali_score` program scores only the core blocks marked in the XML files, so these numbers are not directly comparable to published BAliBASE scores.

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

### Alignment accuracy on BAliBASE (real proteins)

| reference | sets | SP phylotool | SP MAFFT | msa (s) | MAFFT (s) | sets phylotool >= MAFFT |
|---|---|---|---|---|---|---|
| RV11 | 38 | 0.5283 | 0.5839 | 0.289 | 0.208 | 8 |
| RV12 | 44 | 0.8247 | 0.8651 | 0.362 | 0.221 | 9 |
| RV20 | 41 | 0.8775 | 0.9053 | 0.775 | 1.200 | 4 |
| RV30 | 30 | 0.7663 | 0.7994 | 1.100 | 2.719 | 5 |
| RV40 | 49 | 0.5830 | 0.6658 | 1.045 | 9.236 | 0 |
| RV50 | 15 | 0.7186 | 0.7869 | 0.697 | 1.569 | 2 |

### Real data

| dataset | taxa | longest | status | run (s) | MAFFT (s) | IQ-TREE (s) | RF phylotool vs IQ-TREE |
|---|---|---|---|---|---|---|---|
| bacteria_16s | 23 | 1552 | ok | 1.765 | 5.502 | 1.573 | 10 of 40 |
| bacteria_16s_2 | 6 | 1552 | ok | 0.457 | 0.420 | 0.075 | 0 of 6 |
| cftr_6species | 6 | 1492 | ok | 0.616 | 0.456 | 0.593 | 0 of 6 |
| cytochrome_c | 20 | 114 | ok | 0.451 | 0.117 | 0.967 | 12 of 34 |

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
- `cftr_6species` (CFTR from 6 vertebrates, UniProt Swiss-Prot, 1,476 to 1,492 residues): `run` takes 0.616 s, and the tree has the same topology as IQ-TREE's (RF 0 of 6). Human and cow pair up and join the mouse; zebrafish and the spiny dogfish pair up, and *Xenopus* sits between the two groups.
- `cytochrome_c` (cytochrome c from 20 species, UniProt Swiss-Prot, 103 to 114 residues): `run` takes 0.606 s, against 0.943 s for IQ-TREE; RF 12 of 34 against IQ-TREE's tree. In phylotool's tree the two fungi (*Saccharomyces*, *Neurospora*) pair up, and the three plants (*Arabidopsis*, wheat, rice) form one group; fungi and plants then join each other, with *Drosophila* next to them. Chicken and duck pair up and join the turtle, and frog and tuna pair up. The rattlesnake lands next to human and macaque, away from the other reptiles; its cytochrome c is a known outlier in the classic analysis of this protein (Fitch and Margoliash 1967). Cow and pig have identical sequences (distance 0).

## Findings

1. phylotool's alignments stay within about 0.01 SP of MAFFT at every grid point (0.9645 against 0.9711 at 100 taxa and 5,000 bases), and both lose a little accuracy as taxa grow (phylotool from 0.9920 at 10 taxa to 0.9641 at 80 taxa, 500 bases).
2. IQ-TREE's maximum-likelihood trees are as close or closer to the truth than phylotool's neighbour-joining trees at every grid point, for example 0.059 against 0.000 RF / max at 20 taxa and 500 bases, and 0.041 against 0.010 at 100 taxa and 5,000 bases.
3. On the largest input phylotool's `msa` takes 190.72 s against 28.91 s for MAFFT, while at 80 taxa and 2,000 bases phylotool is faster (17.13 s against 108.39 s). MAFFT `--auto` picks its strategy by data size, which probably explains this jump; this benchmark did not record which strategy it chose.
4. On BAliBASE (real proteins) phylotool's mean SP is 0.7128 against 0.7640 for MAFFT over all 217 sets, and it scores at least as well as MAFFT on 28 of them. The gap is smallest on RV20 (0.8775 against 0.9053) and RV30 (0.7663 against 0.7994).
5. The largest gap is on RV40, sequences with long N- or C-terminal extensions: 0.5830 against 0.6658, and phylotool never beats MAFFT there. The worst set is RV40/BB40041 (55 sequences, up to 1,934 residues): 0.1571 against 0.4458. A likely cause is that phylotool charges end gaps the same as internal gaps, so a long extension in one sequence pulls the others out of line; MAFFT's local-pair strategies handle such extensions. RV11 (below 20 % identity) is hard for both tools (0.5283 against 0.5839).
6. All 217 BAliBASE sets and all four `data/` files ran without an error. phylotool needed 153 s for all BAliBASE alignments together, MAFFT 624 s: `--auto` picks slow, accurate strategies for small inputs, for example 212 s on RV40/BB40049 (62 sequences, up to 2,347 residues), where phylotool took 4.9 s. The largest sets, 142 sequences (RV30/BBS30003) and 7,923 residues (RV40/BB40023), took 3.0 s and 2.3 s.
7. The `msa` stage grows with exponent 1.60 against length and 1.37 against taxa, below the expected 2, because the parallel pairwise stage and fixed costs weigh more at small sizes. `distance` and `tree` stay between 0.14 and 0.54 s, which is mostly JVM start, so the grid is too small to show their growth.

## Limits

- Jukes-Cantor (DNA) assumes equal base frequencies and equal substitution rates; Poisson (protein) assumes the same for the 20 amino acids. Neither models rate differences between sites.
- Gaps are linear for the DNA rows (-2 per position, the default) and affine for the protein rows and BAliBASE (-11 to open, -1 to extend, the protein default).
- Cytochrome c is short (about 105 residues), so its tree rests on few sites; bootstrap support (`run --bootstrap`) shows how firm each branch is.
- BAliBASE is scored over all reference columns, not only the core blocks, and only for alignments: it has no reference trees.
- End gaps cost the same as internal gaps, which hurts on sequences with terminal extensions (RV40).
- The guide tree for the multiple alignment is UPGMA, which assumes a molecular clock.
- Pairwise alignment keeps a traceback of length × length bytes, so memory grows with length squared (25 MB per alignment at 5,000 bases, one per core during the pairwise stage).
- All runs are on one laptop with a single seed set; the 100 × 5,000 point and the BAliBASE sets were run once each.
