# phylotool

phylotool is a command line tool that turns DNA or protein sequences in FASTA format into a phylogenetic tree in Newick format: it aligns the sequences, computes evolutionary distances and builds a neighbour-joining tree. Every stage is also its own subcommand, so each step can be run, inspected and benchmarked on its own.

## Requirements

- Java 21
- Python 3, only for the benchmark kit in `benchmark/` (standard library only)

## Build and install

```bash
./gradlew installDist
export PATH="$PWD/app/build/install/phylotool/bin:$PATH"
```

`installDist` puts the start script at `app/build/install/phylotool/bin/phylotool`. `./gradlew build` compiles the code and runs all tests.

## Usage

`phylotool --help` lists the subcommands, and `phylotool <subcommand> --help` lists the options and defaults of each. Results go to stdout, or to a file with `-o <file>`. Messages go to stderr. Output longer than five lines is cut below with `...`.

### `run`: FASTA in, Newick tree out

```console
$ phylotool run data/bacteria_16s.fasta
(((((((Escherichia_coli:0.013925,Salmonella_enterica:0.010406):0.029236,Vibrio_cholerae:0.051433):0.030098,Pseudomonas_aeruginosa:0.059935):0.009125,Neisseria_meningitidis:0.094371):0.022749,Rhizobium_leguminosarum:0.076742):0.028438,(Helicobacter_pylori:0.120678,Borrelia_burgdorferi:0.154392):0.007547):0.003350,(((((Bacillus_subtilis:0.031440,Staphylococcus_aureus:0.042652):0.008870,Listeria_monocytogenes:0.043983):0.016372,Streptococcus_pneumoniae:0.072784):0.005327,Lactobacillus_acidophilus:0.078987):0.037165,((Mycobacterium_tuberculosis:0.037763,Corynebacterium_diphtheriae:0.037032):0.023468,Streptomyces_coelicolor:0.055280):0.062111):0.003919,((Bacteroides_fragilis:0.166842,((Methanocaldococcus_jannaschii:0.086484,Halobacterium_salinarum:0.155090):0.010202,Sulfolobus_acidocaldarius:0.137120):0.176139):0.005762,(Chlamydia_trachomatis:0.145527,(Deinococcus_radiodurans:0.091499,Thermus_aquaticus:0.104755):0.036385):0.007717):0.004108);
```

Keep the intermediate results as files, and add bootstrap support values:

```console
$ phylotool run data/bacteria_16s.fasta --alignment-out 16s.aln.fasta --matrix-out 16s.phy -o 16s.nwk
$ phylotool run data/bacteria_16s_2.fasta --bootstrap 100 --seed 1
(((LC069032.1:0.075752,HE978271.1:0.060058)100:0.124718,LC508803.1:0.039365)66:0.002775,(AJ276351.1:0.007199,X68416.1:0.008802)100:0.024949,NR_114581.1:0.026541);
```

### `align`: two sequences, global or local

Aligns the first two records of a FASTA file. The score goes to stderr.

```console
$ phylotool align app/src/test/resources/fasta/multi.fasta
>seq1
ACGTACGT
>seq2
ACGTTGCA
score: 4.000000
$ phylotool align app/src/test/resources/fasta/multi.fasta --local
>seq1
ACGT
>seq2
ACGT
score: 8.000000
start: seq1=1 seq2=1
```

The default is global alignment (Needleman-Wunsch). `--gap-open` and `--gap-extend` set the gap penalties (both -2 by default); different values switch to affine gaps (Gotoh). `--local` gives local alignment (Smith-Waterman), which needs equal gap values.

### `msa`, `distance`, `tree`: the pipeline one stage at a time

```console
$ phylotool msa app/src/test/resources/golden/family8.fasta -o family8.aln.fasta
$ phylotool distance family8.aln.fasta -o family8.phy
$ phylotool tree family8.phy
((s0:0.003681,s5:0.021963):0.002163,(s1:0.000000,s3:0.026311):0.002833,((s2:0.000000,(s4:0.017732,s7:0.008133):0.009228):0.004330,s6:0.022071):0.020501);
```

`msa` writes aligned FASTA in input order. `distance` writes a PHYLIP matrix of Jukes-Cantor distances; `--max-gap-fraction` first drops columns with more gaps than that fraction. `tree` reads a PHYLIP matrix and writes a neighbour-joining tree.

### `bootstrap`: support values for a tree from an alignment

```console
$ phylotool bootstrap family8.aln.fasta --replicates 100 --seed 1
((s0:0.003681,s5:0.021963)62:0.002163,(s1:0.000000,s3:0.026311)71:0.002832,((s2:0.000000,(s4:0.017731,s7:0.008133)86:0.009228)61:0.004330,s6:0.022070)89:0.020502);
```

The number after each closing parenthesis is the percentage of replicates that recovered that branch. The same seed gives the same values.

### Protein

Every subcommand that reads sequences also takes protein. `--alphabet auto` (the default) picks protein when a record holds one of the letters E, F, I, L, P or Q, which are never DNA, and says so on stderr. `--alphabet dna` or `--alphabet protein` forces the choice.

```console
$ phylotool run app/src/test/resources/fasta/protein.fasta
alphabet: protein (detected; use --alphabet dna to force DNA)
((human:0.000000,horse:0.000000):0.153402,yeast:0.298584,wheat:0.267812);
$ phylotool run --alphabet dna app/src/test/resources/fasta/protein.fasta
error: record human: invalid character 'E'
```

Protein alignments score with BLOSUM62, and protein distances use the Poisson correction. The gap defaults change with the alphabet:

| | DNA | protein |
|---|---|---|
| `--gap-open` / `--gap-extend` | -2 / -2 | -11 / -1 |
| `align --local` | -2 / -2 | -8 / -8 (Smith-Waterman needs linear gaps) |

A value given on the command line always wins.

## Exit codes

| Code | Meaning | Example |
|------|---------|---------|
| 0 | success | |
| 1 | invalid input data | a character outside the alphabet, a record without a sequence, distances the model cannot correct (saturated pairs) |
| 2 | invalid usage, or any other error | an unknown subcommand, option or `--alphabet` value, a positive gap penalty, `--max-gap-fraction` outside 0 to 1, an output file that cannot be written |

## Limits

- DNA: A, C, G, T or U (a file must not mix T and U), and the IUPAC ambiguity codes N, R, Y, S, W, K, M, B, D, H and V. Ambiguity codes score 0 in alignment.
- Protein: the 20 amino acids, plus B (D or N), Z (E or Q) and X (any). U, O, J and `*` are rejected. B, Z and X score with their own rows of BLOSUM62.
- Lowercase is accepted. Ambiguity codes are left out of distances.
- Detection only looks for E, F, I, L, P and Q: a protein made only of letters that are also DNA codes is read as DNA. Use `--alphabet protein` for it.
- One distance model per alphabet (Jukes-Cantor for DNA, Poisson for protein), and neighbour joining is the only tree method for the final tree.
- Size: `run` on 100 sequences of 5,000 bases took 194.50 s on a 6-core laptop ([docs/benchmark.md](docs/benchmark.md)). Memory for each pairwise alignment grows with length squared.

## Data

- `data/bacteria_16s.fasta`: 23 16S rRNA sequences (20 bacteria and 3 archaea) from NCBI RefSeq Targeted Loci, downloaded by `benchmark/fetch_16s.py`.
- `data/bacteria_16s_2.fasta`: 6 GenBank 16S rRNA genes (*E. coli*, *P. aeruginosa*, three *Bacillus* species and *S. aureus*), added by hand. The *S. aureus* record holds the IUPAC code Y.
- `data/cytochrome_c.fasta`: cytochrome c protein from 20 species (mammals, birds, reptiles, a frog, a fish, a fly, two fungi and three plants) from UniProt Swiss-Prot, downloaded by `python3 benchmark/fetch_cytc.py > data/cytochrome_c.fasta`.
- `data/cftr_6species.fasta`: CFTR protein (about 1,480 residues) from 6 vertebrates (human, mouse, cow, *Xenopus*, zebrafish and spiny dogfish) from UniProt Swiss-Prot, downloaded by `python3 benchmark/fetch_cftr.py > data/cftr_6species.fasta`.

## Benchmark

`benchmark/` holds a simulator with a known true alignment and tree, the sum-of-pairs score, the Robinson-Foulds distance, and a script that times every stage and compares phylotool with MAFFT and IQ-TREE when they are installed:

```bash
python3 -m unittest discover -s benchmark -p 'test_*.py'
python3 benchmark/bench.py --phylotool app/build/install/phylotool/bin/phylotool --grid small --out small.csv
python3 benchmark/report.py small.csv
```

The simulated families have a known true alignment and tree, so they measure accuracy. Real data shows what phylotool does outside the simulator: the files in `data/`, and the BAliBASE 3.0 reference alignments of real proteins, which are downloaded first and not stored in the repository:

```bash
python3 benchmark/fetch_balibase.py
python3 benchmark/bench.py --phylotool app/build/install/phylotool/bin/phylotool --grid none --balibase all --out real.csv
```

## Documentation

- [docs/SDD.md](docs/SDD.md): requirements, architecture and design decisions
- [docs/uml.md](docs/uml.md): component, class and sequence diagrams
- [docs/benchmark.md](docs/benchmark.md): measured accuracy and speed
