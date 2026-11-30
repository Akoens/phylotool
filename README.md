# phylotool

phylotool is a command line tool that turns DNA or protein sequences in FASTA format into a phylogenetic tree in Newick format. It aligns the sequences, computes evolutionary distances and builds a neighbour-joining tree, and every stage is also its own subcommand, so each step can be run, inspected and benchmarked on its own. It was built for a bioinformatics course, to learn from the inside how tools such as MAFFT and IQ-TREE work.

## Contents

- [Requirements](#requirements)
- [Build, install and test](#build-install-and-test)
- [Quick start](#quick-start)
- [Usage](#usage)
- [How it works](#how-it-works)
- [Reading the output](#reading-the-output)
- [Exit codes](#exit-codes)
- [Limits](#limits)
- [Data](#data)
- [Benchmark](#benchmark)
- [Project layout](#project-layout)
- [Documentation](#documentation)

## Requirements

- Java 21
- Python 3, only for the benchmark kit in `benchmark/` (standard library only)
- MAFFT and IQ-TREE, only to compare against them in the benchmark

## Build, install and test

```bash
./gradlew installDist
export PATH="$PWD/app/build/install/phylotool/bin:$PATH"
```

`installDist` puts the start script at `app/build/install/phylotool/bin/phylotool`.

```bash
./gradlew build                                              # compile and run the Java tests
python3 -m unittest discover -s benchmark -p 'test_*.py'     # tests of the benchmark kit
```

## Quick start

From a fresh clone to a tree, for DNA and for protein:

```console
$ ./gradlew installDist
$ app/build/install/phylotool/bin/phylotool run data/bacteria_16s_2.fasta
(((LC069032.1:0.075752,HE978271.1:0.060058):0.124718,LC508803.1:0.039365):0.002775,(AJ276351.1:0.007199,X68416.1:0.008802):0.024949,NR_114581.1:0.026541);
$ app/build/install/phylotool/bin/phylotool run data/cytochrome_c.fasta
alphabet: protein (detected; use --alphabet dna to force DNA)
(((((((Homo_sapiens:0.008773,Macaca_mulatta:0.000796):0.031044,Crotalus_adamanteus:0.123909):0.017304,(Drosophila_melanogaster:0.211974,((Saccharomyces_cerevisiae:0.200556,Neurospora_crassa:0.191116):...
```

## Usage

`phylotool --help` lists the subcommands, and `phylotool <subcommand> --help` lists the options and defaults of each. Every subcommand takes `-h`/`--help`, `-V`/`--version` and `-o`/`--output <file>`: results go to stdout, or to that file. Messages go to stderr. Output longer than five lines is cut below with `...`.

### `run`: FASTA in, Newick tree out

```console
$ phylotool run data/bacteria_16s_2.fasta
(((LC069032.1:0.075752,HE978271.1:0.060058):0.124718,LC508803.1:0.039365):0.002775,(AJ276351.1:0.007199,X68416.1:0.008802):0.024949,NR_114581.1:0.026541);
```

`--alignment-out` and `--matrix-out` keep the intermediate results as files:

```console
$ phylotool run data/bacteria_16s_2.fasta --alignment-out 16s.aln.fasta --matrix-out 16s.phy -o 16s.nwk
$ head -c 120 16s.aln.fasta
>LC069032.1
----------------------------ATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGG-TAACA-GGAAGCAGCTTGC-TGC-TTTGCTGACGAGT...
$ head -3 16s.phy
6
LC069032.1 0.000000 0.135810 0.235462 0.237931 0.230523 0.236635
HE978271.1 0.135810 0.000000 0.218114 0.216037 0.216278 0.227343
```

`--bootstrap <n>` adds support values from n replicates, and `--seed` makes them reproducible:

```console
$ phylotool run data/bacteria_16s_2.fasta --bootstrap 100 --seed 1
(((LC069032.1:0.075752,HE978271.1:0.060058)100:0.124718,LC508803.1:0.039365)66:0.002775,(AJ276351.1:0.007199,X68416.1:0.008802)100:0.024949,NR_114581.1:0.026541);
```

`run` also takes `--max-gap-fraction`, `--gap-open`, `--gap-extend` and `--alphabet`, explained below.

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

The default is global alignment (Needleman-Wunsch). `--gap-open` sets the cost of the first position of a gap and `--gap-extend` the cost of each further one; equal values give linear gaps, different values switch to affine gaps (Gotoh). `--local` gives local alignment (Smith-Waterman), which needs equal gap values; `start:` gives the 1-based start of the region in each sequence.

### `msa`, `distance`, `tree`: the pipeline one stage at a time

```console
$ phylotool msa app/src/test/resources/golden/family8.fasta -o family8.aln.fasta
$ phylotool distance family8.aln.fasta -o family8.phy
$ phylotool tree family8.phy
((s0:0.003681,s5:0.021963):0.002163,(s1:0.000000,s3:0.026311):0.002833,((s2:0.000000,(s4:0.017732,s7:0.008133):0.009228):0.004330,s6:0.022071):0.020501);
```

`msa` writes aligned FASTA in input order. `distance` writes a PHYLIP matrix; `--max-gap-fraction <f>` first drops every column with more gaps than that fraction (default 1.0, nothing dropped). `tree` reads a PHYLIP matrix and writes a neighbour-joining tree. The matrix file holds 6 decimals, so a branch length can differ from `run` in the 6th decimal.

### `bootstrap`: support values for a tree from an alignment

```console
$ phylotool bootstrap family8.aln.fasta --replicates 100 --seed 1
((s0:0.003681,s5:0.021963)62:0.002163,(s1:0.000000,s3:0.026311)71:0.002832,((s2:0.000000,(s4:0.017731,s7:0.008133)86:0.009228)61:0.004330,s6:0.022070)89:0.020502);
```

`--replicates` sets the number of resampled alignments (default 100), `--seed` the random seed (default 1), and `--max-gap-fraction` works as in `distance`.

### Protein

Every subcommand that reads sequences also takes protein. `--alphabet auto` (the default) picks protein when a record holds one of the letters E, F, I, L, P or Q, which are never DNA, and says so on stderr. `--alphabet dna` or `--alphabet protein` forces the choice.

```console
$ phylotool run data/cftr_6species.fasta
alphabet: protein (detected; use --alphabet dna to force DNA)
(((Homo_sapiens:0.040373,Bos_taurus:0.056088):0.039094,Mus_musculus:0.157252):0.038816,Xenopus_laevis:0.142662,(Danio_rerio:0.389543,Squalus_acanthias:0.163247):0.048318);
$ phylotool run --alphabet dna app/src/test/resources/fasta/protein.fasta
error: record human: invalid character 'E'
```

Protein alignments score with BLOSUM62, and protein distances use the Poisson correction. The gap defaults change with the alphabet:

| | DNA | protein |
|---|---|---|
| `--gap-open` / `--gap-extend` | -2 / -2 | -11 / -1 |
| `align --local` | -2 / -2 | -8 / -8 (Smith-Waterman needs linear gaps) |

A value given on the command line always wins.

## How it works

`run` chains the stages below; each subcommand runs one of them.

1. **Read**: `FastaReader` checks every record against the DNA or protein alphabet.
2. **Align**: `ProgressiveAligner` aligns every pair (`NeedlemanWunsch`, or `Gotoh` for affine gaps), builds a UPGMA guide tree from those pairwise distances (`Upgma`), then merges the sequences profile against profile along that tree.
3. **Distances**: `DistanceCalculator` counts differing sites per pair and corrects them with Jukes-Cantor (DNA) or Poisson (protein).
4. **Tree**: `NeighborJoining` builds an unrooted tree, written as Newick by `Tree`.
5. **Support** (optional): `Bootstrap` resamples alignment columns, rebuilds the tree, and counts how often each branch comes back.

The formulas and their sources are in the Javadoc of each class and in the glossary of [docs/SDD.md](docs/SDD.md) (section 6). Section 4 of the SDD and [docs/uml.md](docs/uml.md) show the design.

## Reading the output

A Newick tree nests groups in parentheses. `(A:0.1,B:0.2)` means A and B are each other's closest relatives, with branch lengths 0.1 and 0.2: the estimated number of substitutions per site on the way to their common ancestor. The tree has three groups at the top level, which marks it as unrooted: it shows who is related to whom, not where the root lies. With bootstrap, the number after a closing parenthesis (`(A,B)95:0.3`) is the percentage of replicates that found that group; values below about 70 are weak support. Tree viewers such as FigTree, iTOL and ETE draw the file directly.

## Exit codes

| Code | Meaning | Example |
|------|---------|---------|
| 0 | success | |
| 1 | invalid input data | a character outside the alphabet, a record without a sequence, fewer than 2 sequences, distances the model cannot correct (saturated pairs) |
| 2 | invalid usage, or any other error | an unknown subcommand, option or `--alphabet` value, a positive gap penalty, `--max-gap-fraction` outside 0 to 1, an output file that cannot be written |

## Limits

- DNA: A, C, G, T or U (a file must not mix T and U), and the IUPAC ambiguity codes N, R, Y, S, W, K, M, B, D, H and V. Ambiguity codes score 0 in alignment.
- Protein: the 20 amino acids, plus B (D or N), Z (E or Q) and X (any). U, O, J and `*` are rejected. B, Z and X score with their own rows of BLOSUM62.
- Lowercase is accepted. Ambiguity codes are left out of distances.
- Detection only looks for E, F, I, L, P and Q: a protein made only of letters that are also DNA codes is read as DNA. Use `--alphabet protein` for it.
- One distance model per alphabet (Jukes-Cantor for DNA, Poisson for protein), and neighbour joining is the only tree method for the final tree.
- End gaps cost the same as internal gaps, which hurts sequences with long extensions at one end (see the BAliBASE results in [docs/benchmark.md](docs/benchmark.md)).
- Size: `run` on 100 simulated sequences of 5,000 bases took 194.50 s on a 6-core laptop. Memory for each pairwise alignment grows with length squared.

## Data

Every file in `data/` comes from a public database. The full APA references are in [docs/SDD.md](docs/SDD.md), section 7.

- `data/bacteria_16s.fasta`: 23 16S rRNA sequences (20 bacteria and 3 archaea) from NCBI RefSeq Targeted Loci (O'Leary et al., 2016). Downloaded by `python3 benchmark/fetch_16s.py > data/bacteria_16s.fasta`.
- `data/bacteria_16s_2.fasta`: 6 16S rRNA genes (*E. coli*, *P. aeruginosa*, three *Bacillus* species and *S. aureus*), five from GenBank (Sayers et al., 2024) and one from RefSeq, added by hand. The *S. aureus* record holds the IUPAC code Y.
- `data/cytochrome_c.fasta`: cytochrome c protein from 20 species (mammals, birds, reptiles, a frog, a fish, a fly, two fungi and three plants) from UniProt Swiss-Prot (The UniProt Consortium, 2025). Downloaded by `python3 benchmark/fetch_cytc.py > data/cytochrome_c.fasta`.
- `data/cftr_6species.fasta`: CFTR protein (about 1,480 residues) from 6 vertebrates (human, mouse, cow, *Xenopus*, zebrafish and spiny dogfish) from UniProt Swiss-Prot (The UniProt Consortium, 2025). Downloaded by `python3 benchmark/fetch_cftr.py > data/cftr_6species.fasta`.
- BAliBASE 3.0 (Thompson et al., 2005) is used by the benchmark but not stored here. `python3 benchmark/fetch_balibase.py` downloads it into `benchmark/work/balibase/`.

The small files under `app/src/test/resources` are written by hand for the unit tests.

## Benchmark

The benchmark uses two kinds of data. Simulated DNA families have a known true alignment and tree, so they measure accuracy and growth with size. Real data shows what phylotool does outside the simulator and catches holes: the files in `data/`, and the BAliBASE 3.0 reference alignments of real proteins.

```bash
python3 benchmark/bench.py --phylotool app/build/install/phylotool/bin/phylotool --grid small --out small.csv
python3 benchmark/fetch_balibase.py
python3 benchmark/bench.py --phylotool app/build/install/phylotool/bin/phylotool --grid none --balibase all --out real.csv
python3 benchmark/report.py small.csv
```

`--grid full` runs the whole simulated grid (about 25 minutes). Headline results from [docs/benchmark.md](docs/benchmark.md):

- On simulated DNA, phylotool's alignments stay within about 0.01 SP score of MAFFT (0.9645 against 0.9711 at 100 sequences of 5,000 bases).
- On the 217 BAliBASE protein sets, phylotool's mean SP score is 0.7128 against 0.7640 for MAFFT; it does as well or better on 28 sets, and all 217 ran without an error.
- On the real sets, phylotool's tree matches IQ-TREE's topology for both 6-taxon sets (RF 0 of 6), and differs in 10 of 40 splits for the 23 16S sequences.
- The largest simulated input, 100 sequences of 5,000 bases, takes 194.50 s for `run`.

## Project layout

```text
app/                      the Java application (Gradle subproject)
  src/main/java/nl/afkoens/phylotool/
    cli/                  picocli command classes, one per subcommand
    pipeline/             runs the stages in order for `run`
    msa/                  progressive multiple alignment
    align/                pairwise and profile alignment, scoring matrices, gap penalties
    distance/             distance models and the distance matrix
    tree/                 UPGMA and neighbour joining
    bootstrap/            column resampling and split counting
    io/                   FASTA, aligned FASTA and PHYLIP readers, writers
    model/                shared records: Sequence, Alphabet, Alignment, DistanceMatrix, Tree
  src/test/               JUnit tests, hand-made test files and golden output
benchmark/                Python benchmark kit: simulator, scores, fetch scripts, report
data/                     real datasets from NCBI and UniProt
docs/                     SDD, UML diagrams and benchmark report
```

## Documentation

- [docs/SDD.md](docs/SDD.md): requirements, architecture, design decisions and references
- [docs/uml.md](docs/uml.md): component, class and sequence diagrams
- [docs/benchmark.md](docs/benchmark.md): measured accuracy and speed
- [docs/analysis.md](docs/analysis.md): where the tool can improve, what it leaves out, and a simplification audit
