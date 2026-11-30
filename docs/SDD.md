# Software Design Document

## 1. Project overview

### 1.1 Description

`phylotool` is a command line tool written in Java. It takes DNA or protein
sequences in FASTA format, aligns them (pairwise and multiple), computes evolutionary
distances and builds a phylogenetic tree, which it writes in Newick format.
Every step is also available as its own subcommand, so each stage of the
pipeline can be run, inspected and benchmarked separately.

### 1.2 Goal definition

**Why am I making this project?**
This project is for my bioinformatics bachelor's course on building Java
applications. I am making it to gain a deeper understanding of the inner
workings of tools such as MAFFT and IQ-TREE and the algorithms they use: how
they analyse genetic data to discern similarity.

**Who is this project for?**
First and foremost this is a graded project. I am creating it as proof of my
qualifications as a bioinformatics student and programmer. If it gets used
outside its educational context it would be by bioinformaticians and code-savvy
researchers working on phylogenetics.

**What makes this project valuable?**
Similar to libraries such as BioJava and htsjdk, or tools such as MAFFT, this
project allows the user to read and process biological data to further their
research. Unlike those libraries it is a CLI tool that runs locally or on a
server.

**How am I approaching this project?**
Test driven development (TDD): check what is needed and acceptable, write the
test cases, and only then write the code (ADR-3).

### 1.3 Course deliverables

The course requires:

1. A working tool (the MVP below).
2. An analysis and benchmark of the tool (section 5.2).
3. UML diagrams (section 3.4).
4. A video about an OOP concept, made separately from this project.

### 1.4 Scope and MVP

Goal of the MVP: one command goes from a DNA FASTA file to a Newick tree.

**DNA first, protein later.** The MVP handles DNA only, but alignment is scored
through a `ScoringMatrix` over an `Alphabet` from the start (ADR-1). Protein
then needs a new alphabet, a BLOSUM62 matrix and a protein distance model, and
nothing in Align changes.

| In MVP | Story                         | Reduced to                        |
|--------|-------------------------------|-----------------------------------|
| yes    | 1 Read FASTA                  | DNA only                          |
| yes    | 2 Global alignment            | scoring matrix, linear gaps       |
| yes    | 5 Multiple sequence alignment | progressive MSA, UPGMA guide tree |
| yes    | 6 Distance matrix             | Jukes-Cantor, gap-column filter   |
| yes    | 7 Build a tree                | neighbour joining, Newick output  |
| yes    | 9 One command pipeline        | intermediate files optional       |
| yes    | 10 Usable CLI                 | `--help`, stdout/stderr split     |
| no     | 3 Local alignment             |                                   |
| no     | 4 Affine gap penalties        | linear gaps only in MVP           |
| no     | 8 Bootstrap support           |                                   |
| no     | 11 Protein support            |                                   |

Delivered after the MVP: stories 3 (local alignment), 4 (affine gap penalties),
8 (bootstrap support) and 11 (protein support).

Out of the MVP on purpose: stories 3, 4, 8 and 11. All of them extend a
working pipeline and none is needed for a first FASTA-to-tree result.

Post-MVP priority order (suggested): 4 Affine gaps, then 8 Bootstrap, then 3
Local alignment, then 11 Protein. Affine gaps improve MSA quality and are
already described in 4.1, bootstrap is the most visible extra on a tree, local
alignment does not feed the pipeline, and protein is the largest change.

## 2. Requirements

### 2.1 Functional requirements (user stories)

**1. Read sequences from FASTA** (IO)
As a researcher, I want to load sequences from a FASTA file, so that I can
analyse my own data.

- AC: multi-record FASTA is parsed into id + sequence pairs. The id is the
  first word of the header line; a repeated id is rejected.
- AC: a malformed or empty file gives a clear error and a non-zero exit code.
- AC: sequences are validated as DNA: A, C, G, T/U and the IUPAC ambiguity
  codes (N, R, Y, S, W, K, M, B, D, H, V). Anything else is rejected with a
  message naming the record and the offending character.
- AC: lowercase is accepted and normalised to uppercase.
- AC: a file mixing T and U is rejected with an error. A file with only U is
  converted to T internally.
- AC: `align`, `msa` and `run` need at least 2 records and reject a file with
  fewer as invalid input.

**2. Pairwise global alignment** (Align)
As a researcher, I want to globally align two sequences (Needleman-Wunsch), so
that I can see how similar they are end to end.

- AC: outputs the alignment and its score.
- AC: scoring uses a `ScoringMatrix` and a linear gap penalty. Defaults for
  DNA: match +2, mismatch -1, gap -2.
- AC: ties in the traceback are resolved in a fixed order (diagonal, then up,
  then left), so output is deterministic.

**3. Pairwise local alignment** (Align)
As a researcher, I want to locally align two sequences (Smith-Waterman), so
that I can find conserved regions in otherwise divergent sequences.

- AC: outputs the best local alignment, its score and start positions
  (1-based). A score of 0 gives an empty alignment with start positions 0.
- AC: linear gaps only: gap open and gap extend must be equal, otherwise it is
  a usage error.
- AC: ties are resolved in a fixed order: diagonal, then up, then left; among
  equally high cells the one with the smallest row, then column, is used.

**4. Configurable gap penalties** (Align, Cli)
As a researcher, I want to choose linear or affine (Gotoh) gap penalties from
the command line, so that I can tune alignments to my data.

- AC: options for gap open and gap extend; defaults apply when omitted.
- AC: invalid values (e.g. positive penalties) are rejected with a message.

**5. Multiple sequence alignment** (MSA)
As a researcher, I want to align three or more sequences, so that I can
compare a whole gene family at once.

- AC: output is an aligned FASTA where all rows have equal length.
- AC: removing the gaps from each output row gives back the input sequence.
- AC: the guide tree is built with UPGMA from the p-distances of all pairwise
  alignments; sequences are then merged progressively along that tree
  (ADR-4).
- AC: quality is checked on simulated DNA families with a known true
  alignment (sum-of-pairs score against the truth, section 5.2).

**6. Distance matrix** (Distance)
As a researcher, I want pairwise evolutionary distances computed from an
alignment (Jukes-Cantor), so that I can build a tree from them.

- AC: outputs a symmetric matrix with a zero diagonal, in relaxed PHYLIP
  format: ids are written in full, not cut or padded to 10 characters.
- AC: saturated pairs (p >= 0.75, distance undefined) are reported, not
  silently dropped.
- AC: by default each pair ignores the columns where either sequence has a
  gap (pairwise deletion). Positions with an ambiguity code are ignored in the
  same way.
- AC: `--max-gap-fraction <f>` first removes every alignment column whose gap
  fraction is above `f`. The default is 1.0 (nothing removed).

**7. Build a tree** (Tree)
As a researcher, I want a phylogenetic tree built from a distance matrix
(neighbour joining), so that I can see how my sequences are related.

- AC: output is a Newick string readable by common viewers (e.g. FigTree).
- AC: the tree is unrooted and written with a trifurcation at the top. Negative
  branch lengths from neighbour joining are set to 0.
- AC: sequence ids with spaces or Newick special characters `()[]:;,'` are
  quoted.
- AC: ties in the join choice are resolved by lowest index, so output is
  deterministic.

**8. Bootstrap support** (Bootstrap)
As a researcher, I want bootstrap support values on tree branches, so that I
can judge how reliable each split is.

- AC: number of replicates is configurable; support is written into the Newick.
- AC: a seed option makes runs reproducible.
- AC: a replicate resamples alignment columns with replacement, recomputes the
  distances, rebuilds the tree, and counts how often each split of the
  original tree appears.
- AC: support is written as the label of the internal node below each edge, as
  a percentage rounded to a whole number.
- AC: a replicate whose distances are saturated is skipped and the number of
  skipped replicates is reported on stderr; support is counted over the
  replicates that ran. When every replicate is skipped, the input is rejected.

**9. One command pipeline** (Pipeline, Cli)
As a researcher, I want to go from FASTA to a tree in one command, so that I
can script and run it on a server without manual steps.

- AC: runs IO, MSA, Distance, Tree (and Bootstrap if requested) in order.
- AC: intermediate results can optionally be written to files.
- AC: stops at the first failing step with a clear message.

**10. Usable CLI** (Cli)
As a user, I want `--help` and per-subcommand help, so that I can learn the
tool without reading the source.

- AC: each subcommand documents its options and defaults.
- AC: results go to stdout or `-o <file>`, errors to stderr.
- AC: exit code 0 on success, 1 on invalid input data, 2 on invalid usage.

**11. Protein support** (IO, Align, Distance, Cli) - post-MVP
As a researcher, I want to analyse protein sequences, so that I can study
distantly related genes where DNA is too diverged.

- AC: protein is detected or set with an option (ADR-9). `--alphabet` takes
  `auto` (the default), `dna` or `protein`, on every subcommand that reads
  sequences. `auto` picks protein when a record holds E, F, I, L, P or Q, and
  says so on stderr; it stays silent for DNA.
- AC: the protein alphabet is the 20 amino acids with the ambiguity codes B
  (D or N), Z (E or Q) and X (any). U, O, J and `*` are rejected. The T/U rule
  of story 1 applies to DNA only.
- AC: protein alignments score with BLOSUM62, including its rows for B, Z
  and X.
- AC: the default gap penalties follow the alphabet: -11 / -1 for protein
  (BLAST's standard with BLOSUM62), and -8 / -8 for a local protein
  alignment, because Smith-Waterman needs linear gaps. DNA keeps -2 / -2. A
  value given on the command line always wins.
- AC: protein distances use the Poisson correction, d = -ln(1 - p),
  saturated when every compared site differs.
- AC: DNA output does not change (`GoldenTest`).

### 2.2 Non-functional requirements

- **Correctness:** pairwise alignments match hand-computed textbook examples;
  MSA quality is measured against simulated truth (story 5).
- **Reproducibility:** the same input and options give identical output;
  seeded runs are identical (story 8), and tie-breaking is fixed.
- **Interoperability:** FASTA, PHYLIP and Newick are readable by common tools
  (stories 5, 6, 7).
- **Usability:** clear errors, non-zero exit codes, stdout/stderr split
  (stories 1, 9, 10).
- **Portability:** runs on Java 21, locally and on a server, without a GUI.
- **Performance:** handles up to 100 sequences of up to 5,000 bases within a
  few minutes on a laptop. Measured: `run` on 100 simulated sequences of 5,000
  bases takes 194.50 s on a 6-core laptop (see 5.2). Pairwise alignment keeps
  an O(n*m) traceback, so memory grows with length squared; this limit is
  documented rather than worked around. The benchmark (5.2) measures the
  runtime growth.
- **Extensibility:** protein support (story 11) must not change the Align
  algorithms (ADR-1). This held: protein added `Blosum62` and
  `ScoringMatrix.of` to Align, and `NeedlemanWunsch`, `Gotoh`,
  `SmithWaterman` and `ColumnScores` did not change.
- **Maintainability:** every story has tests written before its code (ADR-3).

## 3. Architecture

### 3.1 Technology and dependencies

- Java 21, Gradle (Kotlin DSL), base package `nl.afkoens.phylotool`.
- picoCLI 4.7.7 for the command line.
- JUnit Jupiter 6.0.1 for tests.
- Python 3, standard library only, for the benchmark kit in `benchmark/`.

### 3.2 Components

One package per component, under `nl.afkoens.phylotool`:

1. `cli`: `App` (the top-level command), one subcommand class per stage
   (`AlignCommand`, `MsaCommand`, `DistanceCommand`, `TreeCommand`,
   `BootstrapCommand`, `RunCommand`), and the shared options `OutputOption`,
   `GapOptions`, `MaxGapFractionOption` and `AlphabetOption`.
2. `model`: the immutable data types every component shares: `Sequence`,
   `Alphabet`, `Alignment`, `DistanceMatrix`, `Tree` (which writes Newick),
   and `InvalidInputException` for bad input data.
3. `io`: `ReaderTemplate` with `FastaReader`, `AlignedFastaReader` and
   `PhylipReader`; `Writers` for aligned FASTA and PHYLIP.
4. `align`: `ScoringMatrix` with `MatchMismatch` and `Blosum62`; `GapPenalty` with
   `LinearGap` and `AffineGap`; `ProfileAligner` with `NeedlemanWunsch` and
   `Gotoh`; `SmithWaterman`; `ColumnScores`, the profile column scores both
   global aligners share.
5. `msa`: `ProgressiveAligner`.
6. `distance`: `DistanceModel` with `JukesCantor` and `Poisson`, and `DistanceCalculator`
   with the gap-column filter.
7. `tree`: `Upgma` and `NeighborJoining`.
8. `bootstrap`: `Bootstrap` (column resampling) and `Splits` (split
   counting).
9. `pipeline`: `Pipeline`, which runs the stages in order.

Dependencies point one way. Cli depends on IO and on the component each
subcommand runs: `run` goes through Pipeline, and the stage subcommands call
their own component directly. Pipeline depends on MSA, Distance and Tree. MSA
depends on Align and Tree. Bootstrap receives its tree builder as a function,
so it depends on Model only. Every component depends on Model, and Model
depends on nothing.

Data flow: FASTA file, then `List<Sequence>`, then `Alignment`, then
`DistanceMatrix`, then `Tree`, then Newick text.

### 3.3 Architectural decision record

Architectural decisions are kept here as they are made.

**ADR-1: DNA first, protein later, scoring matrix from the start.**
Decision: the MVP supports DNA only. Alignment is scored through a
`ScoringMatrix` over an `Alphabet` abstraction in Model. Consequence: protein
(story 11) added an alphabet (`Alphabet.PROTEIN`), a matrix (`Blosum62`) and a
distance model (`Poisson`), and did not change the Align algorithms. An `Alphabet` carries its own ambiguity codes, because
the IUPAC codes for protein differ from those for DNA.

**ADR-2: picoCLI for the command line.**
Decision: use picoCLI for subcommands, options and help (story 10). Each
component gets its own subcommand class.

**ADR-3: test driven development.**
Decision: test cases are written before the code they cover (see 1.2).

**ADR-4: UPGMA guide tree for progressive MSA.**
Decision: the MSA guide tree is built from pairwise alignment distances with UPGMA;
sequences are merged along it, profile against profile. Alternative considered:
aligning in input order, which is simpler but gives worse results.
Consequence: Tree contains both UPGMA and neighbour joining. `Upgma` only
builds the topology of the guide tree, so its branch lengths stay 0.

**ADR-5: Strategy pattern for models.**
Decision: gap penalty, distance model and scoring are interfaces with one
implementation each in the MVP. Algorithms receive them through the
constructor. Consequence: affine gaps (story 4) and protein distances (story
11) are new implementations; `AffineGap` was added this way. The command
line always builds an `AffineGap`; equal open and extend values make it a
linear gap, and `ProfileAligner.of` then picks `NeedlemanWunsch` (ADR-8).
`LinearGap` stays for code that wants a single gap value.

**ADR-6: Template Method for file readers.**
Decision: `ReaderTemplate` fixes the order of every read: load the file, parse
its structure, validate its content. `FastaReader`, `AlignedFastaReader` and
`PhylipReader` fill in the two steps. Consequence: every reader reports a
missing file the same way, and a new format is one subclass.

**ADR-7: benchmark kit in standard-library Python.**
Decision: the benchmark simulates DNA families with a known true alignment and
tree, scores phylotool against that truth, and adds the real sets in `data/`
(two 16S rRNA sets and one cytochrome c protein set) for timing and a sanity
check. It uses only the Python standard
library. Alternative considered: a Java benchmark harness, which would not
need Python but makes calling MAFFT and IQ-TREE and writing CSV more work.
Consequence: accuracy numbers come from simulated data only, because only
there the truth is known.

**ADR-8: Gotoh as a separate aligner behind `ProfileAligner`.**
Decision: affine gaps get their own `Gotoh` class with three states per cell.
`ProfileAligner.of` picks `NeedlemanWunsch` when gap open equals gap extend,
and `Gotoh` otherwise. Alternative considered: one aligner that always keeps
three states. Consequence: linear gaps keep the faster single-state path, and
their output stays byte-identical to the golden files.

Why separate classes and no shared base class: the aligners share what they
have in common through composition, not inheritance. `NeedlemanWunsch` and
`Gotoh` both implement the `ProfileAligner` interface and both use
`ColumnScores` for column scores and for rebuilding the aligned rows. What is
left in each class is the dynamic programming itself, and that is exactly
where they differ: one score per cell against three, a different recurrence,
and a different traceback. An abstract base class would hold nothing but empty
hooks for those parts. `SmithWaterman` does not implement `ProfileAligner` at
all: it aligns two plain sequences, not profiles, and its result also holds
start positions, so it cannot stand in where a global profile aligner is
expected. Keeping the classes apart also lets each one be tested on its own
(for example `GotohTest` checks that `Gotoh` with equal gap values gives the
same score as `NeedlemanWunsch`).

**ADR-9: alphabet detection with an override.**
Decision: `--alphabet auto|dna|protein`, default `auto`. Detection picks
protein when any record holds one of E, F, I, L, P or Q: these letters are
amino acids but never DNA bases or IUPAC nucleotide codes. A detected protein
is reported on stderr. The readers take the alphabet, or `null` to detect it,
and report which one they used. Alternatives considered: a `--protein` flag
only, which makes every protein run longer to type, and detection only, which
gives no way out when it guesses wrong. Consequence: a DNA file with a typo
such as X stays DNA and is rejected as before; a protein made only of letters
that are also DNA codes is read as DNA unless `--alphabet protein` is given.
Each `DistanceModel` names its alphabet, so the ambiguity codes left out of
distances always match the model.

### 3.4 UML

Find the diagrams as a Mermaid file in [docs/uml.md](uml.md), since GitHub
renders them and they stay in version control.

## 4. Detailed design

### 4.1 Sequence alignment

Pairwise alignment comes in two styles. Global alignment aligns two sequences
end to end: `NeedlemanWunsch` for linear gaps, `Gotoh` for affine gaps. Local
alignment finds the best-scoring region: `SmithWaterman`, linear gaps only.
All three score residue pairs with a `ScoringMatrix` and gaps with a
`GapPenalty` (ADR-5).

The global aligners align profiles: lists of equal-length gapped rows. A plain
pairwise alignment is the case of two profiles of one row each, and the
progressive MSA merges larger profiles along the guide tree. `ColumnScores`
turns each profile column into symbol counts once, so a column pair scores
the sum over symbol pairs of count times count times pair score, divided once
by the number of row pairs. A column against a gap costs the gap penalty times
the fraction of its rows that hold a residue. Ties resolve in a fixed order
(diagonal, then up, then left; in Gotoh M, then X, then Y), so output is
deterministic.

The aligners keep only two rows of scores and one traceback byte per cell.
The pairwise alignments that feed the guide tree run in parallel; each pair
writes only its own two cells of the distance matrix.

Profile symbols must be ASCII; the readers guarantee this, and the aligners
reject anything else.

### 4.2 Command line contract

Every subcommand takes one input file and writes its result to stdout, or to
the file given with `-o`/`--output`. Messages go to stderr. Every subcommand
has `-h`/`--help` and `-V`/`--version`.

| Subcommand | Input | Output | Options (default) |
|------------|-------|--------|-------------------|
| `run` | DNA or protein FASTA | Newick | `--alignment-out <file>`, `--matrix-out <file>`, `--max-gap-fraction` (1.0), `--gap-open`, `--gap-extend`, `--alphabet` (auto), `--bootstrap` (0, none), `--seed` (1) |
| `align` | DNA or protein FASTA, first two records | aligned FASTA of 2 records; `score:` on stderr, plus `start:` with `--local` | `--gap-open`, `--gap-extend`, `--alphabet` (auto), `--local` |
| `msa` | DNA or protein FASTA | aligned FASTA in input order | `--gap-open`, `--gap-extend`, `--alphabet` (auto) |
| `distance` | aligned FASTA | PHYLIP distance matrix (Jukes-Cantor for DNA, Poisson for protein) | `--max-gap-fraction` (1.0), `--alphabet` (auto) |
| `tree` | PHYLIP distance matrix | Newick (neighbour joining) | none |
| `bootstrap` | aligned FASTA | Newick with support values | `--replicates` (100), `--seed` (1), `--max-gap-fraction` (1.0), `--alphabet` (auto) |

Gap defaults: -2 / -2 for DNA; -11 / -1 for protein, and -8 / -8 for
`align --local` on protein (story 11).

Exit codes: 0 on success; 1 on invalid input data (`InvalidInputException`,
for example a character outside the alphabet or saturated distances); 2 on invalid
usage (picoCLI's `ParameterException`, for example an unknown option, a
positive gap penalty or `--max-gap-fraction` outside 0 to 1) and on any other
error, such as an output file that cannot be written.

Chaining the stage subcommands (`msa`, then `distance`, then `tree`) passes
the distances through a PHYLIP file with 6 decimals. Branch lengths can then
differ from `run` in the 6th decimal; the topology is the same.

## 5. Test cases

### 5.1 Test plan

- Tests are derived from the acceptance criteria and written before the
  implementation (ADR-3). The JUnit test classes under `app/src/test/java`:
  `FastaReaderTest`, `AlignedFastaReaderTest` and `PhylipReaderTest` (IO);
  `ScoringTest`, `GotohTest`, `SmithWatermanTest`, `ColumnScoresTest` and
  `Blosum62Test` (Align); `AlphabetTest` (Model); `DistanceTest` and
  `PoissonTest`;
  `BootstrapTest`; `PipelineTest` and `PipelineRunTest` (the stages and
  Pipeline); `SubcommandTest` (every subcommand, options and exit codes);
  `GoldenTest`; and `RealDataTest` (the pipeline on a real 16S set and on the
  cytochrome c protein set).
- Expected values come from textbook examples (for example the
  Needleman-Wunsch and Smith-Waterman examples on Wikipedia) and from small
  cases computed by hand.
- `GoldenTest` compares the full `run` output for `golden/family8.fasta`
  against the alignment (`family8.aln.fasta`), matrix (`family8.phy`) and tree
  (`family8.nwk`) pinned in `app/src/test/resources/golden`.
- The benchmark kit has its own unit tests in `benchmark/test_kit.py`, and
  compares phylotool with MAFFT and IQ-TREE on the same data (5.2).
- GitHub Actions (`.github/workflows/build.yml`) runs `./gradlew build` on
  every push and pull request.

### 5.2 Benchmark

- **Accuracy:** simulate DNA families with a known tree and known indels, run
  the MSA, and compute the sum-of-pairs score against the true alignment. Run
  MAFFT on the same data for comparison.
- **Tree quality:** compare the resulting tree against the true tree with the
  Robinson-Foulds distance, and against an IQ-TREE tree on the same alignment.
- **Speed:** time each stage while growing the number and length of sequences,
  and report how runtime grows.
- **Real data:** time every set in `data/`, DNA and protein, and compare its
  tree with IQ-TREE's under the same model (Jukes-Cantor for DNA, Poisson for
  protein).

The measured results are in [docs/benchmark.md](benchmark.md).

## 6. Glossary

An overview of terminology relevant for this codebase and how these terms relate
to said codebase.

**Needleman-Wunsch (NW)**
A method for pairwise alignment, also called global alignment, utilizing DP to
score two sequences based on similarity.

**Smith-Waterman (SW)**
The local variant of NW: scores may not drop below zero, so the best scoring
region of two sequences is found instead of the full-length alignment.

**Scoring matrix**
A table giving the score for aligning each pair of symbols. For DNA it is a
4x4 match/mismatch table (`MatchMismatch`); protein uses BLOSUM62
(`Blosum62`). `ScoringMatrix` in Align.

**Sequence Profiles**
A column-wise summary of an alignment: for each position, how often each symbol
occurs. Progressive MSA aligns a profile against a profile or a single
sequence.

**Linear Gap**
A gap penalty where every gap position costs the same, so a gap of length k
costs k times the penalty.

**Affine Gap Penalties**
A gap penalty with a high cost to open a gap and a lower cost to extend it, so
one long gap is cheaper than many short ones.

**Gotoh**
The algorithm that computes alignments with affine gap penalties in O(n*m)
time, using three DP matrices.

**Guide tree**
The tree that decides in which order sequences are merged in a progressive
MSA. Here built with UPGMA.

**UPGMA**
A clustering method that repeatedly joins the two closest groups and assumes a
constant rate of evolution.

**Neighbour joining (NJ)**
A distance-based tree method that does not assume a constant rate, and gives an
unrooted tree.

**Jukes-Cantor**
A DNA substitution model in which every base changes to every other at the same
rate. Distance d = -3/4 ln(1 - 4p/3) for p the fraction of differing sites.
Undefined for p >= 0.75 (saturation).

**BLOSUM62**
A protein substitution matrix (Henikoff and Henikoff 1992): log-odds scores
for each amino acid pair, counted in conserved blocks of proteins with at most
62 % identity. Identical rare residues score high (W/W 11), common or similar
swaps score near 0. `Blosum62` in Align.

**Poisson correction**
A protein distance that corrects the fraction of differing sites p for
multiple substitutions at one site: d = -ln(1 - p). Undefined for p = 1
(saturation). `Poisson` in Distance.

**Newick**
A text format for trees using nested parentheses, e.g. `(A:0.1,B:0.2,C:0.3);`.

**Bootstrapping**
Resampling alignment columns with replacement, rebuilding the tree, and
counting how often each split reappears, to estimate support per branch.

**Template Method**
A design pattern where a base class fixes the steps of an algorithm and
subclasses fill in some of them. `ReaderTemplate` fixes load, parse, validate
(ADR-6).

**Strategy**
A design pattern where an algorithm receives a replaceable part as an object
behind an interface. `ScoringMatrix`, `GapPenalty` and `DistanceModel` are
strategies (ADR-5).

**Sum-of-pairs score (SP)**
The fraction of residue pairs aligned in the true alignment that a test
alignment also aligns; 1 means every true pair is found. Used in the
benchmark.

**Robinson-Foulds distance (RF)**
The number of splits found in only one of two trees with the same leaves; 0
means the same topology. Divided by its maximum, 2 × (leaves − 3), it compares
trees of different sizes.

## 7. References

### General terminology

- <https://en.wikipedia.org/wiki/Sequence_alignment>
- <https://en.wikipedia.org/wiki/Needleman%E2%80%93Wunsch_algorithm>
- <https://en.wikipedia.org/wiki/Smith%E2%80%93Waterman_algorithm>
- <https://en.wikipedia.org/wiki/Algorithmic_paradigm>
- <https://en.wikipedia.org/wiki/MAFFT>

### Benchmark reference sets for MSA

BAliBASE is protein-only, so it is not used for the DNA MVP. It becomes
relevant with story 11.

- <https://bioinformaticshome.com/tools/msa/descriptions/BAliBASE.html>
- <https://bigest-icube.fr/balibase/BAliBASE_R9/>
- <https://bigest-icube.fr/balibase/BalibaseDownload>

The UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in 2025. Nucleic Acids Research, 53(D1), D609–D617. https://doi.org/10.1093/nar/gkae1010
