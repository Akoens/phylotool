# Software Design Document

Open work is tracked as GitHub issues and milestones, not in this file.

## 1. Project overview

### 1.1 Description

`phylotool` is a command line tool written in Java. It takes DNA sequences in
FASTA format, aligns them (pairwise and multiple), computes evolutionary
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
4. A video about an OOP concept (planned topic: polymorphism through the
   Strategy pattern, using the scoring, gap and distance models).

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
| yes    | 9 One command pipeline        | no intermediate files yet         |
| yes    | 10 Usable CLI                 | `--help`, stdout/stderr split     |
| no     | 3 Local alignment             |                                   |
| no     | 4 Affine gap penalties        | linear gaps only in MVP           |
| no     | 8 Bootstrap support           |                                   |
| no     | 11 Protein support            |                                   |

Out of the MVP on purpose: stories 3, 4, 8 and 11. All of them extend a
working pipeline and none is needed for a first FASTA-to-tree result.

Post-MVP priority order (suggested): 4 Affine gaps, then 8 Bootstrap, then 3
Local alignment, then 11 Protein. Affine gaps improve MSA quality and are
already described in 4.1, bootstrap is the most visible extra on a tree, local
alignment does not feed the pipeline, and protein is the largest change.

### 1.5 Timeline

Deadline: 17 November 2026.

| Milestone                   | Due    | Contents                                       |
|-----------------------------|--------|------------------------------------------------|
| M1 Design and foundations   | 1 Nov  | SDD, UML, test plan, CI, CLI skeleton, story 1 |
| M2 Core algorithms          | 6 Nov  | Stories 2, 6, 7                                |
| M3 MVP pipeline             | 10 Nov | Stories 5, 9, 10                               |
| M4 Extras, benchmark, video | 14 Nov | Story 4 and 8 or 3, benchmark, video, README   |
| Submission                  | 17 Nov | Buffer and final pass                          |

## 2. Requirements

### 2.1 Functional requirements (user stories)

**1. Read sequences from FASTA** (IO)
As a researcher, I want to load sequences from a FASTA file, so that I can
analyse my own data.

- AC: multi-record FASTA is parsed into id + sequence pairs.
- AC: a malformed or empty file gives a clear error and a non-zero exit code.
- AC: sequences are validated as DNA (A, C, G, T/U, N); anything else is
  rejected with a message naming the record and the offending character.
- AC: lowercase is accepted and normalised to uppercase.
- AC: a file mixing T and U is rejected with an error. A file with only U is
  converted to T internally.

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

- AC: outputs the best local alignment, its score and start positions.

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
- AC: the guide tree is built with UPGMA from pairwise NW distances; sequences
  are then merged progressively along that tree (ADR-4).
- AC: quality is checked on simulated DNA families with a known true
  alignment (sum-of-pairs score against the truth, section 5.2).

**6. Distance matrix** (Distance)
As a researcher, I want pairwise evolutionary distances computed from an
alignment (Jukes-Cantor), so that I can build a tree from them.

- AC: outputs a symmetric matrix with a zero diagonal, in PHYLIP format.
- AC: saturated pairs (p >= 0.75, distance undefined) are reported, not
  silently dropped.
- AC: by default each pair ignores the columns where either sequence has a
  gap (pairwise deletion). Positions with N are ignored in the same way.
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

**11. Protein support** (IO, Align, Distance) - post-MVP
As a researcher, I want to analyse protein sequences, so that I can study
distantly related genes where DNA is too diverged.

- AC: protein is detected or set with an option.
- AC: substitution matrix can be chosen (e.g. BLOSUM62).
- AC: distance model suited to proteins (e.g. Poisson correction).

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
  few minutes on a laptop. Pairwise alignment uses O(n*m) memory, so this
  limit is documented rather than worked around. The benchmark (5.2) measures
  the actual runtime growth.
- **Extensibility:** protein support (story 11) must not change the Align
  package (ADR-1).
- **Maintainability:** every story has tests written before its code (ADR-3).

## 3. Architecture

### 3.1 Technology and dependencies

- Java 21, Gradle (Kotlin DSL), base package `nl.afkoens.phylotool`.
- picoCLI for the command line.
- JUnit Jupiter for tests.

### 3.2 Components

1. Cli: one picoCLI subcommand class per component below (`align`, `msa`,
   `distance`, `tree`, `bootstrap`, `run`), plus the top-level command.
2. IO: FASTA/PHYLIP/Newick reading and writing, `Alphabet`, `Sequence`.
3. Align: pairwise alignment, `ScoringMatrix`, gap models.
4. MSA: guide tree and progressive alignment.
5. Distance: distance models and the gap-column filter.
6. Tree: UPGMA, neighbour joining, Newick output.
7. Bootstrap: column resampling and split counting.
8. Pipeline: runs the stages in order.

Dependencies point one way: Cli depends on Pipeline, Pipeline on the
components, MSA on Align and Tree, and everything on IO's data types.

Data flow: FASTA file, then `List<Sequence>`, then `Alignment`, then
`DistanceMatrix`, then `Tree`, then Newick text.

### 3.3 Architectural decision record

Architectural decisions are kept here as they are made.

**ADR-1: DNA first, protein later, scoring matrix from the start.**
Decision: the MVP supports DNA only. Alignment is scored through a
`ScoringMatrix` over an `Alphabet` abstraction in IO. Consequence: protein
(story 11) adds an alphabet, a matrix and a distance model, and does not change
the Align algorithms.

**ADR-2: picoCLI for the command line.**
Decision: use picoCLI for subcommands, options and help (story 10). Each
component gets its own subcommand class.

**ADR-3: test driven development.**
Decision: test cases are written before the code they cover (see 1.2).

**ADR-4: UPGMA guide tree for progressive MSA.**
Decision: the MSA guide tree is built from pairwise NW distances with UPGMA;
sequences are merged along it, profile against profile. Alternative considered:
aligning in input order, which is simpler but gives worse results.
Consequence: Tree contains both UPGMA and neighbour joining.

**ADR-5: Strategy pattern for models.**
Decision: gap penalty, distance model and scoring are interfaces with one
implementation each in the MVP. Consequence: affine gaps (story 4) and protein
distances (story 11) are new implementations, and the pattern is the topic of
the OOP video.

### 3.4 UML

Suggestion: write the diagrams in Mermaid inside `docs/`, since GitHub renders
them and they stay in version control. Three diagrams are enough:

1. Component diagram of the eight components and their dependencies (3.2).
2. Class diagram of the core types (`Sequence`, `Alphabet`, `ScoringMatrix`,
   `Alignment`, `DistanceMatrix`, `Tree`) and the Strategy interfaces.
3. Sequence diagram of the `run` pipeline.

TBD: the diagrams themselves (milestone M1).

## 4. Detailed design

### 4.1 Sequence alignment

Pairwise Sequence Alignment (PSA) is split up in two styles, global and local
alignment. Global alignment implements the Needleman-Wunsch algorithm and local
alignment the Smith-Waterman algorithm. Both score with a `ScoringMatrix`.
Gotoh's gap-open/gap-extend penalties will be built in with CLI options to
specify the penalty values, using the Strategy pattern (ADR-5).

## 5. Test cases

### 5.1 Test plan

- One test class per story, derived from its acceptance criteria and written
  before the implementation.
- Expected values come from textbook examples (for example the Needleman-Wunsch
  example on Wikipedia), from small cases computed by hand, and from output of
  MAFFT and IQ-TREE on the same input.
- Larger outputs (alignments, Newick) are compared against golden files in
  `app/src/test/resources`.
- GitHub Actions runs `./gradlew build` on every push.

### 5.2 Benchmark

- **Accuracy:** simulate DNA families with a known tree and known indels, run
  the MSA, and compute the sum-of-pairs score against the true alignment. Run
  MAFFT on the same data for comparison.
- **Tree quality:** compare the resulting tree against the true tree with the
  Robinson-Foulds distance, and against an IQ-TREE tree on the same alignment.
- **Speed:** time each stage while growing the number and length of sequences,
  and report how runtime grows.

TBD: the simulation script and result tables (milestone M4).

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
4x4 match/mismatch table; protein uses BLOSUM62. `ScoringMatrix` in Align.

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

**Newick**
A text format for trees using nested parentheses, e.g. `(A:0.1,B:0.2,C:0.3);`.

**Bootstrapping**
Resampling alignment columns with replacement, rebuilding the tree, and
counting how often each split reappears, to estimate support per branch.

## 7. References

**General terminology**

- <https://en.wikipedia.org/wiki/Sequence_alignment>
- <https://en.wikipedia.org/wiki/Needleman%E2%80%93Wunsch_algorithm>
- <https://en.wikipedia.org/wiki/Smith%E2%80%93Waterman_algorithm>
- <https://en.wikipedia.org/wiki/Algorithmic_paradigm>
- <https://en.wikipedia.org/wiki/MAFFT>

**Benchmark reference sets for MSA**

BAliBASE is protein-only, so it is not used for the DNA MVP. It becomes
relevant with story 11.

- <https://bioinformaticshome.com/tools/msa/descriptions/BAliBASE.html>
- <https://bigest-icube.fr/balibase/BAliBASE_R9/>
