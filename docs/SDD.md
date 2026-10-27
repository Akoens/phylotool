# Software Design Document

## 1. Project overview

### 1.1 Description

TBD: one paragraph. A command line tool that takes DNA sequences in FASTA
format and produces a phylogenetic tree in Newick format.

### 1.2 Goal definition

**Why am i making this project?**
This project is for my bioinformatics bachelors course on building java
applications. I am making this project to gain a deeper understanding of
the inner workings of tools such as MAFFT and IQ-Tree and the algorithms
these tools use. How they analyse genetic data to discern similarity,

**Who is this project for?**
First and foremost this is a graded project. I am creating this project as
proof of my qualifications as a bioinformatics student and programmer. If
this project actually gets used outside it's educational context it would be
for bio-informaticians and or code savvy researchers working on phylogenetics.

**What makes this project valuable?**
Similar to libraries such as BioJava and htsjkd, or tools MAFFT, this project
will allow the user to read and process biological data to further their
research needs. But unlike the libraries/tools this is a cli tool that can be
run on local or servers.

**How am i approaching this project**
This project will implement test driven development (TDD) as a way to slow
down and think about the development and code to be written. Check what is
needed and acceptable and only after writing test cases will actual code be
written.

### 1.3 Scope and MVP

Goal of the MVP: one command goes from a DNA FASTA file to a Newick tree.

**DNA first, protein later.** The MVP handles DNA only. Protein support is a
separate later story; it adds an alphabet, substitution matrices (BLOSUM62) and
a protein distance model, none of which the MVP needs. The sequence type is
kept behind one small alphabet abstraction in IO so protein can be added
without touching Align.

| In MVP | Story                         | Reduced to                       |
|--------|-------------------------------|----------------------------------|
| yes    | 1 Read FASTA                  | DNA only                         |
| yes    | 2 Global alignment            | match/mismatch, linear gaps      |
| yes    | 5 Multiple sequence alignment | simple progressive MSA           |
| yes    | 6 Distance matrix             | Jukes-Cantor                     |
| yes    | 7 Build a tree                | neighbour joining, Newick output |
| yes    | 9 One command pipeline        | no intermediate files yet        |
| yes    | 10 Usable CLI                 | `--help`, stdout/stderr split    |
| no     | 3 Local alignment             |                                  |
| no     | 4 Affine gap penalties        | linear gaps only in MVP          |
| no     | 8 Bootstrap support           |                                  |
| no     | 11 Protein support            |                                  |

Out of the MVP on purpose: stories 3, 4, 8 and 11. All of them extend a
working pipeline and none is needed for a first FASTA-to-tree result.

Post-MVP priority order: TBD.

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

**2. Pairwise global alignment** (Align)
As a researcher, I want to globally align two sequences (Needleman-Wunsch), so
that I can see how similar they are end to end.

- AC: outputs the alignment and its score.
- AC: scoring is match/mismatch with a linear gap penalty; defaults apply when
  omitted.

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
- AC: result is checked against a BAliBASE reference set.

**6. Distance matrix** (Distance)
As a researcher, I want pairwise evolutionary distances computed from an
alignment (e.g. Jukes-Cantor), so that I can build a tree from them.

- AC: outputs a symmetric matrix with a zero diagonal.
- AC: saturated pairs (distance undefined) are reported, not silently dropped.

**7. Build a tree** (Tree)
As a researcher, I want a phylogenetic tree built from a distance matrix
(e.g. neighbour joining), so that I can see how my sequences are related.

- AC: output is a Newick string readable by common viewers (e.g. FigTree).

**8. Bootstrap support** (Bootstrap)
As a researcher, I want bootstrap support values on tree branches, so that I
can judge how reliable each split is.

- AC: number of replicates is configurable; support is written into the Newick.
- AC: a seed option makes runs reproducible.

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

**11. Protein support** (IO, Align, Distance) - post-MVP
As a researcher, I want to analyse protein sequences, so that I can study
distantly related genes where DNA is too diverged.

- AC: protein is detected or set with an option.
- AC: substitution matrix can be chosen (e.g. BLOSUM62).
- AC: distance model suited to proteins (e.g. Poisson correction).

### 2.2 Non-functional requirements

TBD. Candidates already implied by the stories above:

- Correctness: MSA output is checked against BAliBASE (story 5).
- Reproducibility: seeded runs give identical output (story 8).
- Interoperability: Newick and FASTA readable by common tools (stories 5, 7).
- Usability: clear errors, non-zero exit codes, stdout/stderr split (stories 1,
  9, 10).
- Portability: runs on Java 21, locally and on a server, without a GUI.
- Performance: TBD (maximum sequence count and length the tool should handle).

## 3. Architecture

### 3.1 Technology and dependencies

- Java 21, Gradle (Kotlin DSL), base package `nl.afkoens.phylotool`.
- picoCLI for the command line.

### 3.2 Components

This phylogenetics tool consists of the following parts:

1. Cli
2. IO
3. Align
4. MSA
5. Distance
6. Tree
7. Bootstrap
8. Pipeline

TBD: UML (component diagram, class diagram) and data flow (FASTA, alignment,
distance matrix, tree).

### 3.3 Architectural decision record

Architectural decisions are kept here as they are made.

**ADR-1: DNA first, protein later.**
Decision: the MVP supports DNA only; the alphabet sits behind one small
abstraction in IO. Consequence: protein (story 11) adds code but does not
change Align.

**ADR-2: picoCLI for the command line.**
Decision: use picoCLI for subcommands, options and help (story 10).

**ADR-3: test driven development.**
Decision: test cases are written before the code they cover (see 1.2).

## 4. Detailed design

### 4.1 Sequence alignment

Pairwise Sequence Alignment (PSA) is split up in two styles, global and local
alignment. Global alignment implements the Needleman-Wunsch algorithm and local
alignment the Smith-Waterman algorithm. Both use matrices that score based on
the similarity of sequences. An addition of Gotoh's start-extend penalties will
be build in with the cli options to specify the penalty values. This might use
the Strategy pattern.

## 5. Test cases

TBD. One set of test cases per story, derived from its acceptance criteria and
written before the implementation.

## 6. Glossary

An overview of terminology relevant for this codebase and how these terms relate
to said codebase.

**Needleman-Wunsch (NW)**
A method for pairwise alignment, also called global alignment, utilizing DP to
score two sequences based on similarity.

**Sequence Profiles**
TBD

**Affine Gap Penalties**
TBD

**Gotoh**
TBD

**Linear Gap**
TBD

**Jukes-Cantor**
TBD

**Bootstrapping**
TBD

## 7. References

**General terminology**

- <https://en.wikipedia.org/wiki/Sequence_alignment>
- <https://en.wikipedia.org/wiki/Needleman%E2%80%93Wunsch_algorithm>
- <https://en.wikipedia.org/wiki/Smith%E2%80%93Waterman_algorithm>
- <https://en.wikipedia.org/wiki/Algorithmic_paradigm>
- <https://en.wikipedia.org/wiki/MAFFT>

**Benchmark reference sets for MSA**

- <https://bioinformaticshome.com/tools/msa/descriptions/BAliBASE.html>
- <https://bigest-icube.fr/balibase/BAliBASE_R9/>
