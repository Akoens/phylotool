# UML diagrams

Four diagrams of phylotool as the code is now. Base package: `nl.afkoens.phylotool`.

## Components

Each node is a package and each arrow is a dependency, taken from the import statements.

```mermaid
flowchart TD
  cli --> pipeline
  cli --> align
  cli --> msa
  cli --> distance
  cli --> tree
  cli --> bootstrap
  cli --> io
  cli --> model
  pipeline --> msa
  pipeline --> distance
  pipeline --> tree
  pipeline --> model
  msa --> align
  msa --> tree
  msa --> model
  align --> model
  distance --> model
  tree --> model
  bootstrap --> model
  io --> model
```

## Classes

The data records, the three Strategy interfaces with their implementation and their user, the Template Method readers, and the classes that run the stages.

```mermaid
classDiagram
  class Sequence {
    <<record>>
    +id String
    +residues String
    +requireAtLeastTwo(List~Sequence~ seqs)$ List~Sequence~
  }
  class Alphabet {
    <<record>>
    +DNA Alphabet$
    +PROTEIN Alphabet$
    +detect(List~Sequence~ seqs)$ Alphabet
    +contains(char c) boolean
    +isAmbiguous(char c) boolean
  }
  class Alignment {
    <<record>>
    +ids List~String~
    +rows List~String~
    +length() int
  }
  class DistanceMatrix {
    <<record>>
    +ids List~String~
    +d double[][]
  }
  class InvalidInputException {
    <<exception>>
    bad input data, exit code 1
  }
  class Tree {
    <<record>>
    +leaf(String name) Tree$
    +join(List~Tree~ children) Tree$
    +withLength(double length) Tree
    +toNewick() String
  }

  class ScoringMatrix {
    <<interface>>
    +score(char a, char b) double
    +of(Alphabet a)$ ScoringMatrix
  }
  class Blosum62 {
    +score(char a, char b) double
  }
  class MatchMismatch {
    <<record>>
    +dnaDefault() MatchMismatch$
    +score(char a, char b) double
  }
  class GapPenalty {
    <<interface>>
    +open() double
    +extend() double
  }
  class LinearGap {
    <<record>>
    +dnaDefault() LinearGap$
    +open() double
    +extend() double
  }
  class AffineGap {
    <<record>>
    +open() double
    +extend() double
  }
  class ProfileAligner {
    <<interface>>
    +align(List~String~ a, List~String~ b) Result
    +align(String a, String b) Result
    +of(ScoringMatrix s, GapPenalty g) ProfileAligner$
  }
  class NeedlemanWunsch {
    +dnaDefaults() NeedlemanWunsch$
    +align(List~String~ a, List~String~ b) Result
  }
  class Gotoh {
    +align(List~String~ a, List~String~ b) Result
  }
  class SmithWaterman {
    +align(String a, String b) Result
  }
  class ColumnScores {
    ~gapA double[]
    ~gapB double[]
    ~residuesA double[]
    ~residuesB double[]
    ~pair(int i, int j) double
    ~rows(List~String~ a, List~String~ b, CharSequence moves)$ List~String~
  }
  NeedlemanWunsch ..> ColumnScores
  Gotoh ..> ColumnScores
  ScoringMatrix <|.. MatchMismatch
  ScoringMatrix <|.. Blosum62
  GapPenalty <|.. LinearGap
  GapPenalty <|.. AffineGap
  ProfileAligner <|.. NeedlemanWunsch
  ProfileAligner <|.. Gotoh
  NeedlemanWunsch --> ScoringMatrix
  NeedlemanWunsch --> GapPenalty
  Gotoh --> ScoringMatrix
  Gotoh --> GapPenalty
  SmithWaterman --> ScoringMatrix
  SmithWaterman --> GapPenalty
  MatchMismatch --> Alphabet

  class DistanceModel {
    <<interface>>
    +distance(double p) double
    +alphabet() Alphabet
    +of(Alphabet a)$ DistanceModel
  }
  class JukesCantor {
    +distance(double p) double
  }
  class Poisson {
    +distance(double p) double
    +alphabet() Alphabet
  }
  class DistanceCalculator {
    +compute(Alignment aln, double maxGapFraction) DistanceMatrix
  }
  DistanceModel <|.. JukesCantor
  DistanceModel <|.. Poisson
  DistanceCalculator --> DistanceModel
  DistanceCalculator ..> Alignment
  DistanceCalculator ..> DistanceMatrix

  class ReaderTemplate {
    <<abstract>>
    +read(Path path) T
    #parse(String raw) T*
    #validate(T parsed) T*
  }
  class FastaReader {
    +FastaReader(Alphabet alphabetOrNull)
    +alphabet() Alphabet
    #parse(String raw) List~Sequence~
    #validate(List~Sequence~ parsed) List~Sequence~
  }
  class AlignedFastaReader {
    +AlignedFastaReader(Alphabet alphabetOrNull)
    +alphabet() Alphabet
    #parse(String raw) Alignment
    #validate(Alignment parsed) Alignment
  }
  class PhylipReader {
    #parse(String raw) DistanceMatrix
    #validate(DistanceMatrix m) DistanceMatrix
  }
  ReaderTemplate <|-- FastaReader
  ReaderTemplate <|-- AlignedFastaReader
  ReaderTemplate <|-- PhylipReader
  FastaReader ..> Sequence
  AlignedFastaReader ..> Alignment
  PhylipReader ..> DistanceMatrix

  class ProgressiveAligner {
    +align(List~Sequence~ seqs) Alignment
  }
  class Upgma {
    +build(DistanceMatrix m) Tree$
  }
  class NeighborJoining {
    +build(DistanceMatrix m) Tree$
  }
  class Pipeline {
    +run(List~Sequence~ sequences, double maxGapFraction) Result
  }
  ProgressiveAligner --> ProfileAligner
  ProgressiveAligner ..> Upgma
  ProgressiveAligner ..> Sequence
  ProgressiveAligner ..> Alignment
  Upgma ..> Tree
  NeighborJoining ..> Tree
  Pipeline --> ProgressiveAligner
  Pipeline --> DistanceCalculator
  Pipeline ..> NeighborJoining

  class Splits {
    +of(Tree tree) Set~Set~String~~$
  }
  class Bootstrap {
    +annotate(Alignment alignment, Tree original) Tree
    +skipped() int
  }
  Bootstrap ..> Splits
  Bootstrap ..> Alignment
  Bootstrap ..> Tree
```

## Command line

`App` holds the subcommands; each subcommand class mixes in the shared options it needs (picocli `@Mixin`).

```mermaid
classDiagram
  class App {
    +main(String[] args)$
    +commandLine()$ CommandLine
  }
  class RunCommand
  class AlignCommand
  class MsaCommand
  class DistanceCommand
  class TreeCommand
  class BootstrapCommand {
    ~treeBuilder(double maxGapFraction, Alphabet a)$ Function
    ~annotate(Alignment aln, Tree original, int replicates, long seed, Function builder)$ Tree
  }
  class OutputOption {
    ~write(String text)
  }
  class GapOptions {
    ~penalty(Alphabet a, boolean local) GapPenalty
    ~aligner(Alphabet a) ProfileAligner
  }
  class MaxGapFractionOption {
    ~value() double
  }
  class AlphabetOption {
    ~fixed() Alphabet
    ~report(Alphabet used)
  }
  App --> RunCommand
  App --> AlignCommand
  App --> MsaCommand
  App --> DistanceCommand
  App --> TreeCommand
  App --> BootstrapCommand
  RunCommand --> OutputOption
  RunCommand --> GapOptions
  RunCommand --> MaxGapFractionOption
  RunCommand --> AlphabetOption
  RunCommand ..> BootstrapCommand
  AlignCommand --> OutputOption
  AlignCommand --> GapOptions
  AlignCommand --> AlphabetOption
  MsaCommand --> OutputOption
  MsaCommand --> GapOptions
  MsaCommand --> AlphabetOption
  DistanceCommand --> OutputOption
  DistanceCommand --> MaxGapFractionOption
  DistanceCommand --> AlphabetOption
  TreeCommand --> OutputOption
  BootstrapCommand --> OutputOption
  BootstrapCommand --> MaxGapFractionOption
  BootstrapCommand --> AlphabetOption
```

## Sequence of `phylotool run`

The calls from the `run` subcommand to the Newick output, in the order `RunCommand` and `Pipeline` make them.

```mermaid
sequenceDiagram
  actor User
  participant RunCommand
  participant MaxGapFractionOption
  participant AlphabetOption
  participant GapOptions
  participant FastaReader
  participant Pipeline
  participant ProgressiveAligner
  participant DistanceCalculator
  participant NeighborJoining
  participant OutputOption

  User->>RunCommand: phylotool run input.fasta
  RunCommand->>MaxGapFractionOption: value()
  MaxGapFractionOption-->>RunCommand: --max-gap-fraction, checked to be 0 to 1
  RunCommand->>FastaReader: read(input), alphabet forced or detected
  FastaReader-->>RunCommand: List of Sequence, alphabet()
  RunCommand->>AlphabetOption: report(alphabet), stderr line when protein was detected
  RunCommand->>GapOptions: aligner(alphabet)
  GapOptions-->>RunCommand: ProfileAligner with ScoringMatrix.of(alphabet)
  RunCommand->>RunCommand: new Pipeline(ProgressiveAligner, DistanceCalculator(DistanceModel.of(alphabet)))
  RunCommand->>Pipeline: run(sequences, maxGapFraction)
  Pipeline->>Pipeline: Sequence.requireAtLeastTwo(sequences)
  Pipeline->>ProgressiveAligner: align(sequences)
  Note right of ProgressiveAligner: pairwise ProfileAligner (NW or Gotoh),<br/>UPGMA guide tree,<br/>profile against profile merge
  ProgressiveAligner-->>Pipeline: Alignment
  Pipeline->>DistanceCalculator: compute(alignment, maxGapFraction)
  Note right of DistanceCalculator: JukesCantor (DNA) or Poisson (protein)<br/>distance(p) for every pair
  DistanceCalculator-->>Pipeline: DistanceMatrix
  Pipeline->>NeighborJoining: build(distances)
  NeighborJoining-->>Pipeline: Tree
  Pipeline-->>RunCommand: Result(alignment, distances, tree)
  opt --alignment-out or --matrix-out given
    RunCommand->>RunCommand: write Writers.fasta / Writers.phylip to file
  end
  opt --bootstrap n greater than 0
    RunCommand->>RunCommand: BootstrapCommand.annotate(alignment, tree, ...) adds support values
  end
  RunCommand->>OutputOption: write(tree.toNewick())
  OutputOption-->>User: Newick on stdout or in the -o file
```
