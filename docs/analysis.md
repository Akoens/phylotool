# Analysis: where phylotool can improve, and what it leaves out

This document looks back at the finished tool. It reads the benchmark results in [benchmark.md](benchmark.md) to find where phylotool loses time and accuracy, maps each weak spot to a known remedy, lists what was left out of scope on purpose, and ends with a simplification audit of the code. The design it refers to is in the [SDD](SDD.md). References in the text point to the list at the end.

## In short

- **Time:** almost all of the run time goes to the alignment stage. Distances and the tree together take under a second, even for the largest input.
- **Accuracy:** on simulated DNA, phylotool aligns nearly as well as MAFFT (within about 0.01 SP score). On real proteins (BAliBASE) the gap is larger: 0.71 against 0.76 on average, and largest for sequences with long extensions at one end.
- **Trees:** neighbour joining is close to, but never closer to the truth than, IQ-TREE's maximum-likelihood trees.
- **The improvements with the best return** (section 3):
  - Do first: free end gaps, a faster guide tree from k-mer counts, and a model of rate differences between sites.
  - Next: a refinement pass after the progressive alignment.
- **The code is lean.** A simplification audit found eight small cuts, none in the algorithms; seven were applied (net 49 lines fewer) without changing any output.

## 1. Where the time goes

The pipeline has four stages: read, align, distances, tree. Timed as separate commands on the largest simulated input (100 sequences of 5,000 bases), the alignment stage takes 190.72 s, the distance stage 0.54 s and the tree 0.17 s.

```mermaid
pie showData
  title Time per stage, 100 sequences of 5,000 bases (seconds)
  "Alignment (msa)" : 190.72
  "Distances" : 0.54
  "Tree" : 0.17
```

The alignment stage does three things: it aligns every pair of sequences, builds a guide tree from those pairs, and merges the sequences along the tree. The first part dominates. With n sequences of length L, it runs n × (n − 1) / 2 pairwise alignments of L × L cells each. For 100 sequences of 5,000 bases that is 4,950 alignments of 25 million cells.

The measured growth is milder than that formula predicts (exponent 1.60 against length and 1.37 against the number of sequences, where 2 is expected). The pairwise alignments run in parallel on all cores, and fixed costs such as starting Java weigh more on small inputs. The formula still wins at the top end:

```mermaid
%%{init: {"themeVariables": {"xyChart": {"plotColorPalette": "#1f6fb4, #e8780c"}}}}%%
xychart-beta
  title "Alignment time: phylotool against MAFFT (seconds)"
  x-axis ["80 × 500", "80 × 1,000", "80 × 2,000", "100 × 5,000"]
  y-axis "seconds" 0 --> 200
  line [1.87, 5.40, 17.13, 190.72]
  line [7.11, 26.63, 108.39, 28.91]
```

*Blue: phylotool. Orange: MAFFT.*

Up to 80 sequences of 2,000 bases, phylotool is faster than MAFFT. At 100 × 5,000, MAFFT switches to a faster strategy and finishes in 28.91 s, against 190.72 s for phylotool. MAFFT avoids the all-pairs alignment step for large inputs: it estimates the guide tree from shared short words (k-mers) instead (Katoh et al., 2002).

**Memory** follows the same shape. Every pairwise alignment keeps a table of L × L traceback bytes: 25 MB at 5,000 bases, and one table per core while the pairs run in parallel. The longest real protein set (BAliBASE RV40, 7,923 residues) needs 63 MB per table. That still fits, but this is the first limit a much longer input would hit.

## 2. Where accuracy is lost

### Alignments on simulated DNA

On simulated families the true alignment is known. phylotool stays within about 0.01 SP score of MAFFT at every size, and both lose a little as the number of sequences grows:

| sequences | SP phylotool | SP MAFFT | gap |
|---|---|---|---|
| 10 (500 bases) | 0.9920 | 0.9950 | 0.003 |
| 20 (500 bases) | 0.9778 | 0.9875 | 0.010 |
| 40 (500 bases) | 0.9753 | 0.9810 | 0.006 |
| 80 (500 bases) | 0.9641 | 0.9785 | 0.014 |
| 100 (5,000 bases) | 0.9645 | 0.9711 | 0.007 |

A progressive aligner never revisits a merge. A gap placed early stays for good ("once a gap, always a gap"), so mistakes add up as the tree gets deeper. MAFFT and MUSCLE run a refinement pass afterwards for exactly this reason (Edgar, 2004).

### Alignments on real proteins (BAliBASE)

BAliBASE gives a curated reference alignment for 217 sets of real proteins, grouped by what makes them hard. Mean SP score per group:

```mermaid
%%{init: {"themeVariables": {"xyChart": {"plotColorPalette": "#1f6fb4, #e8780c"}}}}%%
xychart-beta
  title "Mean SP score on BAliBASE: phylotool against MAFFT"
  x-axis ["RV11", "RV12", "RV20", "RV30", "RV40", "RV50"]
  y-axis "SP score" 0.4 --> 1.0
  bar [0.5283, 0.8247, 0.8775, 0.7663, 0.5830, 0.7186]
  line [0.5839, 0.8651, 0.9053, 0.7994, 0.6658, 0.7869]
```

*Blue bars: phylotool. Orange line: MAFFT.*

| group | what makes it hard | phylotool | MAFFT | sets where phylotool is at least as good |
|---|---|---|---|---|
| RV11 | very divergent (below 20 % identity) | 0.528 | 0.584 | 8 of 38 |
| RV12 | medium divergence (20–40 %) | 0.825 | 0.865 | 9 of 44 |
| RV20 | a family plus one distant sequence | 0.878 | 0.905 | 4 of 41 |
| RV30 | subgroups that differ from each other | 0.766 | 0.799 | 5 of 30 |
| RV40 | long extensions at the start or end | 0.583 | 0.666 | 0 of 49 |
| RV50 | long insertions inside | 0.719 | 0.787 | 2 of 15 |

Three patterns stand out:

1. **Extensions at the ends (RV40)** are the clearest weakness. phylotool never matches MAFFT there, and its worst set scores 0.16 against 0.45. phylotool charges a gap at the start or end of a sequence the same as a gap in the middle. When one sequence has an extra stretch at its end, it is cheaper for phylotool to tear the others apart than to leave that stretch hanging. Most aligners make end gaps cheap or free.
2. **Insertions inside (RV50)** show a related effect. One long insertion should cost one gap opening; phylotool's protein defaults already do that (affine gaps), but the gap cost does not change along the sequence. CLUSTAL W lowers gap costs in loop regions and raises them in conserved ones (Thompson et al., 1994).
3. **Very divergent sequences (RV11)** are hard for every aligner; both tools score lowest there. Here the scoring matrix and the guide tree matter most: BLOSUM62 suits medium divergence, and a guide tree built from poor pairwise alignments merges in a poor order.

On real data phylotool ran every one of the 217 sets and all four files in `data/` without an error. That was the second purpose of the real data: it found no crash or other hole.

### Trees

On simulated data the true tree is known. IQ-TREE's maximum-likelihood trees are as close or closer to the truth than phylotool's neighbour-joining trees at every grid point; they are strictly closer at 11 of the 13. At 100 sequences of 5,000 bases phylotool is 0.041 RF / max from the truth and IQ-TREE 0.010. On the real sets the two agree fully for both 6-sequence sets, and differ in 10 of 40 splits for the 23 16S sequences.

Part of the difference is the method: maximum likelihood uses every site directly, while neighbour joining only sees one summary number per pair. Part is the model. Jukes-Cantor assumes every site evolves at the same rate, and real genes have fast and slow sites. Ignoring that makes long distances too short, which can pull long branches together.

## 3. Improvement map

The diagram shows each pipeline stage with the improvements that apply to it. Green ones have evidence in this benchmark; grey ones are general good practice.

```mermaid
flowchart LR
  read[Read FASTA] --> pairs[Pairwise alignments]
  pairs --> guide[Guide tree]
  guide --> merge[Progressive merge]
  merge --> dist[Distances]
  dist --> tree[Tree]
  tree --> boot[Bootstrap]

  e1([Free end gaps]) -.-> pairs
  e1 -.-> merge
  e2([k-mer guide tree]) -.-> guide
  e3([Refinement pass]) -.-> merge
  e4([Sequence weighting]) -.-> merge
  e5([Position-specific gap costs]) -.-> merge
  e6([Linear-space alignment]) -.-> pairs
  e7([Gamma rates, K2P, protein matrices]) -.-> dist
  e8([BIONJ or maximum likelihood]) -.-> tree
  e9([Parallel replicates]) -.-> boot
  e10([More input formats]) -.-> read

  classDef evidence fill:#d9f2d9,stroke:#2e7d32
  classDef general fill:#eeeeee,stroke:#777777
  class e1,e2,e3,e7,e8 evidence
  class e4,e5,e6,e9,e10 general
```

| # | improvement | stage | why, with evidence | expected effect | effort |
|---|---|---|---|---|---|
| 1 | **Free (or cheap) end gaps** | alignment | RV40: 0 of 49 sets as good as MAFFT, worst set 0.16 against 0.45 | large gain on RV40, small gains elsewhere | small: a change to how the first and last row and column of the alignment table are scored |
| 2 | **Guide tree from k-mer counts** instead of all pairwise alignments | alignment | 98 % of the time is in this stage; MAFFT is 6.6 times faster at 100 × 5,000 | the n² × L² step becomes n² × L, so large inputs speed up by a large factor; accuracy changes little (Katoh et al., 2002) | medium |
| 3 | **Refinement pass**: split the alignment in two along the tree, realign, keep it if the score improves | alignment | the accuracy gap grows with the number of sequences; "once a gap, always a gap" | a few hundredths of SP on deep trees (Edgar, 2004) | medium |
| 4 | **Sequence weighting**: count near-duplicate sequences less | alignment | not measured; matters when a family is over-represented, as in RV20 and RV30 | better merges for uneven families (Thompson et al., 1994) | small to medium |
| 5 | **Position-specific gap costs** | alignment | RV50, internal insertions: 0.719 against 0.787 | better placement of long insertions (Thompson et al., 1994) | medium |
| 6 | **Linear-space alignment** for long sequences | alignment | memory grows with length squared: 63 MB per table on RV40 | memory grows with length only; somewhat slower (Hirschberg, 1975) | medium |
| 7 | **Rate differences between sites** (gamma), **Kimura two-parameter** for DNA, empirical protein models | distances | IQ-TREE is closer to the true tree at 11 of 13 grid points | more accurate long distances, better trees (Kimura, 1980; Yang, 1994) | small to medium |
| 8 | **BIONJ**, or maximum likelihood for the final tree | tree | same as 7 | BIONJ: small gain, almost no extra time (Gascuel, 1997); ML: closer to IQ-TREE, much slower | BIONJ small, ML large |
| 9 | **Bootstrap replicates in parallel** | bootstrap | replicates are independent; today they run one after another | faster bootstrap on multi-core machines, same output | small |
| 10 | **More input formats** (Clustal, Stockholm, NEXUS) and aligned input for `run` | read | not measured; usability | easier use with other tools | small per format |

The chart weighs these by expected effect against effort:

```mermaid
quadrantChart
  title Expected effect against effort
  x-axis Low effort --> High effort
  y-axis Small effect --> Large effect
  quadrant-1 Worth planning
  quadrant-2 Do first
  quadrant-3 Nice to have
  quadrant-4 Only with a clear need
  Free end gaps: [0.2, 0.8]
  k-mer guide tree: [0.5, 0.85]
  Refinement pass: [0.6, 0.6]
  Sequence weighting: [0.4, 0.4]
  Position-specific gaps: [0.6, 0.42]
  Linear-space alignment: [0.62, 0.35]
  Gamma rates and K2P: [0.33, 0.58]
  BIONJ: [0.22, 0.25]
  Maximum likelihood tree: [0.8, 0.66]
  Parallel bootstrap: [0.12, 0.3]
  More input formats: [0.3, 0.15]
```

## 4. What was left out, and why

Some things were out of scope from the start. Others came up while building. None of them is needed for the course goal, one command from FASTA to a tree (SDD section 1.4).

| left out | why | what it would take |
|---|---|---|
| Iterative refinement and consistency methods (as in MUSCLE, T-Coffee) | the progressive method alone was the learning goal | improvement 3 above |
| Maximum-likelihood or Bayesian trees | the course is about the pipeline, and ML is a project of its own; IQ-TREE is used as the yardstick instead | a new tree package with its own models |
| More substitution models (K2P, GTR, gamma; JTT, WAG for protein) | one model per alphabet keeps the Strategy pattern visible without a model zoo | each model is one new class behind the existing interface (ADR-5) |
| Free end gaps and position-specific gap costs | not in the original stories; RV40 and RV50 show they matter | improvements 1 and 5 above |
| Other file formats (Clustal, Stockholm, NEXUS, PHYLIP alignments) | FASTA in and Newick out cover the course goal | one new reader per format (ADR-6) |
| RNA as its own alphabet | U is read as T, which is enough for distances | a third alphabet with its own scoring |
| Streaming of very large files | inputs of the planned size fit in memory | a reader that does not load the whole file |
| A graphical interface or tree drawing | phylotool is a command line tool on purpose; FigTree and iTOL draw Newick | out of scope |
| DNA reference alignments from real data | BAliBASE is protein only; for DNA, accuracy is measured on simulated families | a DNA or RNA benchmark set, for example of structural RNA alignments |

## 5. Limits of the measurements

The conclusions above rest on these measurements, so their limits carry over:

- **One machine, one run.** Every number comes from one laptop, and the large points ran once. Small timing differences (a few tenths of a second) are noise.
- **BAliBASE scoring.** The SP score here uses every column of the reference alignment. The official tool scores only the reliable "core" columns, so these numbers are lower than published BAliBASE scores and cannot be compared with them directly. The comparison between phylotool and MAFFT is fair, because both are scored the same way.
- **MAFFT changes strategy.** `mafft --auto` picks a slower, more accurate method for small inputs and a faster one for large inputs. So the speed comparison compares different MAFFT methods at different sizes.
- **Simulated data is simple.** The simulator uses Jukes-Cantor with equal rates at every site, the same model phylotool assumes. Real genes vary more, so the simulated results are the best case for phylotool's distances. The real-data results show the rest.
- **Two benchmark dates.** The simulated grid ran at an earlier commit than the real data. The changes in between do not alter DNA output, which was checked byte for byte.

## 6. Simplification audit

A whole-repository audit for over-engineering looked for code that could be removed or merged without changing what the tool does. It only looks at complexity, not at bugs or speed. The result: the code is already lean, and the possible cuts are small and away from the algorithms. Seven of the eight were applied after this analysis; the last column says what happened.

| # | finding | kind | outcome |
|---|---|---|---|
| 1 | The alignment column scores keep two lists of "column against a gap" costs that always equal the gap cost times the share of residues, which is already stored | duplicate work | applied: the aligner now computes that cost from the stored share |
| 2 | The aligned-FASTA reader repeats the alphabet handling of the plain FASTA reader and converts its data back and forth once | repeated code | applied: it hands the alphabet checks to a FASTA reader that also allows gaps; the one conversion stays, so it still fits the reader template (ADR-6) |
| 3 | Two benchmark helpers (SP score and RF distance) still carry their own command-line entry points, which nothing uses or documents | unused feature | applied: removed |
| 4 | The BAliBASE part of the benchmark repeats the MAFFT step of the real-data part | repeated code | applied: one shared step |
| 5 | An old results file from an early test run (`benchmark/small.csv`) is still in the repository | leftover file | applied: removed |
| 6 | The alphabet keeps a name that is never read, and stores its wildcard apart from the other ambiguity codes | unused data | applied: the wildcard is now one of the ambiguity codes |
| 7 | Two shortcut constructors for DNA defaults are only used by the tests | test-only code in the tool | applied: the tests build the aligner themselves |
| 8 | The bootstrap command rebuilds the "distances, then tree" step that the pipeline already has | repeated code | not applied, see below |

Together the seven fixes removed 49 lines and no dependency. Every output stayed the same: the golden test passed, and a run on all four real datasets (alignments, trees, distances, bootstrap and local alignment) was compared byte for byte before and after. Number 8 was left as it is: moving the step into the pipeline would make the `bootstrap` subcommand depend on the pipeline, which breaks the rule that each stage subcommand calls only its own stage (SDD section 3.2), and it would not make the code shorter.

Some things look like over-engineering but stay on purpose:

- **Interfaces with few implementations** (scoring matrix, gap penalty, distance model) and the **reader template** are the Strategy and Template Method patterns the course asks for (ADR-5, ADR-6). Protein support proved their worth: it was added as new classes, without touching the aligners.
- **Needleman-Wunsch next to Gotoh.** Gotoh can do everything Needleman-Wunsch does, but the simpler aligner is faster for linear gaps and keeps the pinned output stable (ADR-8).
- **The pipeline class** has one caller, but it keeps story 9 (one command for the whole pipeline) testable on its own.
- **The pairwise distance in the aligner** looks like the one in the distance stage, but merging them would change the guide tree and so the pinned output.

## 7. Conclusion

phylotool does what it set out to do: it turns DNA or protein FASTA into a tree, every stage can be run and checked on its own, and it ran every real dataset without an error. Its alignments come close to MAFFT on well-behaved data. Its two clear gaps are speed on large inputs, which comes from aligning every pair, and accuracy on sequences with long extensions, which comes from charging full price for end gaps. Both have well-known, contained remedies: a k-mer guide tree and free end gaps. They would be the first two steps of a next version.

## References

The references below are those this document adds; all others are in [SDD section 7](SDD.md#7-references).

Edgar, R. C. (2004). MUSCLE: Multiple sequence alignment with high accuracy and high throughput. *Nucleic Acids Research, 32*(5), 1792–1797. https://doi.org/10.1093/nar/gkh340

Gascuel, O. (1997). BIONJ: An improved version of the NJ algorithm based on a simple model of sequence data. *Molecular Biology and Evolution, 14*(7), 685–695. https://doi.org/10.1093/oxfordjournals.molbev.a025808

Hirschberg, D. S. (1975). A linear space algorithm for computing maximal common subsequences. *Communications of the ACM, 18*(6), 341–343. https://doi.org/10.1145/360825.360861

Katoh, K., Misawa, K., Kuma, K., & Miyata, T. (2002). MAFFT: A novel method for rapid multiple sequence alignment based on fast Fourier transform. *Nucleic Acids Research, 30*(14), 3059–3066. https://doi.org/10.1093/nar/gkf436

Kimura, M. (1980). A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. *Journal of Molecular Evolution, 16*(2), 111–120. https://doi.org/10.1007/BF01731581

Thompson, J. D., Higgins, D. G., & Gibson, T. J. (1994). CLUSTAL W: Improving the sensitivity of progressive multiple sequence alignment through sequence weighting, position-specific gap penalties and weight matrix choice. *Nucleic Acids Research, 22*(22), 4673–4680. https://doi.org/10.1093/nar/22.22.4673

Yang, Z. (1994). Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites: Approximate methods. *Journal of Molecular Evolution, 39*(3), 306–314. https://doi.org/10.1007/BF00160154
