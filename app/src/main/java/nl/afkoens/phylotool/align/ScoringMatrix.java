package nl.afkoens.phylotool.align;

/** Strategy: the score of aligning residue a with residue b. */
@FunctionalInterface
public interface ScoringMatrix {
  double score(char a, char b);
}
