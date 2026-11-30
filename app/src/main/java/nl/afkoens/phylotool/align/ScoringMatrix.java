package nl.afkoens.phylotool.align;

import nl.afkoens.phylotool.model.Alphabet;

/** Strategy: the score of aligning residue a with residue b. */
@FunctionalInterface
public interface ScoringMatrix {
  double score(char a, char b);

  /** BLOSUM62 for protein, match +2 and mismatch -1 for DNA. */
  static ScoringMatrix of(Alphabet alphabet) {
    return alphabet == Alphabet.PROTEIN ? new Blosum62() : MatchMismatch.dnaDefault();
  }
}
