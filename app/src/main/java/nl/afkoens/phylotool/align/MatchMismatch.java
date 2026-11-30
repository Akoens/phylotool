package nl.afkoens.phylotool.align;

import nl.afkoens.phylotool.model.Alphabet;

/**
 * One score for equal residues, one for different residues; an ambiguity code scores 0 against
 * anything, because it may or may not match. The DNA scoring matrix.
 */
public record MatchMismatch(Alphabet alphabet, double match, double mismatch) implements ScoringMatrix {

  /** Match +2, mismatch -1 over the DNA alphabet: the DNA defaults of story 2. */
  public static MatchMismatch dnaDefault() {
    return new MatchMismatch(Alphabet.DNA, 2, -1);
  }

  @Override
  public double score(char a, char b) {
    if (alphabet.isAmbiguous(a) || alphabet.isAmbiguous(b)) return 0;
    return a == b ? match : mismatch;
  }
}
