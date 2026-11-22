package nl.afkoens.phylotool.align;

import nl.afkoens.phylotool.model.Alphabet;

/** One score for equal residues, one for different residues; an ambiguity code scores 0 against anything. */
public record MatchMismatch(Alphabet alphabet, double match, double mismatch) implements ScoringMatrix {

  public static MatchMismatch dnaDefault() {
    return new MatchMismatch(Alphabet.DNA, 2, -1);
  }

  @Override
  public double score(char a, char b) {
    if (alphabet.isAmbiguous(a) || alphabet.isAmbiguous(b)) return 0;
    return a == b ? match : mismatch;
  }
}
