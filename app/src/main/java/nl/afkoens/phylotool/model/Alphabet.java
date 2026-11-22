package nl.afkoens.phylotool.model;

/**
 * The residue symbols of a sequence type. Ambiguity codes stand for more than one symbol, the
 * wildcard for any of them.
 */
public record Alphabet(String name, String symbols, char wildcard, String ambiguityCodes) {
  /** IUPAC nucleotide codes: R, Y, S, W, K and M cover two bases, B, D, H and V three, N all four. */
  public static final Alphabet DNA = new Alphabet("DNA", "ACGT", 'N', "RYSWKMBDHV");

  public boolean contains(char c) {
    return symbols.indexOf(c) >= 0 || isAmbiguous(c);
  }

  public boolean isAmbiguous(char c) {
    return c == wildcard || ambiguityCodes.indexOf(c) >= 0;
  }
}
