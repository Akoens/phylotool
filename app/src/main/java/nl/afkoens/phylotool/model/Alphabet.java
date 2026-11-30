package nl.afkoens.phylotool.model;

import java.util.List;

/**
 * The residue symbols of a sequence type. Ambiguity codes stand for more than one symbol, the
 * wildcard for any of them.
 */
public record Alphabet(String name, String symbols, char wildcard, String ambiguityCodes) {
  /** IUPAC nucleotide codes: R, Y, S, W, K and M cover two bases, B, D, H and V three, N all four. */
  public static final Alphabet DNA = new Alphabet("DNA", "ACGT", 'N', "RYSWKMBDHV");

  /** The 20 amino acids; B is D or N, Z is E or Q, X is any. */
  public static final Alphabet PROTEIN = new Alphabet("protein", "ACDEFGHIKLMNPQRSTVWY", 'X', "BZ");

  /** Letters that are amino acids but never DNA bases or IUPAC nucleotide codes. */
  private static final String PROTEIN_ONLY = "EFILPQ";

  /** True for a symbol or an ambiguity code of this alphabet. */
  public boolean contains(char c) {
    return symbols.indexOf(c) >= 0 || isAmbiguous(c);
  }

  /** True for the wildcard and the ambiguity codes: they are scored 0 and left out of distances. */
  public boolean isAmbiguous(char c) {
    return c == wildcard || ambiguityCodes.indexOf(c) >= 0;
  }

  /** PROTEIN when any record holds one of E, F, I, L, P or Q; DNA otherwise. */
  // ponytail: a protein made only of DNA and IUPAC letters is read as DNA; --alphabet protein fixes it.
  public static Alphabet detect(List<Sequence> seqs) {
    for (Sequence s : seqs)
      for (char c : s.residues().toCharArray())
        if (PROTEIN_ONLY.indexOf(Character.toUpperCase(c)) >= 0) return PROTEIN;
    return DNA;
  }
}
