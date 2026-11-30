package nl.afkoens.phylotool.align;

import java.util.Arrays;

/**
 * BLOSUM62 substitution scores for protein (Henikoff and Henikoff 1992), copied from
 * https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62 without the stop symbol.
 *
 * <p>BLOSUM62 is a log-odds matrix: Henikoff and Henikoff counted amino acid pairs in conserved
 * blocks of related proteins, after clustering sequences above 62 % identity, and scored each pair
 * by how much more often it occurs than chance predicts. Positive scores mean "seen together more
 * often than chance" (W/W is 11 because tryptophan is rare and conserved), negative ones less often.
 * B, Z and X score with their own rows from the NCBI file.
 */
public final class Blosum62 implements ScoringMatrix {

  // Rows and columns: A R N D C Q E G H I L K M F P S T W Y V B Z X, as in the NCBI file.
  private static final String MATRIX = """
         A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X
      A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0
      R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1
      N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1
      D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1
      C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2
      Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1
      E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1
      G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1
      H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1
      I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1
      L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1
      K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1
      M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1
      F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1
      P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2
      S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0
      T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0
      W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2
      Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1
      V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1
      B -2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1
      Z -1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1
      X  0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1
      """;

  private static final int[][] SCORES = parse();

  /** Turns the text block into a 128 × 128 table indexed by the two ASCII characters. */
  private static int[][] parse() {
    int[][] s = new int[128][128];
    for (int[] row : s) Arrays.fill(row, Integer.MIN_VALUE); // marks a symbol that is not in the matrix
    String[] lines = MATRIX.strip().split("\n");
    String[] columns = lines[0].strip().split("\\s+");
    for (int i = 1; i < lines.length; i++) {
      String[] cells = lines[i].strip().split("\\s+");
      for (int j = 1; j < cells.length; j++)
        s[cells[0].charAt(0)][columns[j - 1].charAt(0)] = Integer.parseInt(cells[j]);
    }
    return s;
  }

  /** @throws IllegalArgumentException for a symbol that is not in the matrix */
  @Override
  public double score(char a, char b) {
    int s = a < 128 && b < 128 ? SCORES[a][b] : Integer.MIN_VALUE;
    if (s == Integer.MIN_VALUE) throw new IllegalArgumentException("no BLOSUM62 score for " + a + "/" + b);
    return s;
  }
}
