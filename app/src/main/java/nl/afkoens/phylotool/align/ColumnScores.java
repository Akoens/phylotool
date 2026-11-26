package nl.afkoens.phylotool.align;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * The scores of one column of profile a against one column of profile b, and of a column against a
 * column of gaps. A column pair scores the sum over symbol pairs of countA * countB * pair score,
 * divided once by the number of row pairs. With integer scores every sum is exact, so this equals
 * averaging over all row pairs one by one.
 */
final class ColumnScores {

  private final double pairs;
  private final double[][] weightA; // [column of a][symbol]: score against one row holding that symbol
  private final int[][] symB, cntB; // per column of b: the symbols present and how often
  private final double[] gapA, gapB, residuesA, residuesB;

  /** @param gapCost the score of a residue against a gap inside a column pair */
  ColumnScores(ScoringMatrix scoring, double gapCost, List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();

    // Index 0 is the gap.
    StringBuilder symbols = new StringBuilder("-");
    int maxChar = '-';
    for (List<String> p : List.of(a, b))
      for (String row : p)
        for (int c = 0; c < row.length(); c++) maxChar = Math.max(maxChar, row.charAt(c));
    int[] index = new int[maxChar + 1];
    Arrays.fill(index, -1);
    index['-'] = 0;
    for (List<String> p : List.of(a, b))
      for (String row : p)
        for (int c = 0; c < row.length(); c++)
          if (index[row.charAt(c)] < 0) {
            index[row.charAt(c)] = symbols.length();
            symbols.append(row.charAt(c));
          }
    int k = symbols.length();
    double[][] s = new double[k][k];
    for (int x = 0; x < k; x++)
      for (int y = 0; y < k; y++) {
        char cx = symbols.charAt(x), cy = symbols.charAt(y);
        if (cx == '-' && cy == '-') s[x][y] = 0;
        else if (cx == '-' || cy == '-') s[x][y] = gapCost;
        else s[x][y] = scoring.score(cx, cy);
      }

    int[][] ca = counts(a, index, k), cb = counts(b, index, k);
    pairs = (double) a.size() * b.size();
    weightA = new double[n][k];
    gapA = new double[n];
    residuesA = new double[n];
    for (int i = 0; i < n; i++) {
      for (int x = 0; x < k; x++)
        if (ca[i][x] != 0)
          for (int y = 0; y < k; y++) weightA[i][y] += ca[i][x] * s[x][y];
      gapA[i] = weightA[i][0] * b.size() / pairs;
      residuesA[i] = (double) (a.size() - ca[i][0]) / a.size();
    }
    symB = new int[m][];
    cntB = new int[m][];
    gapB = new double[m];
    residuesB = new double[m];
    for (int j = 0; j < m; j++) {
      int present = 0;
      for (int y = 0; y < k; y++) if (cb[j][y] != 0) present++;
      symB[j] = new int[present];
      cntB[j] = new int[present];
      double sum = 0;
      for (int y = 0, p = 0; y < k; y++)
        if (cb[j][y] != 0) {
          symB[j][p] = y;
          cntB[j][p++] = cb[j][y];
          sum += cb[j][y] * s[0][y];
        }
      gapB[j] = sum * a.size() / pairs;
      residuesB[j] = (double) (b.size() - cb[j][0]) / b.size();
    }
  }

  /** Per column of a profile, how often each symbol occurs. */
  private static int[][] counts(List<String> profile, int[] index, int symbols) {
    int[][] c = new int[profile.get(0).length()][symbols];
    for (String row : profile)
      for (int col = 0; col < row.length(); col++) c[col][index[row.charAt(col)]]++;
    return c;
  }

  /** Column i of a against column j of b, both 0-based. */
  double pair(int i, int j) {
    double sum = 0;
    double[] w = weightA[i];
    int[] sym = symB[j], cnt = cntB[j];
    for (int p = 0; p < sym.length; p++) sum += w[sym[p]] * cnt[p];
    return sum / pairs;
  }

  /** Column i of a against a column of gaps. */
  double gapA(int i) {
    return gapA[i];
  }

  /** A column of gaps against column j of b. */
  double gapB(int j) {
    return gapB[j];
  }

  /** The fraction of rows of a that hold a residue in column i. */
  double residuesA(int i) {
    return residuesA[i];
  }

  /** The fraction of rows of b that hold a residue in column j. */
  double residuesB(int j) {
    return residuesB[j];
  }

  /**
   * Builds the aligned rows of a and then b from moves listed from the end of the alignment back to
   * the start: 'M' takes a column of both, 'X' a column of a against gaps, 'Y' gaps against a column of b.
   */
  static List<String> rows(List<String> a, List<String> b, CharSequence movesFromEnd) {
    int rows = a.size() + b.size();
    StringBuilder[] out = new StringBuilder[rows];
    for (int r = 0; r < rows; r++) out[r] = new StringBuilder();
    for (int t = movesFromEnd.length() - 1, i = 0, j = 0; t >= 0; t--) {
      char move = movesFromEnd.charAt(t);
      for (int r = 0; r < a.size(); r++) out[r].append(move == 'Y' ? '-' : a.get(r).charAt(i));
      for (int r = 0; r < b.size(); r++) out[a.size() + r].append(move == 'X' ? '-' : b.get(r).charAt(j));
      if (move != 'Y') i++;
      if (move != 'X') j++;
    }
    List<String> result = new ArrayList<>();
    for (StringBuilder sb : out) result.add(sb.toString());
    return result;
  }
}
