package nl.afkoens.phylotool.align;

import java.util.ArrayList;
import java.util.List;

/**
 * Global alignment of two profiles (lists of equal-length gapped rows) with a linear gap penalty.
 * A plain pairwise alignment is the case of two single-row profiles. A column pair scores the
 * average over all row pairs; gap vs gap scores 0. Existing gaps are never removed.
 */
public class NeedlemanWunsch {

  public record Result(List<String> rows, double score) {}

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  /** @param gap must be linear (open equals extend) until affine gaps arrive. */
  public NeedlemanWunsch(ScoringMatrix scoring, GapPenalty gap) {
    if (gap.open() != gap.extend()) throw new IllegalArgumentException("affine gaps arrive with story 4");
    this.scoring = scoring;
    this.gap = gap;
  }

  public static NeedlemanWunsch dnaDefaults() {
    return new NeedlemanWunsch(MatchMismatch.dnaDefault(), LinearGap.dnaDefault());
  }

  private double pair(char a, char b) {
    if (a == '-' && b == '-') return 0;
    if (a == '-' || b == '-') return gap.extend();
    return scoring.score(a, b);
  }

  /** Per column of a profile, how often each symbol occurs; symbols are indexes into the symbol list. */
  private static int[][] counts(List<String> profile, int[] index, int symbols) {
    int[][] c = new int[profile.get(0).length()][symbols];
    for (String row : profile)
      for (int col = 0; col < row.length(); col++) c[col][index[row.charAt(col)]]++;
    return c;
  }

  public Result align(List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();

    // A column pair scores the sum over symbol pairs of countA * countB * pair score, divided once
    // by the number of row pairs. With integer scores every sum is exact, so this equals averaging
    // over all row pairs one by one. Index 0 is the gap.
    StringBuilder symbols = new StringBuilder("-");
    int maxChar = '-';
    for (List<String> p : List.of(a, b))
      for (String row : p)
        for (int c = 0; c < row.length(); c++) maxChar = Math.max(maxChar, row.charAt(c));
    int[] index = new int[maxChar + 1];
    java.util.Arrays.fill(index, -1);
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
      for (int y = 0; y < k; y++) s[x][y] = pair(symbols.charAt(x), symbols.charAt(y));

    int[][] ca = counts(a, index, k), cb = counts(b, index, k);
    double pairs = (double) a.size() * b.size();
    // weightA[i][y]: the score of column i of a against one row holding symbol y
    double[][] weightA = new double[n][k];
    double[] gapA = new double[n], gapB = new double[m]; // a column against a column of gaps
    for (int i = 0; i < n; i++) {
      for (int x = 0; x < k; x++)
        if (ca[i][x] != 0)
          for (int y = 0; y < k; y++) weightA[i][y] += ca[i][x] * s[x][y];
      gapA[i] = weightA[i][0] * b.size() / pairs;
    }
    // the symbols present in each column of b, with their counts
    int[][] symB = new int[m][], cntB = new int[m][];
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
    }

    // Only the previous and the current row of scores are kept; the traceback keeps every cell.
    double[] prev = new double[m + 1], cur = new double[m + 1];
    byte[][] from = new byte[n + 1][m + 1]; // 0 diagonal, 1 up (gap in b), 2 left (gap in a)
    for (int j = 1; j <= m; j++) {
      prev[j] = prev[j - 1] + gapB[j - 1];
      from[0][j] = 2;
    }
    for (int i = 1; i <= n; i++) {
      double[] w = weightA[i - 1];
      cur[0] = prev[0] + gapA[i - 1];
      from[i][0] = 1;
      for (int j = 1; j <= m; j++) {
        double sum = 0;
        int[] sym = symB[j - 1], cnt = cntB[j - 1];
        for (int p = 0; p < sym.length; p++) sum += w[sym[p]] * cnt[p];
        double diag = prev[j - 1] + sum / pairs;
        double up = prev[j] + gapA[i - 1];
        double left = cur[j - 1] + gapB[j - 1];
        // ties: diagonal, then up, then left
        if (diag >= up && diag >= left) { cur[j] = diag; from[i][j] = 0; }
        else if (up >= left) { cur[j] = up; from[i][j] = 1; }
        else { cur[j] = left; from[i][j] = 2; }
      }
      double[] t = prev; prev = cur; cur = t;
    }

    int rows = a.size() + b.size();
    StringBuilder[] out = new StringBuilder[rows];
    for (int r = 0; r < rows; r++) out[r] = new StringBuilder();
    for (int i = n, j = m; i > 0 || j > 0; ) {
      byte f = from[i][j];
      for (int r = 0; r < a.size(); r++) out[r].append(f == 2 ? '-' : a.get(r).charAt(i - 1));
      for (int r = 0; r < b.size(); r++) out[a.size() + r].append(f == 1 ? '-' : b.get(r).charAt(j - 1));
      if (f != 2) i--;
      if (f != 1) j--;
    }
    List<String> result = new ArrayList<>();
    for (StringBuilder sb : out) result.add(sb.reverse().toString());
    return new Result(result, prev[m]);
  }

  public Result align(String a, String b) {
    return align(List.of(a), List.of(b));
  }
}
