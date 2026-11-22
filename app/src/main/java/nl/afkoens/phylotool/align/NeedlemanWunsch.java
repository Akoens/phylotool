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

  private double colScore(List<String> a, int i, List<String> b, int j) {
    double sum = 0;
    for (String ra : a)
      for (String rb : b)
        sum += pair(i < 0 ? '-' : ra.charAt(i), j < 0 ? '-' : rb.charAt(j));
    return sum / ((double) a.size() * b.size());
  }

  public Result align(List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();
    double[][] h = new double[n + 1][m + 1];
    byte[][] from = new byte[n + 1][m + 1]; // 0 diagonal, 1 up (gap in b), 2 left (gap in a)
    for (int i = 1; i <= n; i++) {
      h[i][0] = h[i - 1][0] + colScore(a, i - 1, b, -1);
      from[i][0] = 1;
    }
    for (int j = 1; j <= m; j++) {
      h[0][j] = h[0][j - 1] + colScore(a, -1, b, j - 1);
      from[0][j] = 2;
    }
    for (int i = 1; i <= n; i++) {
      for (int j = 1; j <= m; j++) {
        double diag = h[i - 1][j - 1] + colScore(a, i - 1, b, j - 1);
        double up = h[i - 1][j] + colScore(a, i - 1, b, -1);
        double left = h[i][j - 1] + colScore(a, -1, b, j - 1);
        // ties: diagonal, then up, then left
        if (diag >= up && diag >= left) { h[i][j] = diag; from[i][j] = 0; }
        else if (up >= left) { h[i][j] = up; from[i][j] = 1; }
        else { h[i][j] = left; from[i][j] = 2; }
      }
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
    return new Result(result, h[n][m]);
  }

  public Result align(String a, String b) {
    return align(List.of(a), List.of(b));
  }
}
