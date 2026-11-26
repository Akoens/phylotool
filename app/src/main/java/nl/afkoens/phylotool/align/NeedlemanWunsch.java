package nl.afkoens.phylotool.align;

import java.util.List;

/**
 * Global alignment of two profiles (lists of equal-length gapped rows) with a linear gap penalty.
 * A plain pairwise alignment is the case of two single-row profiles. A column pair scores the
 * average over all row pairs; gap vs gap scores 0. Existing gaps are never removed.
 */
public class NeedlemanWunsch implements ProfileAligner {

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  /** @param gap must be linear (open equals extend); affine gaps go to {@link Gotoh}. */
  public NeedlemanWunsch(ScoringMatrix scoring, GapPenalty gap) {
    if (gap.open() != gap.extend()) throw new IllegalArgumentException("NeedlemanWunsch needs linear gaps; use Gotoh");
    this.scoring = scoring;
    this.gap = gap;
  }

  public static NeedlemanWunsch dnaDefaults() {
    return new NeedlemanWunsch(MatchMismatch.dnaDefault(), LinearGap.dnaDefault());
  }

  @Override
  public Result align(List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();
    ColumnScores col = new ColumnScores(scoring, gap.extend(), a, b);

    // Only the previous and the current row of scores are kept; the traceback keeps every cell.
    double[] prev = new double[m + 1], cur = new double[m + 1];
    byte[][] from = new byte[n + 1][m + 1]; // 0 diagonal, 1 up (gap in b), 2 left (gap in a)
    for (int j = 1; j <= m; j++) {
      prev[j] = prev[j - 1] + col.gapB(j - 1);
      from[0][j] = 2;
    }
    for (int i = 1; i <= n; i++) {
      double gapA = col.gapA(i - 1);
      cur[0] = prev[0] + gapA;
      from[i][0] = 1;
      for (int j = 1; j <= m; j++) {
        double diag = prev[j - 1] + col.pair(i - 1, j - 1);
        double up = prev[j] + gapA;
        double left = cur[j - 1] + col.gapB(j - 1);
        // ties: diagonal, then up, then left
        if (diag >= up && diag >= left) { cur[j] = diag; from[i][j] = 0; }
        else if (up >= left) { cur[j] = up; from[i][j] = 1; }
        else { cur[j] = left; from[i][j] = 2; }
      }
      double[] t = prev; prev = cur; cur = t;
    }

    StringBuilder moves = new StringBuilder();
    for (int i = n, j = m; i > 0 || j > 0; ) {
      byte f = from[i][j];
      moves.append(f == 0 ? 'M' : f == 1 ? 'X' : 'Y');
      if (f != 2) i--;
      if (f != 1) j--;
    }
    return new Result(ColumnScores.rows(a, b, moves), prev[m]);
  }
}
