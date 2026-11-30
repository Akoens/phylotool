package nl.afkoens.phylotool.align;

import java.util.List;

/**
 * Global alignment of two profiles (lists of equal-length gapped rows) with a linear gap penalty
 * (Needleman and Wunsch 1970). A plain pairwise alignment is the case of two single-row profiles.
 * A column pair scores the average over all row pairs; gap vs gap scores 0. Existing gaps are never
 * removed ("once a gap, always a gap").
 *
 * <p>Recurrence, for column i of a and column j of b (1-based):
 *
 * <pre>
 *   F(0,0) = 0
 *   F(i,0) = F(i-1,0) + gapA(i)            first column: all of a against gaps
 *   F(0,j) = F(0,j-1) + gapB(j)            first row: gaps against all of b
 *   F(i,j) = max( F(i-1,j-1) + pair(i,j),  diagonal: column i against column j
 *                 F(i-1,j)   + gapA(i),    up: column i against a new gap column
 *                 F(i,j-1)   + gapB(j) )   left: a new gap column against column j
 * </pre>
 *
 * <p>{@link ColumnScores} supplies pair, gapA and gapB. Ties resolve as diagonal, then up, then
 * left, so the output is deterministic. Cost: O(n·m) time for profiles of n and m columns (times
 * the number of distinct symbols per column), O(m) memory for scores and O(n·m) bytes for the
 * traceback.
 */
public class NeedlemanWunsch implements ProfileAligner {

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  /**
   * @param scoring the score of two residues (Strategy, ADR-5)
   * @param gap must be linear (open equals extend); affine gaps go to {@link Gotoh}
   */
  public NeedlemanWunsch(ScoringMatrix scoring, GapPenalty gap) {
    if (gap.open() != gap.extend()) throw new IllegalArgumentException("NeedlemanWunsch needs linear gaps; use Gotoh");
    this.scoring = scoring;
    this.gap = gap;
  }

  /** Match +2, mismatch -1, gap -2: the DNA defaults of story 2. */
  public static NeedlemanWunsch dnaDefaults() {
    return new NeedlemanWunsch(MatchMismatch.dnaDefault(), LinearGap.dnaDefault());
  }

  @Override
  public Result align(List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();
    ColumnScores col = new ColumnScores(scoring, gap.extend(), a, b);

    // Fill. F(i,j) only needs row i-1 and row i, so only two score rows are kept ("rolling rows").
    // The traceback cannot be rolled: it needs every cell to walk back, so it keeps one byte each.
    double[] prev = new double[m + 1], cur = new double[m + 1];
    byte[][] from = new byte[n + 1][m + 1]; // 0 diagonal, 1 up (gap in b), 2 left (gap in a)
    // First row F(0,j): only gaps against b, so every step comes from the left.
    for (int j = 1; j <= m; j++) {
      prev[j] = prev[j - 1] + col.gapB[j - 1];
      from[0][j] = 2;
    }
    for (int i = 1; i <= n; i++) {
      double gapA = col.gapA[i - 1]; // the same for the whole row, so read it once
      // First column F(i,0): only a against gaps, so the step comes from above.
      cur[0] = prev[0] + gapA;
      from[i][0] = 1;
      for (int j = 1; j <= m; j++) {
        double diag = prev[j - 1] + col.pair(i - 1, j - 1);
        double up = prev[j] + gapA;
        double left = cur[j - 1] + col.gapB[j - 1];
        // ties: diagonal, then up, then left
        if (diag >= up && diag >= left) { cur[j] = diag; from[i][j] = 0; }
        else if (up >= left) { cur[j] = up; from[i][j] = 1; }
        else { cur[j] = left; from[i][j] = 2; }
      }
      // Swap instead of copying: the old row is overwritten in the next round.
      double[] t = prev; prev = cur; cur = t;
    }

    // Traceback from the bottom-right cell to the top-left one. The moves come out in reverse order
    // (end of the alignment first); ColumnScores.rows reads them back to front.
    StringBuilder moves = new StringBuilder();
    for (int i = n, j = m; i > 0 || j > 0; ) {
      byte f = from[i][j];
      moves.append(f == 0 ? 'M' : f == 1 ? 'X' : 'Y');
      if (f != 2) i--;
      if (f != 1) j--;
    }
    return new Result(ColumnScores.rows(a, b, moves), prev[m]); // after the last swap prev holds row n
  }
}
