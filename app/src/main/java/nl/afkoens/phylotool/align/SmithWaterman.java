package nl.afkoens.phylotool.align;

/**
 * Local alignment of two sequences (Smith and Waterman 1981) with linear gaps: the best-scoring pair
 * of substrings, for finding a conserved region in otherwise different sequences.
 *
 * <pre>
 *   H(i,0) = H(0,j) = 0
 *   H(i,j) = max( 0,                                   start a new local alignment here
 *                 H(i-1,j-1) + score(a[i], b[j]),
 *                 H(i-1,j)   + gap,
 *                 H(i,j-1)   + gap )
 * </pre>
 *
 * <p>The 0 is the only change from Needleman-Wunsch: a region that scores below zero is cut off
 * instead of dragging the rest down. The alignment ends at the highest cell and runs back to the
 * first cell with score 0. Ties: diagonal, then up, then left; among equally high cells the one
 * with the smallest i, then the smallest j. Cost: O(n·m) time, O(m) memory for scores and O(n·m)
 * bytes for the traceback.
 *
 * <p>Unlike the global aligners it takes two plain sequences, not profiles, and it does not
 * implement {@link ProfileAligner}: a local result also needs start positions (ADR-8).
 */
public class SmithWaterman {

  /** The local region as two gapped rows; starts are 1-based, and 0 when the score is 0. */
  public record Result(String rowA, String rowB, double score, int startA, int startB) {}

  private static final byte DIAGONAL = 0, UP = 1, LEFT = 2, STOP = 3;

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  /** @param gap must be linear (open equals extend) */
  public SmithWaterman(ScoringMatrix scoring, GapPenalty gap) {
    if (gap.open() != gap.extend()) throw new IllegalArgumentException("SmithWaterman needs linear gaps");
    this.scoring = scoring;
    this.gap = gap;
  }

  /** The best local alignment of a and b, or an empty one when no pair of residues scores above 0. */
  public Result align(String a, String b) {
    int n = a.length(), m = b.length();
    double[] prev = new double[m + 1], cur = new double[m + 1];
    byte[][] from = new byte[n + 1][m + 1];
    for (byte[] row : from) java.util.Arrays.fill(row, STOP);
    double best = 0;
    int bestI = 0, bestJ = 0;
    for (int i = 1; i <= n; i++) {
      cur[0] = 0;
      for (int j = 1; j <= m; j++) {
        double diag = prev[j - 1] + scoring.score(a.charAt(i - 1), b.charAt(j - 1));
        double up = prev[j] + gap.extend();
        double left = cur[j - 1] + gap.extend();
        // ties: diagonal, then up, then left
        double h;
        byte f;
        if (diag >= up && diag >= left) { h = diag; f = DIAGONAL; }
        else if (up >= left) { h = up; f = UP; }
        else { h = left; f = LEFT; }
        if (h <= 0) { h = 0; f = STOP; } // the local floor: nothing worth keeping ends here
        cur[j] = h;
        from[i][j] = f;
        if (h > best) { // strictly higher, so on a tie the smallest i, then the smallest j wins
          best = h;
          bestI = i;
          bestJ = j;
        }
      }
      double[] t = prev; prev = cur; cur = t;
    }
    if (best == 0) return new Result("", "", 0.0, 0, 0);

    // Traceback from the best cell until a STOP cell: that is where the local region starts.
    StringBuilder rowA = new StringBuilder(), rowB = new StringBuilder();
    int i = bestI, j = bestJ;
    while (from[i][j] != STOP) {
      byte f = from[i][j];
      rowA.append(f == LEFT ? '-' : a.charAt(i - 1));
      rowB.append(f == UP ? '-' : b.charAt(j - 1));
      if (f != LEFT) i--;
      if (f != UP) j--;
    }
    // i and j now point at the cell before the region, so the 1-based start is i + 1 and j + 1.
    return new Result(rowA.reverse().toString(), rowB.reverse().toString(), best, i + 1, j + 1);
  }
}
