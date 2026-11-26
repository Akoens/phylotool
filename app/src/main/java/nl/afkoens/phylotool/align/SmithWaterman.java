package nl.afkoens.phylotool.align;

/**
 * Local alignment of two sequences (Smith-Waterman 1981) with linear gaps: the best-scoring pair of
 * substrings. Cell scores never drop below 0; the alignment ends at the highest cell and runs back
 * to the first cell with score 0.
 */
public class SmithWaterman {

  /** The local region as two gapped rows; starts are 1-based, and 0 when the score is 0. */
  public record Result(String rowA, String rowB, double score, int startA, int startB) {}

  private static final byte DIAGONAL = 0, UP = 1, LEFT = 2, STOP = 3;

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  public SmithWaterman(ScoringMatrix scoring, GapPenalty gap) {
    if (gap.open() != gap.extend()) throw new IllegalArgumentException("SmithWaterman needs linear gaps");
    this.scoring = scoring;
    this.gap = gap;
  }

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
        if (h <= 0) { h = 0; f = STOP; }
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

    StringBuilder rowA = new StringBuilder(), rowB = new StringBuilder();
    int i = bestI, j = bestJ;
    while (from[i][j] != STOP) {
      byte f = from[i][j];
      rowA.append(f == LEFT ? '-' : a.charAt(i - 1));
      rowB.append(f == UP ? '-' : b.charAt(j - 1));
      if (f != LEFT) i--;
      if (f != UP) j--;
    }
    return new Result(rowA.reverse().toString(), rowB.reverse().toString(), best, i + 1, j + 1);
  }
}
