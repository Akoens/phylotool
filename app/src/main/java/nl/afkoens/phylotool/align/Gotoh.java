package nl.afkoens.phylotool.align;

import java.util.List;

/**
 * Global alignment of two profiles with affine gaps (Gotoh 1982): a gap run costs open for its first
 * position and extend for each further one. Three states per cell:
 * M, column i of a against column j of b; X, column i of a against a gap; Y, a gap against column j of b.
 * As in NeedlemanWunsch, a column against a gap costs the gap penalty times the fraction of its rows
 * that hold a residue.
 */
public class Gotoh implements ProfileAligner {

  private static final double NONE = Double.NEGATIVE_INFINITY;
  private static final byte M = 0, X = 1, Y = 2;

  private final ScoringMatrix scoring;
  private final GapPenalty gap;

  public Gotoh(ScoringMatrix scoring, GapPenalty gap) {
    this.scoring = scoring;
    this.gap = gap;
  }

  /** The best of three scores and its state; ties resolve as M, then X, then Y. */
  private static byte best(double m, double x, double y) {
    if (m >= x && m >= y) return M;
    return x >= y ? X : Y;
  }

  private static double pick(byte state, double m, double x, double y) {
    return state == M ? m : state == X ? x : y;
  }

  @Override
  public Result align(List<String> a, List<String> b) {
    int n = a.get(0).length(), m = b.get(0).length();
    ColumnScores col = new ColumnScores(scoring, gap.extend(), a, b);

    // Rolling score rows per state. One traceback byte per cell: bits 0-1 hold the state before M,
    // bits 2-3 the state before X, bits 4-5 the state before Y.
    double[] pm = new double[m + 1], px = new double[m + 1], py = new double[m + 1];
    double[] cm = new double[m + 1], cx = new double[m + 1], cy = new double[m + 1];
    byte[][] from = new byte[n + 1][m + 1];

    pm[0] = 0;
    px[0] = py[0] = NONE;
    for (int j = 1; j <= m; j++) {
      double open = gap.open() * col.residuesB(j - 1), extend = gap.extend() * col.residuesB(j - 1);
      pm[j] = px[j] = NONE;
      byte s = best(pm[j - 1] + open, px[j - 1] + open, py[j - 1] + extend);
      py[j] = pick(s, pm[j - 1] + open, px[j - 1] + open, py[j - 1] + extend);
      from[0][j] = (byte) (s << 4);
    }
    for (int i = 1; i <= n; i++) {
      double openA = gap.open() * col.residuesA(i - 1), extendA = gap.extend() * col.residuesA(i - 1);
      cm[0] = cy[0] = NONE;
      byte s0 = best(pm[0] + openA, px[0] + extendA, py[0] + openA);
      cx[0] = pick(s0, pm[0] + openA, px[0] + extendA, py[0] + openA);
      from[i][0] = (byte) (s0 << 2);
      for (int j = 1; j <= m; j++) {
        byte sm = best(pm[j - 1], px[j - 1], py[j - 1]);
        cm[j] = pick(sm, pm[j - 1], px[j - 1], py[j - 1]) + col.pair(i - 1, j - 1);

        double xm = pm[j] + openA, xx = px[j] + extendA, xy = py[j] + openA;
        byte sx = best(xm, xx, xy);
        cx[j] = pick(sx, xm, xx, xy);

        double openB = gap.open() * col.residuesB(j - 1), extendB = gap.extend() * col.residuesB(j - 1);
        double ym = cm[j - 1] + openB, yx = cx[j - 1] + openB, yy = cy[j - 1] + extendB;
        byte sy = best(ym, yx, yy);
        cy[j] = pick(sy, ym, yx, yy);

        from[i][j] = (byte) (sm | sx << 2 | sy << 4);
      }
      double[] t = pm; pm = cm; cm = t;
      t = px; px = cx; cx = t;
      t = py; py = cy; cy = t;
    }

    byte state = best(pm[m], px[m], py[m]);
    double score = pick(state, pm[m], px[m], py[m]);
    StringBuilder moves = new StringBuilder();
    for (int i = n, j = m; i > 0 || j > 0; ) {
      byte f = from[i][j];
      if (state == M) {
        moves.append('M');
        state = (byte) (f & 3);
        i--;
        j--;
      } else if (state == X) {
        moves.append('X');
        state = (byte) (f >> 2 & 3);
        i--;
      } else {
        moves.append('Y');
        state = (byte) (f >> 4 & 3);
        j--;
      }
    }
    return new Result(ColumnScores.rows(a, b, moves), score);
  }
}
