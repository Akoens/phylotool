package nl.afkoens.phylotool.distance;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.io.InvalidInputException;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.DistanceMatrix;

/** Jukes-Cantor distances with pairwise deletion of gaps and ambiguity codes. */
public final class JukesCantor {
  private JukesCantor() {}

  /** @param maxGapFraction columns with a larger gap fraction are dropped first; 1.0 keeps all. */
  public static DistanceMatrix compute(Alignment aln, double maxGapFraction) {
    List<String> rows = filterColumns(aln, maxGapFraction);
    int n = rows.size();
    double[][] d = new double[n][n];
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        String a = rows.get(i), b = rows.get(j);
        int compared = 0, diff = 0;
        for (int c = 0; c < a.length(); c++) {
          char x = a.charAt(c), y = b.charAt(c);
          if (x == '-' || y == '-' || Alphabet.DNA.isAmbiguous(x) || Alphabet.DNA.isAmbiguous(y)) continue;
          compared++;
          if (x != y) diff++;
        }
        String pair = aln.ids().get(i) + " and " + aln.ids().get(j);
        if (compared == 0) throw new InvalidInputException("no comparable sites for " + pair);
        double p = (double) diff / compared;
        if (p >= 0.75) throw new InvalidInputException("saturated pair (p = " + p + "): " + pair);
        // + 0.0 turns the -0.0 of identical sequences into 0.0, so it never prints as -0.000000
        d[i][j] = d[j][i] = -0.75 * Math.log(1 - 4 * p / 3) + 0.0;
      }
    return new DistanceMatrix(aln.ids(), d);
  }

  private static List<String> filterColumns(Alignment aln, double maxGapFraction) {
    int n = aln.rows().size();
    List<StringBuilder> kept = new ArrayList<>();
    for (int i = 0; i < n; i++) kept.add(new StringBuilder());
    for (int c = 0; c < aln.length(); c++) {
      int gaps = 0;
      for (String r : aln.rows()) if (r.charAt(c) == '-') gaps++;
      if ((double) gaps / n > maxGapFraction) continue;
      for (int i = 0; i < n; i++) kept.get(i).append(aln.rows().get(i).charAt(c));
    }
    return kept.stream().map(StringBuilder::toString).toList();
  }
}
