package nl.afkoens.phylotool.distance;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;

/** Pairwise distances from an alignment, with pairwise deletion of gaps and ambiguity codes. */
public class DistanceCalculator {

  private final DistanceModel model;

  public DistanceCalculator(DistanceModel model) {
    this.model = model;
  }

  /** @param maxGapFraction columns with a larger gap fraction are dropped first; 1.0 keeps all. */
  public DistanceMatrix compute(Alignment aln, double maxGapFraction) {
    List<String> rows = filterColumns(aln, maxGapFraction);
    int n = rows.size();
    double[][] d = new double[n][n];
    List<String> saturated = new ArrayList<>();
    Alphabet alphabet = model.alphabet();
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        String a = rows.get(i), b = rows.get(j);
        int compared = 0, diff = 0;
        for (int c = 0; c < a.length(); c++) {
          char x = a.charAt(c), y = b.charAt(c);
          if (x == '-' || y == '-' || alphabet.isAmbiguous(x) || alphabet.isAmbiguous(y)) continue;
          compared++;
          if (x != y) diff++;
        }
        String pair = aln.ids().get(i) + " and " + aln.ids().get(j);
        if (compared == 0) throw new InvalidInputException("no comparable sites for " + pair);
        d[i][j] = d[j][i] = model.distance((double) diff / compared);
        if (Double.isInfinite(d[i][j])) saturated.add(pair);
      }
    if (!saturated.isEmpty())
      throw new InvalidInputException("saturated pairs (distance undefined): " + String.join(", ", saturated));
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
