package nl.afkoens.phylotool.distance;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;

/**
 * Pairwise distances from an alignment. For each pair of rows, p is the fraction of differing sites
 * among the compared sites, and the {@link DistanceModel} turns p into a distance.
 *
 * <p>Pairwise deletion: a column where either row has a gap or an ambiguity code is left out for
 * that pair only, so one gappy sequence does not cost the other pairs any sites. Before that, the
 * optional gap-fraction filter drops whole columns from every pair (story 6). Cost: O(n²·L) for n
 * rows of length L.
 */
public class DistanceCalculator {

  private final DistanceModel model;

  /** @param model turns p into a distance and names the alphabet (Strategy, ADR-5) */
  public DistanceCalculator(DistanceModel model) {
    this.model = model;
  }

  /**
   * @param maxGapFraction columns with a larger gap fraction are dropped first; 1.0 keeps all.
   * @throws InvalidInputException when a pair has no comparable site, or the model is saturated for
   *     some pair (all such pairs are named)
   */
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
        if (Double.isInfinite(d[i][j])) saturated.add(pair); // collect all, report once below
      }
    if (!saturated.isEmpty())
      throw new InvalidInputException("saturated pairs (distance undefined): " + String.join(", ", saturated));
    return new DistanceMatrix(aln.ids(), d);
  }

  /** The rows without the columns whose fraction of gaps is above maxGapFraction. */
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
