package nl.afkoens.phylotool.io;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;

/** Reads what Writers.phylip writes: a line with n, then n lines of "id v1 ... vn". */
public class PhylipReader extends ReaderTemplate<DistanceMatrix> {

  @Override
  protected DistanceMatrix parse(String raw) {
    List<String> lines = raw.lines().map(String::strip).filter(l -> !l.isEmpty()).toList();
    if (lines.isEmpty()) throw new InvalidInputException("empty matrix file");
    int n;
    try {
      n = Integer.parseInt(lines.get(0));
    } catch (NumberFormatException e) {
      throw new InvalidInputException("first line must be the number of taxa, got '" + lines.get(0) + "'");
    }
    if (n < 1) throw new InvalidInputException("number of taxa must be positive, got " + n);
    if (lines.size() - 1 != n)
      throw new InvalidInputException("expected " + n + " rows, found " + (lines.size() - 1));

    List<String> ids = new ArrayList<>();
    double[][] d = new double[n][n];
    for (int i = 0; i < n; i++) {
      String[] tokens = lines.get(i + 1).split("\\s+");
      if (tokens.length != n + 1)
        throw new InvalidInputException("row " + tokens[0] + ": expected " + n + " values, found "
            + (tokens.length - 1));
      ids.add(tokens[0]);
      for (int j = 0; j < n; j++) {
        try {
          d[i][j] = Double.parseDouble(tokens[j + 1]);
        } catch (NumberFormatException e) {
          throw new InvalidInputException("row " + tokens[0] + ": '" + tokens[j + 1] + "' is not a number");
        }
      }
    }
    return new DistanceMatrix(ids, d);
  }

  @Override
  protected DistanceMatrix validate(DistanceMatrix m) {
    double[][] d = m.d();
    for (int i = 0; i < d.length; i++) {
      String id = m.ids().get(i);
      if (d[i][i] != 0) throw new InvalidInputException("row " + id + ": diagonal is not 0");
      for (int j = 0; j < d.length; j++) {
        if (!Double.isFinite(d[i][j]) || d[i][j] < 0)
          throw new InvalidInputException("row " + id + ": distances must be finite and not negative");
        if (Math.abs(d[i][j] - d[j][i]) > 1e-9)
          throw new InvalidInputException("matrix is not symmetric at " + id + ", " + m.ids().get(j));
      }
    }
    return m;
  }
}
