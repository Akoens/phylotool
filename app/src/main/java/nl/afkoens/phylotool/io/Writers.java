package nl.afkoens.phylotool.io;

import java.util.Locale;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;

/** Writes results as text: aligned FASTA and PHYLIP. Newick lives in {@link nl.afkoens.phylotool.model.Tree}. */
public final class Writers {
  private Writers() {}

  /** One header line and one unwrapped row per sequence, in alignment order. */
  public static String fasta(Alignment a) {
    StringBuilder sb = new StringBuilder();
    for (int i = 0; i < a.ids().size(); i++)
      sb.append('>').append(a.ids().get(i)).append('\n').append(a.rows().get(i)).append('\n');
    return sb.toString();
  }

  /** Relaxed PHYLIP: ids are not truncated or padded to 10 characters. */
  public static String phylip(DistanceMatrix m) {
    StringBuilder sb = new StringBuilder().append(m.ids().size()).append('\n');
    for (int i = 0; i < m.ids().size(); i++) {
      sb.append(m.ids().get(i));
      for (double v : m.d()[i]) sb.append(' ').append(String.format(Locale.ROOT, "%.6f", v));
      sb.append('\n');
    }
    return sb.toString();
  }
}
