package nl.afkoens.phylotool.model;

import java.util.List;

/** Equal-length gapped rows ('-' is a gap), in the same order as ids. Checked on construction. */
public record Alignment(List<String> ids, List<String> rows) {
  public Alignment {
    if (ids.size() != rows.size()) throw new IllegalArgumentException("ids and rows differ in size");
    if (rows.stream().mapToInt(String::length).distinct().count() > 1)
      throw new IllegalArgumentException("alignment rows differ in length");
  }

  /** The number of columns; 0 for an empty alignment. */
  public int length() {
    return rows.isEmpty() ? 0 : rows.get(0).length();
  }
}
