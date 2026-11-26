package nl.afkoens.phylotool.model;

import java.util.List;
import java.util.Locale;
import java.util.stream.Collectors;

/**
 * A node of a tree; leaves have a name and no children. An internal node may have a name too, such
 * as a bootstrap support value; Newick writes it after the closing parenthesis.
 */
public record Tree(String name, double length, List<Tree> children) {

  public static Tree leaf(String name) {
    return new Tree(name, 0, List.of());
  }

  public static Tree join(List<Tree> children) {
    return new Tree("", 0, children);
  }

  public Tree withLength(double length) {
    return new Tree(name, length, children);
  }

  public String toNewick() {
    return write(true) + ";\n";
  }

  private String write(boolean root) {
    String s = children.isEmpty()
        ? quote(name)
        : children.stream().map(c -> c.write(false)).collect(Collectors.joining(",", "(", ")"))
            + (name.isEmpty() ? "" : quote(name));
    return root ? s : s + ":" + String.format(Locale.ROOT, "%.6f", length);
  }

  private static String quote(String name) {
    if (!name.matches(".*[\\s()\\[\\]:;,'].*")) return name;
    return "'" + name.replace("'", "''") + "'";
  }
}
