package nl.afkoens.phylotool.model;

import java.util.List;
import java.util.Locale;
import java.util.stream.Collectors;

/**
 * A node of a tree; leaves have a name and no children. An internal node may have a name too, such
 * as a bootstrap support value; Newick writes it after the closing parenthesis. length is the
 * branch to the parent.
 *
 * <p>Newick nests children in parentheses, writes each branch length after a colon with 6
 * decimals, and ends with a semicolon, for example {@code ((A:0.1,B:0.2)95:0.3,C:0.4);}.
 */
public record Tree(String name, double length, List<Tree> children) {

  /** A leaf with branch length 0. */
  public static Tree leaf(String name) {
    return new Tree(name, 0, List.of());
  }

  /** An unnamed internal node above the given children, with branch length 0. */
  public static Tree join(List<Tree> children) {
    return new Tree("", 0, children);
  }

  /** A copy of this node with another branch length. */
  public Tree withLength(double length) {
    return new Tree(name, length, children);
  }

  /** The tree as one Newick line. The root gets no branch length. */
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

  /**
   * Newick reserves whitespace and ( ) [ ] : ; , '. A name with any of them goes in single quotes,
   * and a quote inside it is doubled, as the Newick standard asks.
   */
  private static String quote(String name) {
    if (!name.matches(".*[\\s()\\[\\]:;,'].*")) return name;
    return "'" + name.replace("'", "''") + "'";
  }
}
