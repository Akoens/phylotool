package nl.afkoens.phylotool.bootstrap;

import java.util.Collections;
import java.util.HashSet;
import java.util.Set;
import java.util.TreeSet;

import nl.afkoens.phylotool.model.Tree;

/**
 * The splits of a tree: one per internal edge, as the leaf names on the side that lacks the
 * alphabetically smallest leaf. Edges with one leaf on a side are left out, so the result does not
 * depend on where the tree is rooted.
 */
public final class Splits {
  private Splits() {}

  public static Set<Set<String>> of(Tree tree) {
    Set<String> all = leaves(tree);
    Set<Set<String>> out = new HashSet<>();
    for (Tree child : tree.children()) collect(child, all, out);
    return out;
  }

  private static void collect(Tree node, Set<String> all, Set<Set<String>> out) {
    if (node.children().isEmpty()) return;
    Set<String> split = split(leaves(node), all);
    if (split != null) out.add(split);
    for (Tree child : node.children()) collect(child, all, out);
  }

  /** The split of the edge above a node with the given leaves below it, or null for a trivial edge. */
  static Set<String> split(Set<String> below, Set<String> all) {
    Set<String> side = below;
    if (below.contains(Collections.min(all))) {
      side = new HashSet<>(all);
      side.removeAll(below);
    }
    return side.size() >= 2 && all.size() - side.size() >= 2 ? Set.copyOf(side) : null;
  }

  static Set<String> leaves(Tree node) {
    Set<String> out = new TreeSet<>();
    if (node.children().isEmpty()) out.add(node.name());
    for (Tree child : node.children()) out.addAll(leaves(child));
    return out;
  }
}
