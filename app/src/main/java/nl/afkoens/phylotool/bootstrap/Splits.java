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
 *
 * <p>Cutting an edge splits the leaves into two sides. Example: {@code ((A,B),(C,D))} has one
 * internal edge, between AB and CD. A is the smallest name, so the split is stored as {C, D}. Always
 * storing the side without the smallest leaf gives each split exactly one form, so the same split
 * from two differently rooted trees compares equal. An edge to a single leaf separates that leaf
 * from the rest in every tree, so it carries no information and is left out.
 */
public final class Splits {
  private Splits() {}

  /** Every non-trivial split of the tree. */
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

  /** The leaf names below a node, sorted. */
  static Set<String> leaves(Tree node) {
    Set<String> out = new TreeSet<>();
    if (node.children().isEmpty()) out.add(node.name());
    for (Tree child : node.children()) out.addAll(leaves(child));
    return out;
  }
}
