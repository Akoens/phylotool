package nl.afkoens.phylotool.bootstrap;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;
import java.util.function.Function;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Tree;

/**
 * Bootstrap support (Felsenstein 1985): resample alignment columns with replacement, rebuild the
 * tree, and count how often each split of the original tree comes back. The support of an edge is
 * stored as the name of the node below it, as a percentage.
 */
public class Bootstrap {

  private final Function<Alignment, Tree> treeBuilder;
  private final int replicates;
  private final long seed;
  private int skipped;

  public Bootstrap(Function<Alignment, Tree> treeBuilder, int replicates, long seed) {
    this.treeBuilder = treeBuilder;
    this.replicates = replicates;
    this.seed = seed;
  }

  public Tree annotate(Alignment alignment, Tree original) {
    Random random = new Random(seed); // one generator for all replicates, in order
    int length = alignment.length();
    Map<Set<String>, Integer> hits = new HashMap<>();
    int ran = 0;
    skipped = 0;
    for (int r = 0; r < replicates; r++) {
      int[] columns = new int[length];
      for (int c = 0; c < length; c++) columns[c] = random.nextInt(length);
      List<String> rows = new ArrayList<>();
      for (String row : alignment.rows()) {
        StringBuilder sb = new StringBuilder(length);
        for (int c : columns) sb.append(row.charAt(c));
        rows.add(sb.toString());
      }
      Tree tree;
      try {
        tree = treeBuilder.apply(new Alignment(alignment.ids(), rows));
      } catch (InvalidInputException e) {
        skipped++; // for example saturated distances in this replicate
        continue;
      }
      ran++;
      for (Set<String> split : Splits.of(tree)) hits.merge(split, 1, Integer::sum);
    }
    if (ran == 0) throw new InvalidInputException("all replicates failed");
    return label(original, Splits.leaves(original), hits, ran, true);
  }

  /** The number of replicates the last annotate skipped. */
  public int skipped() {
    return skipped;
  }

  private static Tree label(Tree node, Set<String> all, Map<Set<String>, Integer> hits, int ran, boolean root) {
    if (node.children().isEmpty()) return node;
    List<Tree> children = new ArrayList<>();
    for (Tree child : node.children()) children.add(label(child, all, hits, ran, false));
    Set<String> split = root ? null : Splits.split(Splits.leaves(node), all);
    String name = split == null ? "" : String.valueOf(Math.round(100.0 * hits.getOrDefault(split, 0) / ran));
    return new Tree(name, node.length(), children);
  }
}
