package nl.afkoens.phylotool.tree;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Tree;

/**
 * UPGMA clustering (Sokal and Michener 1958): repeatedly join the two closest clusters. The distance
 * from the new cluster ij to any other cluster k is the size-weighted average
 *
 * <pre>
 *   d(ij,k) = (d(i,k)·|i| + d(j,k)·|j|) / (|i| + |j|)
 * </pre>
 *
 * <p>where |i| is the number of sequences in cluster i, so every sequence counts equally. UPGMA
 * assumes a molecular clock, which is why the final tree uses neighbour joining instead; here only
 * the topology is used (as the MSA guide tree, ADR-4), so branch lengths stay 0. Ties: the first
 * closest pair in index order. Cost: O(n³) time, O(n²) memory.
 */
public final class Upgma {
  private Upgma() {}

  /** The UPGMA tree of the matrix, rooted, with branch lengths 0. */
  public static Tree build(DistanceMatrix m) {
    int n = m.ids().size();
    List<Tree> nodes = new ArrayList<>();
    List<Integer> size = new ArrayList<>();
    List<List<Double>> d = new ArrayList<>();
    for (int i = 0; i < n; i++) {
      nodes.add(Tree.leaf(m.ids().get(i)));
      size.add(1);
      List<Double> row = new ArrayList<>();
      for (double v : m.d()[i]) row.add(v);
      d.add(row);
    }
    while (nodes.size() > 1) {
      // Find the closest pair; strict <, so the first pair in index order wins ties.
      int bi = 0, bj = 1;
      for (int i = 0; i < nodes.size(); i++)
        for (int j = i + 1; j < nodes.size(); j++)
          if (d.get(i).get(j) < d.get(bi).get(bj)) { bi = i; bj = j; }
      // Row bi becomes the new cluster: size-weighted average of the two old rows.
      for (int k = 0; k < nodes.size(); k++) {
        if (k == bi || k == bj) continue;
        double avg = (d.get(bi).get(k) * size.get(bi) + d.get(bj).get(k) * size.get(bj)) / (size.get(bi) + size.get(bj));
        d.get(bi).set(k, avg);
        d.get(k).set(bi, avg);
      }
      // Join the two clusters in slot bi and drop slot bj with its row and column.
      nodes.set(bi, Tree.join(List.of(nodes.get(bi), nodes.get(bj))));
      size.set(bi, size.get(bi) + size.get(bj));
      nodes.remove(bj);
      size.remove(bj);
      d.remove(bj);
      for (List<Double> row : d) row.remove(bj);
    }
    return nodes.get(0);
  }
}
