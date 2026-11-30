package nl.afkoens.phylotool.tree;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Tree;

/**
 * Neighbour joining (Saitou and Nei 1987); the result is unrooted, written with a trifurcation at
 * the top. Unlike UPGMA it does not assume a molecular clock. With k active nodes, each round:
 *
 * <pre>
 *   r(i)    = sum over active j of d(i,j)                    net divergence of i
 *   Q(i,j)  = (k - 2)·d(i,j) - r(i) - r(j)                   join the pair with the lowest Q
 *   L(i)    = d(i,j)/2 + (r(i) - r(j)) / (2(k - 2))          branch from i to the new node u
 *   L(j)    = d(i,j) - L(i)
 *   d(u,x)  = (d(i,x) + d(j,x) - d(i,j)) / 2                 distance from u to every other node
 * </pre>
 *
 * <p>Q corrects plain closeness for how far each node is from all others, so two nodes on long
 * branches are not joined just because they are both far from the rest. When three nodes are left
 * they are joined to one centre, with each branch solved from the three distances. Negative branch
 * lengths, which NJ can produce on noisy data, are set to 0 (story 7). Ties: the lowest index pair.
 * Cost: O(n³) time, O(n²) memory. On an additive matrix it gives back the exact tree.
 */
public final class NeighborJoining {
  private NeighborJoining() {}

  /** The neighbour-joining tree of the matrix; needs at least 2 taxa. */
  public static Tree build(DistanceMatrix m) {
    int n = m.ids().size();
    if (n < 2) throw new IllegalArgumentException("need at least 2 taxa");
    double[][] d = new double[n][];
    List<Tree> nodes = new ArrayList<>();
    for (int i = 0; i < n; i++) {
      d[i] = m.d()[i].clone();
      nodes.add(Tree.leaf(m.ids().get(i)));
    }
    // Two taxa: one branch, split in half.
    if (n == 2) {
      double half = Math.max(0, d[0][1] / 2);
      return Tree.join(List.of(nodes.get(0).withLength(half), nodes.get(1).withLength(half)));
    }

    // active holds the indices still in play; a joined pair lives on in slot bi.
    List<Integer> active = new ArrayList<>();
    for (int i = 0; i < n; i++) active.add(i);
    while (active.size() > 3) {
      int k = active.size();
      double[] r = new double[n];
      for (int i : active) for (int j : active) r[i] += d[i][j];
      int bi = -1, bj = -1;
      double best = Double.POSITIVE_INFINITY; // strict <, so the lowest index pair wins ties
      for (int x = 0; x < k; x++)
        for (int y = x + 1; y < k; y++) {
          int i = active.get(x), j = active.get(y);
          double q = (k - 2) * d[i][j] - r[i] - r[j];
          if (q < best) { best = q; bi = i; bj = j; }
        }
      // Branch lengths from the two joined nodes to their new parent u.
      double li = d[bi][bj] / 2 + (r[bi] - r[bj]) / (2.0 * (k - 2));
      double lj = d[bi][bj] - li;
      Tree u = Tree.join(List.of(
          nodes.get(bi).withLength(Math.max(0, li)), nodes.get(bj).withLength(Math.max(0, lj))));
      // Slot bi becomes u: its distances to the others follow the update rule above.
      for (int x : active) {
        if (x == bi || x == bj) continue;
        double dist = (d[bi][x] + d[bj][x] - d[bi][bj]) / 2;
        d[bi][x] = dist;
        d[x][bi] = dist;
      }
      nodes.set(bi, u);
      active.remove(Integer.valueOf(bj));
    }
    // Three nodes left: join them to one centre. Each branch follows from the three pair distances,
    // for example L(a) = (d(a,b) + d(a,c) - d(b,c)) / 2.
    int a = active.get(0), b = active.get(1), c = active.get(2);
    double la = (d[a][b] + d[a][c] - d[b][c]) / 2;
    double lb = (d[a][b] + d[b][c] - d[a][c]) / 2;
    double lc = (d[a][c] + d[b][c] - d[a][b]) / 2;
    return Tree.join(List.of(
        nodes.get(a).withLength(Math.max(0, la)),
        nodes.get(b).withLength(Math.max(0, lb)),
        nodes.get(c).withLength(Math.max(0, lc))));
  }
}
