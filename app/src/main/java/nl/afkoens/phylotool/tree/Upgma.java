package nl.afkoens.phylotool.tree;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Tree;

/** UPGMA clustering. Only the topology is used (as a guide tree), so branch lengths stay 0. */
public final class Upgma {
  private Upgma() {}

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
      int bi = 0, bj = 1;
      for (int i = 0; i < nodes.size(); i++)
        for (int j = i + 1; j < nodes.size(); j++)
          if (d.get(i).get(j) < d.get(bi).get(bj)) { bi = i; bj = j; }
      for (int k = 0; k < nodes.size(); k++) {
        if (k == bi || k == bj) continue;
        double avg = (d.get(bi).get(k) * size.get(bi) + d.get(bj).get(k) * size.get(bj)) / (size.get(bi) + size.get(bj));
        d.get(bi).set(k, avg);
        d.get(k).set(bi, avg);
      }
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
