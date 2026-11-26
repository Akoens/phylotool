package nl.afkoens.phylotool.msa;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;

import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.tree.Upgma;

/** Progressive MSA: UPGMA guide tree from pairwise NW p-distances, merged profile against profile. */
public class ProgressiveAligner {

  private final NeedlemanWunsch nw;

  public ProgressiveAligner(NeedlemanWunsch nw) {
    this.nw = nw;
  }

  public Alignment align(List<Sequence> seqs) {
    int n = seqs.size();
    List<String> ids = new ArrayList<>();
    double[][] d = new double[n][n];
    for (Sequence s : seqs) ids.add(s.id());
    // The pairwise alignments are independent; each pair writes only its own two cells. The stream
    // runs over all n * n cells, so the work splits evenly; cells on or below the diagonal are skipped.
    IntStream.range(0, n * n).parallel().forEach(cell -> {
      int i = cell / n, j = cell % n;
      if (j <= i) return;
      List<String> p = nw.align(seqs.get(i).residues(), seqs.get(j).residues()).rows();
      d[i][j] = d[j][i] = pDistance(p.get(0), p.get(1));
    });
    Tree guide = n == 1 ? Tree.leaf(ids.get(0)) : Upgma.build(new DistanceMatrix(ids, d));

    Map<String, String> byId = new HashMap<>();
    for (Sequence s : seqs) byId.put(s.id(), s.residues());
    Map<String, String> aligned = new HashMap<>();
    List<String> order = new ArrayList<>();
    List<String> rows = merge(guide, byId, order);
    for (int i = 0; i < order.size(); i++) aligned.put(order.get(i), rows.get(i));

    List<String> out = new ArrayList<>();
    for (String id : ids) out.add(aligned.get(id));
    return new Alignment(ids, out);
  }

  /** Returns the rows of the subtree; order receives the matching ids. */
  private List<String> merge(Tree t, Map<String, String> byId, List<String> order) {
    if (t.children().isEmpty()) {
      order.add(t.name());
      return List.of(byId.get(t.name()));
    }
    List<String> orderA = new ArrayList<>(), orderB = new ArrayList<>();
    List<String> a = merge(t.children().get(0), byId, orderA);
    List<String> b = merge(t.children().get(1), byId, orderB);
    order.addAll(orderA);
    order.addAll(orderB);
    return nw.align(a, b).rows();
  }

  private static double pDistance(String a, String b) {
    int compared = 0, diff = 0;
    for (int i = 0; i < a.length(); i++) {
      if (a.charAt(i) == '-' || b.charAt(i) == '-') continue;
      compared++;
      if (a.charAt(i) != b.charAt(i)) diff++;
    }
    return compared == 0 ? 1.0 : (double) diff / compared;
  }
}
