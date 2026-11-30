package nl.afkoens.phylotool.msa;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;

import nl.afkoens.phylotool.align.ProfileAligner;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.tree.Upgma;

/**
 * Progressive multiple sequence alignment (Feng and Doolittle 1987), in three steps:
 *
 * <ol>
 *   <li>Align every pair of sequences and turn each pairwise alignment into a p-distance (the
 *       fraction of differing sites, gaps left out).
 *   <li>Build a guide tree from those distances with {@link Upgma} (ADR-4). It decides the order
 *       of merging: the most similar sequences are aligned first.
 *   <li>Walk the guide tree bottom-up. At each internal node, align the profile of its left subtree
 *       against the profile of its right subtree with the {@link ProfileAligner}.
 * </ol>
 *
 * <p>Gaps placed in an early merge are never removed later ("once a gap, always a gap"), which is
 * why the order matters. Cost: n(n-1)/2 pairwise alignments of O(L²) each, then n-1 profile merges.
 */
public class ProgressiveAligner {

  private final ProfileAligner nw;

  /** @param nw the pairwise and profile aligner (Strategy, ADR-5) */
  public ProgressiveAligner(ProfileAligner nw) {
    this.nw = nw;
  }

  /** Aligns all sequences; the rows come back in input order. */
  public Alignment align(List<Sequence> seqs) {
    int n = seqs.size();
    List<String> ids = new ArrayList<>();
    double[][] d = new double[n][n];
    for (Sequence s : seqs) ids.add(s.id());
    // Step 1: all pairwise distances. The pairwise alignments are independent, and each pair writes
    // only its own two cells, so they run in parallel without locks. The stream runs over all n * n
    // cells, so the work splits evenly; cells on or below the diagonal are skipped.
    IntStream.range(0, n * n).parallel().forEach(cell -> {
      int i = cell / n, j = cell % n;
      if (j <= i) return;
      List<String> p = nw.align(seqs.get(i).residues(), seqs.get(j).residues()).rows();
      d[i][j] = d[j][i] = pDistance(p.get(0), p.get(1));
    });
    // Step 2: the guide tree. A single sequence is its own tree.
    Tree guide = n == 1 ? Tree.leaf(ids.get(0)) : Upgma.build(new DistanceMatrix(ids, d));

    // Step 3: merge along the tree. The rows come out in tree order, so they are put back in input
    // order through their ids before returning.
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

  /**
   * Aligns the subtree below t and returns its rows; order receives the matching ids. A leaf is a
   * profile of one row; an internal node aligns the profiles of its two children.
   */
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

  /** The fraction of differing sites between two aligned rows, over the columns without a gap. */
  private static double pDistance(String a, String b) {
    int compared = 0, diff = 0;
    for (int i = 0; i < a.length(); i++) {
      if (a.charAt(i) == '-' || b.charAt(i) == '-') continue;
      compared++;
      if (a.charAt(i) != b.charAt(i)) diff++;
    }
    return compared == 0 ? 1.0 : (double) diff / compared; // no shared site: treat as unrelated
  }
}
