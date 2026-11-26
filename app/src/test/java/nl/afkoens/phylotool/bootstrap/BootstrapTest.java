package nl.afkoens.phylotool.bootstrap;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import java.util.Set;
import java.util.function.Function;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.tree.NeighborJoining;

class BootstrapTest {

  private static final Function<Alignment, Tree> NJ =
      aln -> NeighborJoining.build(new DistanceCalculator(new JukesCantor()).compute(aln, 1.0));

  private static Tree node(Tree... children) {
    return Tree.join(List.of(children));
  }

  private static Tree leaf(String name) {
    return Tree.leaf(name);
  }

  // 200 columns: a equals b, c equals d, and a differs from c in 40 columns.
  private static Alignment twoPairs() {
    String a = "A".repeat(200), c = "A".repeat(160) + "C".repeat(40);
    return new Alignment(List.of("a", "b", "c", "d"), List.of(a, a, c, c));
  }

  // --- Splits ---

  @Test
  void splitsAreTheSidesWithoutTheSmallestLeaf() {
    Tree t = node(node(leaf("a"), leaf("b")), leaf("c"), node(leaf("d"), leaf("e")));
    assertEquals(Set.of(Set.of("c", "d", "e"), Set.of("d", "e")), Splits.of(t));
  }

  @Test
  void splitsDoNotDependOnWhereTheTreeIsRooted() {
    Tree t = node(leaf("a"), leaf("b"), node(leaf("c"), node(leaf("d"), leaf("e"))));
    assertEquals(Set.of(Set.of("c", "d", "e"), Set.of("d", "e")), Splits.of(t));
  }

  // --- Newick with support values ---

  @Test
  void internalNodeNamesAreWrittenAfterTheClosingParenthesis() {
    Tree t = node(new Tree("100", 0.5, List.of(leaf("a"), leaf("b"))), leaf("c"), leaf("d"));
    assertTrue(t.toNewick().contains(")100:"), t.toNewick());
  }

  // --- Bootstrap ---

  @Test
  void aClearSplitGetsFullSupport() {
    Alignment aln = twoPairs();
    String newick = new Bootstrap(NJ, 50, 1).annotate(aln, NJ.apply(aln)).toNewick();
    assertTrue(Pattern.compile("\\)100:").matcher(newick).find(), newick);
    assertEquals(1, Pattern.compile("\\)\\d+").matcher(newick).results().count(), newick);
  }

  @Test
  void theSameSeedGivesTheSameTree() {
    Alignment aln = twoPairs();
    Tree original = NJ.apply(aln);
    assertEquals(new Bootstrap(NJ, 50, 3).annotate(aln, original).toNewick(),
        new Bootstrap(NJ, 50, 3).annotate(aln, original).toNewick());
  }

  @Test
  void failingEveryReplicateIsReported() {
    Alignment aln = twoPairs();
    Function<Alignment, Tree> failing = x -> {
      throw new InvalidInputException("saturated");
    };
    String message = assertThrows(InvalidInputException.class,
        () -> new Bootstrap(failing, 5, 1).annotate(aln, NJ.apply(aln))).getMessage();
    assertTrue(message.contains("all replicates failed"), message);
  }
}
