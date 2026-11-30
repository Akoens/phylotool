package nl.afkoens.phylotool;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.net.URISyntaxException;
import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.align.LinearGap;
import nl.afkoens.phylotool.align.MatchMismatch;
import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import nl.afkoens.phylotool.tree.NeighborJoining;

class PipelineTest {

  // Wikipedia Needleman-Wunsch example: match 1, mismatch -1, gap -1, optimal score 0.
  @Test
  void needlemanWunschMatchesTextbookScore() {
    var r = new NeedlemanWunsch(new MatchMismatch(Alphabet.DNA, 1, -1), new LinearGap(-1)).align("GCATGCG", "GATTACA");
    assertEquals(0, r.score());
    assertEquals("GCATGCG", r.rows().get(0).replace("-", ""));
    assertEquals("GATTACA", r.rows().get(1).replace("-", ""));
  }

  @Test
  void msaRowsAreEqualLengthAndUngapToInput() {
    List<Sequence> seqs = List.of(
        new Sequence("a", "ACGTACGTAC"), new Sequence("b", "ACGTCGTAC"),
        new Sequence("c", "ACGACGTTAC"), new Sequence("d", "TCGTACGTAC"));
    Alignment aln = new ProgressiveAligner(new NeedlemanWunsch(MatchMismatch.dnaDefault(), new LinearGap(-2))).align(seqs);
    assertEquals(List.of("a", "b", "c", "d"), aln.ids());
    for (int i = 0; i < seqs.size(); i++)
      assertEquals(seqs.get(i).residues(), aln.rows().get(i).replace("-", ""));
  }

  @Test
  void jukesCantorOnOneDifferenceInTenSites() {
    var aln = new Alignment(List.of("a", "b"), List.of("ACGTACGTAC", "ACGTACGTAA"));
    double p = 0.1;
    assertEquals(-0.75 * Math.log(1 - 4 * p / 3), new DistanceCalculator(new JukesCantor()).compute(aln, 1.0).d()[0][1], 1e-12);
  }

  // Y in the last column is skipped, so 9 sites are compared and none differ.
  @Test
  void jukesCantorIgnoresAmbiguousPositions() {
    var aln = new Alignment(List.of("a", "b"), List.of("ACGTACGTAC", "ACGTACGTAY"));
    assertEquals(0.0, new DistanceCalculator(new JukesCantor()).compute(aln, 1.0).d()[0][1]);
  }

  @Test
  void saturatedPairIsReported() {
    var aln = new Alignment(List.of("a", "b"), List.of("ACGT", "CATG"));
    assertThrows(InvalidInputException.class, () -> new DistanceCalculator(new JukesCantor()).compute(aln, 1.0));
  }

  // Classic additive 4-taxon tree: NJ must recover the exact branch lengths.
  @Test
  void neighborJoiningRecoversAdditiveTree() {
    double[][] d = {{0, 3, 5, 6}, {3, 0, 6, 7}, {5, 6, 0, 3}, {6, 7, 3, 0}};
    Tree t = NeighborJoining.build(new DistanceMatrix(List.of("A", "B", "C", "D"), d));
    assertEquals("((A:1.000000,B:2.000000):3.000000,C:1.000000,D:2.000000);\n", t.toNewick());
  }

  @Test
  void newickQuotesSpecialCharacters() {
    var t = Tree.join(List.of(Tree.leaf("a b"), Tree.leaf("it's")));
    assertEquals("('a b':0.000000,'it''s':0.000000);\n", t.toNewick());
  }

  @Test
  void cliWritesNewickToStdout() throws URISyntaxException {
    var out = new ByteArrayOutputStream();
    var old = System.out;
    System.setOut(new PrintStream(out));
    try {
      var path = Path_of("/fasta/multi.fasta");
      int code = new picocli.CommandLine(new nl.afkoens.phylotool.cli.App()).execute("run", path);
      assertEquals(0, code);
    } finally {
      System.setOut(old);
    }
    String s = out.toString();
    assertTrue(s.startsWith("(") && s.endsWith(");\n"), s);
    assertTrue(s.contains("seq1") && s.contains("seq2") && s.contains("seq3"));
  }

  private static String Path_of(String resource) throws URISyntaxException {
    return java.nio.file.Path.of(PipelineTest.class.getResource(resource).toURI()).toString();
  }
}
