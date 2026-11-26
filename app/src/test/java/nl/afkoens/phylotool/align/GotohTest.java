package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.msa.ProgressiveAligner;

class GotohTest {

  private static final ScoringMatrix UNIT = new MatchMismatch(Alphabet.DNA, 1, -1);

  // The three sequences of fasta/multi.fasta.
  private static final List<String> MULTI = List.of("ACGTACGT", "ACGTTGCA", "TTGACCAN");

  @Test
  void positiveGapCostsAreRejected() {
    assertThrows(IllegalArgumentException.class, () -> new AffineGap(1, -1));
    assertThrows(IllegalArgumentException.class, () -> new AffineGap(-1, 1));
  }

  // Two matches (+2) and one gap of length 2 (-5 - 1) beat any alignment with two gaps.
  @Test
  void oneLongGapIsCheaperThanTwoShortOnes() {
    ProfileAligner.Result r = new Gotoh(UNIT, new AffineGap(-5, -1)).align("AAAA", "AA");
    assertEquals(-4.0, r.score());
    assertTrue(r.rows().get(1).contains("--"), r.rows().get(1));
  }

  @Test
  void equalOpenAndExtendScoresLikeNeedlemanWunsch() {
    var gotoh = new Gotoh(MatchMismatch.dnaDefault(), new AffineGap(-2, -2));
    var nw = new NeedlemanWunsch(MatchMismatch.dnaDefault(), new LinearGap(-2));
    for (int i = 0; i < MULTI.size(); i++)
      for (int j = i + 1; j < MULTI.size(); j++)
        assertEquals(nw.align(MULTI.get(i), MULTI.get(j)).score(),
            gotoh.align(MULTI.get(i), MULTI.get(j)).score(), MULTI.get(i) + " " + MULTI.get(j));
  }

  @Test
  void scoreMatchesTheReturnedRows() {
    var gap = new AffineGap(-5, -1);
    ProfileAligner.Result r = new Gotoh(MatchMismatch.dnaDefault(), gap).align("ACGTTTACGGA", "ACGACGGTA");
    assertEquals(oracle(r.rows().get(0), r.rows().get(1), MatchMismatch.dnaDefault(), gap), r.score());
  }

  @Test
  void factoryPicksTheAlgorithmForTheGapModel() {
    ScoringMatrix scoring = MatchMismatch.dnaDefault();
    assertInstanceOf(NeedlemanWunsch.class, ProfileAligner.of(scoring, new LinearGap(-2)));
    assertInstanceOf(Gotoh.class, ProfileAligner.of(scoring, new AffineGap(-5, -1)));
  }

  @Test
  void progressiveAlignmentWorksWithAffineGaps() {
    List<Sequence> seqs = List.of(
        new Sequence("a", "ACGTACGTAC"), new Sequence("b", "ACGTCGTAC"),
        new Sequence("c", "ACGACGTTAC"), new Sequence("d", "TCGTACGTAC"));
    Alignment aln = new ProgressiveAligner(ProfileAligner.of(MatchMismatch.dnaDefault(), new AffineGap(-5, -1)))
        .align(seqs);
    for (int i = 0; i < seqs.size(); i++) {
      assertEquals(aln.rows().get(0).length(), aln.rows().get(i).length());
      assertEquals(seqs.get(i).residues(), aln.rows().get(i).replace("-", ""));
    }
  }

  /** Scores two gapped rows column by column: open for the first position of each gap run, extend after. */
  private static double oracle(String a, String b, ScoringMatrix scoring, GapPenalty gap) {
    double score = 0;
    for (int c = 0; c < a.length(); c++) {
      char x = a.charAt(c), y = b.charAt(c);
      if (x == '-') score += c > 0 && a.charAt(c - 1) == '-' ? gap.extend() : gap.open();
      else if (y == '-') score += c > 0 && b.charAt(c - 1) == '-' ? gap.extend() : gap.open();
      else score += scoring.score(x, y);
    }
    return score;
  }
}
