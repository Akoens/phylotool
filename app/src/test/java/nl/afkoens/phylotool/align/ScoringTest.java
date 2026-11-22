package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alphabet;

class ScoringTest {

  @Test
  void dnaDefaultScoresMatchMismatchAndWildcard() {
    ScoringMatrix s = MatchMismatch.dnaDefault();
    assertEquals(2, s.score('A', 'A'));
    assertEquals(-1, s.score('A', 'C'));
    assertEquals(0, s.score('N', 'A'));
    assertEquals(0, s.score('A', 'N'));
  }

  @Test
  void iupacAmbiguityCodesScoreZeroLikeN() {
    ScoringMatrix s = MatchMismatch.dnaDefault();
    assertEquals(0, s.score('Y', 'C'));
    assertEquals(0, s.score('A', 'R'));
    assertEquals(0, s.score('Y', 'Y'));
  }

  @Test
  void linearGapCostsTheSameToOpenAndExtend() {
    GapPenalty g = new LinearGap(-2);
    assertEquals(-2, g.open());
    assertEquals(-2, g.extend());
  }

  @Test
  void positiveGapPenaltyIsRejected() {
    assertThrows(IllegalArgumentException.class, () -> new LinearGap(1));
  }

  @Test
  void needlemanWunschScoresThroughTheGivenStrategies() {
    var nw = new NeedlemanWunsch((a, b) -> a == b ? 5 : -4, new LinearGap(-3));
    assertEquals(10.0, nw.align("AC", "AC").score());
  }

  // Tie order: diagonal, then up, then left.
  @Test
  void tiesAreBrokenInFixedOrder() {
    var nw = new NeedlemanWunsch(new MatchMismatch(Alphabet.DNA, 1, -1), new LinearGap(-1));
    assertEquals(List.of("-A", "AA"), nw.align("A", "AA").rows());
  }

  @Test
  void dnaAlphabetHoldsBasesAndWildcardOnly() {
    assertTrue(Alphabet.DNA.contains('A'));
    assertTrue(Alphabet.DNA.contains('N'));
    assertFalse(Alphabet.DNA.contains('X'));
    assertFalse(Alphabet.DNA.contains('-'));
  }

  @Test
  void dnaAlphabetKnowsTheIupacAmbiguityCodes() {
    for (char c : "NRYSWKMBDHV".toCharArray()) {
      assertTrue(Alphabet.DNA.contains(c), String.valueOf(c));
      assertTrue(Alphabet.DNA.isAmbiguous(c), String.valueOf(c));
    }
    assertFalse(Alphabet.DNA.isAmbiguous('A'));
    assertFalse(Alphabet.DNA.isAmbiguous('X'));
  }
}
