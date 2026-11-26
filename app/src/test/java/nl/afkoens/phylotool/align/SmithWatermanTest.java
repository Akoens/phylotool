package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertEquals;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alphabet;

class SmithWatermanTest {

  private static final SmithWaterman DNA = new SmithWaterman(MatchMismatch.dnaDefault(), LinearGap.dnaDefault());

  // Wikipedia Smith-Waterman example: match 3, mismatch -3, gap -2.
  @Test
  void textbookExample() {
    var sw = new SmithWaterman(new MatchMismatch(Alphabet.DNA, 3, -3), new LinearGap(-2));
    assertEquals(new SmithWaterman.Result("GTT-AC", "GTTGAC", 13.0, 2, 2), sw.align("TGTTACGG", "GGTTGACTA"));
  }

  @Test
  void nothingInCommonGivesAnEmptyAlignment() {
    assertEquals(new SmithWaterman.Result("", "", 0.0, 0, 0), DNA.align("AAAA", "CCCC"));
  }

  @Test
  void identicalSequencesAlignEndToEnd() {
    assertEquals(new SmithWaterman.Result("ACGT", "ACGT", 8.0, 1, 1), DNA.align("ACGT", "ACGT"));
  }

  @Test
  void theSharedCoreIsFoundInsideDifferentFlanks() {
    assertEquals(new SmithWaterman.Result("ACGTACG", "ACGTACG", 14.0, 5, 5),
        DNA.align("TTTTACGTACGTTTT", "CCCCACGTACGCCCC"));
  }
}
