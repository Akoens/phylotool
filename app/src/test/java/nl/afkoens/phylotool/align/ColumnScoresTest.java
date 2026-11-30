package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

class ColumnScoresTest {

  @Test
  void nonAsciiSymbolIsRejected() {
    var nw = new NeedlemanWunsch(MatchMismatch.dnaDefault(), new LinearGap(-2));
    var e = assertThrows(IllegalArgumentException.class, () -> nw.align("ACG", "AÉG"));
    assertTrue(e.getMessage().contains("ASCII"), e.getMessage());
  }
}
