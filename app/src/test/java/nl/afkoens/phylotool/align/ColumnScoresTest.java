package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

class ColumnScoresTest {

  @Test
  void nonAsciiSymbolIsRejected() {
    var e = assertThrows(IllegalArgumentException.class, () -> NeedlemanWunsch.dnaDefaults().align("ACG", "AÉG"));
    assertTrue(e.getMessage().contains("ASCII"), e.getMessage());
  }
}
