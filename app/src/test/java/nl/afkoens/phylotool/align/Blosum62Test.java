package nl.afkoens.phylotool.align;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertThrows;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alphabet;

class Blosum62Test {

  private static final ScoringMatrix B = new Blosum62();

  @Test
  void scoresMatchTheNcbiMatrix() {
    assertEquals(4, B.score('A', 'A'));
    assertEquals(11, B.score('W', 'W'));
    assertEquals(9, B.score('C', 'C'));
    assertEquals(1, B.score('W', 'F'));
    assertEquals(4, B.score('D', 'B'));
    assertEquals(-1, B.score('X', 'X'));
    assertEquals(-4, B.score('L', 'D'));
  }

  @Test
  void matrixIsSymmetric() {
    String symbols = "ARNDCQEGHILKMFPSTWYVBZX";
    for (char a : symbols.toCharArray())
      for (char b : symbols.toCharArray()) assertEquals(B.score(a, b), B.score(b, a), a + "/" + b);
  }

  @Test
  void unknownSymbolIsRejected() {
    assertThrows(IllegalArgumentException.class, () -> B.score('A', 'J'));
  }

  @Test
  void ofPicksTheMatrixForTheAlphabet() {
    assertInstanceOf(Blosum62.class, ScoringMatrix.of(Alphabet.PROTEIN));
    assertInstanceOf(MatchMismatch.class, ScoringMatrix.of(Alphabet.DNA));
  }
}
