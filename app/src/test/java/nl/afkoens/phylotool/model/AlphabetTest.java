package nl.afkoens.phylotool.model;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

class AlphabetTest {

  private static Alphabet detect(String... residues) {
    return Alphabet.detect(List.of(residues).stream().map(r -> new Sequence("s", r)).toList());
  }

  @Test
  void proteinHoldsTheTwentyAminoAcidsAndItsCodes() {
    for (char c : "ACDEFGHIKLMNPQRSTVWYBZX".toCharArray()) assertTrue(Alphabet.PROTEIN.contains(c), String.valueOf(c));
    for (char c : "JUO*-".toCharArray()) assertFalse(Alphabet.PROTEIN.contains(c), String.valueOf(c));
  }

  @Test
  void proteinAmbiguityCodesAreBZAndX() {
    for (char c : "BZX".toCharArray()) assertTrue(Alphabet.PROTEIN.isAmbiguous(c), String.valueOf(c));
    assertFalse(Alphabet.PROTEIN.isAmbiguous('A'));
    assertFalse(Alphabet.PROTEIN.isAmbiguous('N'));
  }

  @Test
  void detectFindsProteinByLettersThatAreNeverDna() {
    assertEquals(Alphabet.PROTEIN, detect("MKVLEA"));
    assertEquals(Alphabet.PROTEIN, detect("ACGT", "AC-GP"));
  }

  @Test
  void detectKeepsDnaWithIupacCodesOrTypos() {
    assertEquals(Alphabet.DNA, detect("ACGTN"));
    assertEquals(Alphabet.DNA, detect("ACGX"));
    assertEquals(Alphabet.DNA, detect("AC-GT", "RYKM"));
  }
}
