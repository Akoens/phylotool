package nl.afkoens.phylotool.distance;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;

class DistanceTest {

  // A model that returns p itself, so the calculator's site counting is visible in the result.
  private static final DistanceCalculator P_DISTANCE = new DistanceCalculator(p -> p);

  private static Alignment rows(String... rows) {
    List<String> ids = List.of("a", "b", "c", "d", "e").subList(0, rows.length);
    return new Alignment(ids, List.of(rows));
  }

  // --- Jukes-Cantor formula ---

  @Test
  void identicalSequencesHavePositiveZeroDistance() {
    assertEquals(0.0, new JukesCantor().distance(0.0));
  }

  @Test
  void jukesCantorMatchesHandComputedValue() {
    assertEquals(0.107326, new JukesCantor().distance(0.1), 1e-6);
  }

  @Test
  void jukesCantorIsInfiniteWhenSaturated() {
    assertEquals(Double.POSITIVE_INFINITY, new JukesCantor().distance(0.75));
    assertEquals(Double.POSITIVE_INFINITY, new JukesCantor().distance(0.8));
  }

  // --- Site counting ---

  @Test
  void pIsTheFractionOfDifferingSites() {
    assertEquals(0.25, P_DISTANCE.compute(rows("ACGT", "ACGA"), 1.0).d()[0][1]);
  }

  @Test
  void gapColumnsAreIgnoredPerPair() {
    assertEquals(1.0 / 3, P_DISTANCE.compute(rows("A-GT", "ACGA"), 1.0).d()[0][1]);
  }

  @Test
  void nIsIgnored() {
    assertEquals(0.0, P_DISTANCE.compute(rows("ANGT", "ACGT"), 1.0).d()[0][1]);
  }

  @Test
  void maxGapFractionDropsGappyColumnsFirst() {
    Alignment aln = rows("AA", "AT", "A-", "A-", "A-");
    assertEquals(0.5, P_DISTANCE.compute(aln, 1.0).d()[0][1]);
    assertEquals(0.0, P_DISTANCE.compute(aln, 0.5).d()[0][1]);
  }

  // --- Faults ---

  @Test
  void everySaturatedPairIsReportedInOneException() {
    var calculator = new DistanceCalculator(new JukesCantor());
    String message = assertThrows(InvalidInputException.class,
        () -> calculator.compute(rows("AAAA", "CCCC", "GGGG"), 1.0)).getMessage();
    assertTrue(message.contains("a and b") && message.contains("a and c") && message.contains("b and c"),
        message);
  }

  @Test
  void pairWithoutComparableSitesIsRejected() {
    String message = assertThrows(InvalidInputException.class,
        () -> P_DISTANCE.compute(rows("A-", "-A"), 1.0)).getMessage();
    assertTrue(message.contains("no comparable sites"), message);
  }
}
