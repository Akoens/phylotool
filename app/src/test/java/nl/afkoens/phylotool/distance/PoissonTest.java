package nl.afkoens.phylotool.distance;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;

import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;

class PoissonTest {

  @Test
  void identicalSequencesHavePositiveZeroDistance() {
    assertEquals(0, Double.compare(new Poisson().distance(0.0), 0.0));
  }

  @Test
  void distanceIsMinusLogOfOneMinusP() {
    assertEquals(Math.log(2), new Poisson().distance(0.5), 1e-12);
  }

  @Test
  void allSitesDifferentIsSaturated() {
    assertEquals(Double.POSITIVE_INFINITY, new Poisson().distance(1.0));
  }

  @Test
  void eachModelKnowsItsAlphabet() {
    assertEquals(Alphabet.PROTEIN, new Poisson().alphabet());
    assertEquals(Alphabet.DNA, new JukesCantor().alphabet());
    assertInstanceOf(Poisson.class, DistanceModel.of(Alphabet.PROTEIN));
    assertInstanceOf(JukesCantor.class, DistanceModel.of(Alphabet.DNA));
  }

  @Test
  void proteinAmbiguityColumnsAreSkipped() {
    // Column 2 holds B and is skipped; of the other 3 sites D/N and K/R differ, so p = 2/3. Under the
    // DNA alphabet M, D, N, K and R are ambiguity codes too, and no site would be left to compare.
    var aln = new Alignment(List.of("a", "b"), List.of("MBDK", "MENR"));
    double d = new DistanceCalculator(new Poisson()).compute(aln, 1.0).d()[0][1];
    assertEquals(-Math.log(1 - 2.0 / 3), d, 1e-12);
  }
}
