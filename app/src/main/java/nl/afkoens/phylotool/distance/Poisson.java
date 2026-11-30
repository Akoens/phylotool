package nl.afkoens.phylotool.distance;

import nl.afkoens.phylotool.model.Alphabet;

/** Poisson correction for protein: d = -ln(1 - p); saturated when every site differs. */
public final class Poisson implements DistanceModel {

  @Override
  public double distance(double p) {
    if (p >= 1) return Double.POSITIVE_INFINITY;
    // + 0.0 turns the -0.0 of identical sequences into 0.0, so it never prints as -0.000000
    return -Math.log(1 - p) + 0.0;
  }

  @Override
  public Alphabet alphabet() {
    return Alphabet.PROTEIN;
  }
}
