package nl.afkoens.phylotool.distance;

import nl.afkoens.phylotool.model.Alphabet;

/**
 * Poisson correction for protein (Nei and Kumar 2000): d = -ln(1 - p), the expected number of
 * substitutions per site when changes arrive as a Poisson process. With 20 amino acids a site
 * rarely changes back, so unlike Jukes-Cantor there is no 1/4 floor: it is saturated only when
 * every compared site differs.
 */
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
