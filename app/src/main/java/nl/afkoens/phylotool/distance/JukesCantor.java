package nl.afkoens.phylotool.distance;

/** Jukes-Cantor (1969): all substitutions equally likely; saturated from p = 0.75. */
public final class JukesCantor implements DistanceModel {

  @Override
  public double distance(double p) {
    if (p >= 0.75) return Double.POSITIVE_INFINITY;
    // + 0.0 turns the -0.0 of identical sequences into 0.0, so it never prints as -0.000000
    return -0.75 * Math.log(1 - 4 * p / 3) + 0.0;
  }
}
