package nl.afkoens.phylotool.distance;

/**
 * Jukes-Cantor (1969) for DNA: all substitutions equally likely, all bases equally frequent.
 *
 * <pre>
 *   d = -3/4 · ln(1 - 4p/3)
 * </pre>
 *
 * <p>p alone underestimates the number of changes, because a site can change twice and look
 * unchanged. The log corrects for that. Two random DNA sequences still agree at 1 site in 4, so p
 * can not exceed 0.75 in theory; at p >= 0.75 the log is undefined and the pair is saturated.
 */
public final class JukesCantor implements DistanceModel {

  @Override
  public double distance(double p) {
    if (p >= 0.75) return Double.POSITIVE_INFINITY;
    // + 0.0 turns the -0.0 of identical sequences into 0.0, so it never prints as -0.000000
    return -0.75 * Math.log(1 - 4 * p / 3) + 0.0;
  }
}
