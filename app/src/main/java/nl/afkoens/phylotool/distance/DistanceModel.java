package nl.afkoens.phylotool.distance;

/** Strategy: turns the fraction of differing sites into an evolutionary distance. */
@FunctionalInterface
public interface DistanceModel {
  /**
   * @param p the fraction of differing sites among the compared sites
   * @return the distance, or Double.POSITIVE_INFINITY when the model is saturated
   */
  double distance(double p);
}
