package nl.afkoens.phylotool.distance;

import nl.afkoens.phylotool.model.Alphabet;

/**
 * Strategy (ADR-5): turns the fraction of differing sites into an evolutionary distance.
 * {@link JukesCantor} for DNA, {@link Poisson} for protein.
 */
@FunctionalInterface
public interface DistanceModel {
  /**
   * @param p the fraction of differing sites among the compared sites
   * @return the distance, or Double.POSITIVE_INFINITY when the model is saturated
   */
  double distance(double p);

  /** The alphabet this model is for; its ambiguity codes are left out of the comparison. */
  default Alphabet alphabet() {
    return Alphabet.DNA;
  }

  /** Poisson for protein, Jukes-Cantor for DNA. */
  static DistanceModel of(Alphabet alphabet) {
    return alphabet == Alphabet.PROTEIN ? new Poisson() : new JukesCantor();
  }
}
