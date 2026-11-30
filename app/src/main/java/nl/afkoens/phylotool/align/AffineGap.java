package nl.afkoens.phylotool.align;

/**
 * A gap of length k costs open + (k - 1) * extend (story 4). The command line always builds this
 * type; equal values behave as a linear gap.
 */
public record AffineGap(double open, double extend) implements GapPenalty {
  public AffineGap {
    if (open > 0 || extend > 0)
      throw new IllegalArgumentException("gap penalties must be 0 or lower, got open " + open + ", extend " + extend);
  }
}
