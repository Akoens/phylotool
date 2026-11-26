package nl.afkoens.phylotool.align;

/** A gap of length k costs open + (k - 1) * extend. */
public record AffineGap(double open, double extend) implements GapPenalty {
  public AffineGap {
    if (open > 0 || extend > 0)
      throw new IllegalArgumentException("gap penalties must be 0 or lower, got open " + open + ", extend " + extend);
  }
}
