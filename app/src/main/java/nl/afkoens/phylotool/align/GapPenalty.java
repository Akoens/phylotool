package nl.afkoens.phylotool.align;

/**
 * Strategy (ADR-5): the cost of a gap. Both values are 0 or lower. A gap of length k costs
 * open + (k - 1) * extend; equal values make it linear.
 */
public interface GapPenalty {
  /** Cost of the first position of a gap. */
  double open();

  /** Cost of each further position of a gap. */
  double extend();
}
