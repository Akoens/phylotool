package nl.afkoens.phylotool.align;

/** Strategy: the cost of a gap. Both values are 0 or lower. */
public interface GapPenalty {
  /** Cost of the first position of a gap. */
  double open();

  /** Cost of each further position of a gap. */
  double extend();
}
