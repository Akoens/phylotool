package nl.afkoens.phylotool.align;

/** Every gap position costs the same: open and extend are both perPosition. */
public record LinearGap(double perPosition) implements GapPenalty {
  public LinearGap {
    if (perPosition > 0) throw new IllegalArgumentException("gap penalty must be 0 or lower, got " + perPosition);
  }

  @Override
  public double open() {
    return perPosition;
  }

  @Override
  public double extend() {
    return perPosition;
  }
}
