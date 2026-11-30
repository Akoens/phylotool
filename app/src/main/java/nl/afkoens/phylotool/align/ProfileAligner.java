package nl.afkoens.phylotool.align;

import java.util.List;

/**
 * Global alignment of two profiles: lists of equal-length gapped rows. Implemented by
 * {@link NeedlemanWunsch} (linear gaps) and {@link Gotoh} (affine gaps); the progressive MSA only
 * sees this interface (ADR-8).
 */
public interface ProfileAligner {

  /** The aligned rows of a, then of b, and the alignment score. */
  record Result(List<String> rows, double score) {}

  /**
   * Aligns profile a against profile b; the result holds the rows of a, then the rows of b.
   *
   * @throws IllegalArgumentException when a row holds a character outside ASCII
   */
  Result align(List<String> a, List<String> b);

  /** Aligns two profiles of one row each. */
  default Result align(String a, String b) {
    return align(List.of(a), List.of(b));
  }

  /** NeedlemanWunsch for linear gaps (open equals extend), Gotoh for affine gaps (ADR-8). */
  static ProfileAligner of(ScoringMatrix scoring, GapPenalty gap) {
    return gap.open() == gap.extend() ? new NeedlemanWunsch(scoring, gap) : new Gotoh(scoring, gap);
  }
}
