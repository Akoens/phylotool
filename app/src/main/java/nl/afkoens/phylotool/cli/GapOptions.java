package nl.afkoens.phylotool.cli;

import nl.afkoens.phylotool.align.AffineGap;
import nl.afkoens.phylotool.align.GapPenalty;
import nl.afkoens.phylotool.align.ProfileAligner;
import nl.afkoens.phylotool.align.ScoringMatrix;
import nl.afkoens.phylotool.model.Alphabet;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Spec;

/**
 * Shared --gap-open and --gap-extend options; equal values give linear gaps. The defaults depend on
 * the alphabet: -2 / -2 for DNA, -11 / -1 for protein (BLAST's standard with BLOSUM62), and -8 / -8
 * for a local protein alignment, which needs linear gaps.
 */
class GapOptions {
  @Spec(Spec.Target.MIXEE) CommandSpec spec;

  @Option(names = "--gap-open",
      description = "cost of the first position of a gap, 0 or lower (default: -2 for DNA, -11 for protein)")
  Double open;

  @Option(names = "--gap-extend",
      description = "cost of each further position of a gap, 0 or lower (default: -2 for DNA, -1 for protein)")
  Double extend;

  /** The gap penalty from the options, with the defaults of the alphabet for missing values. */
  GapPenalty penalty(Alphabet alphabet, boolean local) {
    boolean protein = alphabet == Alphabet.PROTEIN;
    double o = open != null ? open : protein ? (local ? -8 : -11) : -2;
    double e = extend != null ? extend : protein ? (local ? -8 : -1) : -2;
    if (o > 0) throw new ParameterException(spec.commandLine(), "--gap-open must be 0 or lower");
    if (e > 0) throw new ParameterException(spec.commandLine(), "--gap-extend must be 0 or lower");
    return new AffineGap(o, e);
  }

  /** The global aligner for the alphabet: its scoring matrix and these gap penalties. */
  ProfileAligner aligner(Alphabet alphabet) {
    return ProfileAligner.of(ScoringMatrix.of(alphabet), penalty(alphabet, false));
  }
}
