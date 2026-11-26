package nl.afkoens.phylotool.cli;

import nl.afkoens.phylotool.align.AffineGap;
import nl.afkoens.phylotool.align.GapPenalty;
import nl.afkoens.phylotool.align.MatchMismatch;
import nl.afkoens.phylotool.align.ProfileAligner;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Spec;

/** Shared --gap-open and --gap-extend options; equal values give linear gaps. */
class GapOptions {
  @Spec(Spec.Target.MIXEE) CommandSpec spec;

  @Option(names = "--gap-open", defaultValue = "-2",
      description = "cost of the first position of a gap, 0 or lower (default: ${DEFAULT-VALUE})")
  double open;

  @Option(names = "--gap-extend", defaultValue = "-2",
      description = "cost of each further position of a gap, 0 or lower (default: ${DEFAULT-VALUE})")
  double extend;

  GapPenalty penalty() {
    if (open > 0) throw new ParameterException(spec.commandLine(), "--gap-open must be 0 or lower");
    if (extend > 0) throw new ParameterException(spec.commandLine(), "--gap-extend must be 0 or lower");
    return new AffineGap(open, extend);
  }

  ProfileAligner aligner() {
    return ProfileAligner.of(MatchMismatch.dnaDefault(), penalty());
  }
}
