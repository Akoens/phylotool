package nl.afkoens.phylotool.cli;

import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Spec;

/** Shared --max-gap-fraction option of run, distance and bootstrap. */
class MaxGapFractionOption {
  @Spec(Spec.Target.MIXEE) CommandSpec spec;

  @Option(names = "--max-gap-fraction", defaultValue = "1.0",
      description = "drop alignment columns with a larger gap fraction (default: ${DEFAULT-VALUE})")
  double maxGapFraction;

  /** The fraction, checked to lie between 0 and 1. */
  double value() {
    if (maxGapFraction < 0 || maxGapFraction > 1)
      throw new ParameterException(spec.commandLine(), "--max-gap-fraction must be between 0 and 1");
    return maxGapFraction;
  }
}
