package nl.afkoens.phylotool.cli;

import nl.afkoens.phylotool.model.Alphabet;
import picocli.CommandLine.Option;

/** Shared --alphabet option: detect DNA or protein from the input, or force one. */
class AlphabetOption {
  enum Choice { auto, dna, protein }

  @Option(names = "--alphabet", defaultValue = "auto",
      description = "residue type: ${COMPLETION-CANDIDATES} (default: ${DEFAULT-VALUE})")
  Choice choice;

  /** The forced alphabet, or null to detect it. */
  Alphabet fixed() {
    return switch (choice) {
      case auto -> null;
      case dna -> Alphabet.DNA;
      case protein -> Alphabet.PROTEIN;
    };
  }

  /** Tells the user on stderr when detection picked protein; DNA, the default, stays silent. */
  void report(Alphabet used) {
    if (choice == Choice.auto && used == Alphabet.PROTEIN)
      System.err.println("alphabet: protein (detected; use --alphabet dna to force DNA)");
  }
}
