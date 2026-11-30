package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.DistanceModel;
import nl.afkoens.phylotool.io.AlignedFastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

/** The {@code distance} subcommand: an aligned FASTA file in, a PHYLIP distance matrix out. */
@Command(name = "distance", mixinStandardHelpOptions = true,
    description = "Compute distances from an aligned FASTA file (Jukes-Cantor for DNA, Poisson for protein), write a PHYLIP matrix.")
class DistanceCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "aligned DNA or protein FASTA file") Path input;
  @Mixin OutputOption output;
  @Mixin MaxGapFractionOption gapFraction;
  @Mixin AlphabetOption alphabet;

  @Override
  public Integer call() throws IOException {
    AlignedFastaReader reader = new AlignedFastaReader(alphabet.fixed());
    Alignment aln = reader.read(input);
    alphabet.report(reader.alphabet());
    DistanceCalculator calculator = new DistanceCalculator(DistanceModel.of(reader.alphabet()));
    output.write(Writers.phylip(calculator.compute(aln, gapFraction.value())));
    return 0;
  }
}
