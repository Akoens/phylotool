package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.AlignedFastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

@Command(name = "distance", mixinStandardHelpOptions = true,
    description = "Compute Jukes-Cantor distances from an aligned FASTA file, write a PHYLIP matrix.")
class DistanceCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "aligned DNA FASTA file") Path input;
  @Mixin OutputOption output;
  @Option(names = "--max-gap-fraction", defaultValue = "1.0",
      description = "drop alignment columns with a larger gap fraction (default: ${DEFAULT-VALUE})")
  double maxGapFraction;

  @Override
  public Integer call() throws IOException {
    Alignment aln = new AlignedFastaReader().read(input);
    output.write(Writers.phylip(JukesCantor.compute(aln, maxGapFraction)));
    return 0;
  }
}
