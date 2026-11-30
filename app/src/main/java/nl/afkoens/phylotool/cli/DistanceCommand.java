package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.AlignedFastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

@Command(name = "distance", mixinStandardHelpOptions = true,
    description = "Compute Jukes-Cantor distances from an aligned FASTA file, write a PHYLIP matrix.")
class DistanceCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "aligned DNA FASTA file") Path input;
  @Mixin OutputOption output;
  @Mixin MaxGapFractionOption gapFraction;

  @Override
  public Integer call() throws IOException {
    Alignment aln = new AlignedFastaReader().read(input);
    output.write(Writers.phylip(new DistanceCalculator(new JukesCantor()).compute(aln, gapFraction.value())));
    return 0;
  }
}
