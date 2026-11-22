package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import nl.afkoens.phylotool.pipeline.Pipeline;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Parameters;
import picocli.CommandLine.Spec;

@Command(name = "run", mixinStandardHelpOptions = true,
    description = "Align a FASTA file, compute Jukes-Cantor distances, write a neighbour-joining tree as Newick.")
class RunCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA FASTA file") Path input;
  @Mixin OutputOption output;
  @Option(names = "--alignment-out", description = "also write the aligned FASTA") Path alignmentOut;
  @Option(names = "--matrix-out", description = "also write the distance matrix (PHYLIP)") Path matrixOut;
  @Option(names = "--max-gap-fraction", defaultValue = "1.0",
      description = "drop alignment columns with a larger gap fraction (default: ${DEFAULT-VALUE})")
  double maxGapFraction;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    if (maxGapFraction < 0 || maxGapFraction > 1)
      throw new ParameterException(spec.commandLine(), "--max-gap-fraction must be between 0 and 1");
    Pipeline pipeline = new Pipeline(new ProgressiveAligner(NeedlemanWunsch.dnaDefaults()),
        new DistanceCalculator(new JukesCantor()));
    Pipeline.Result r = pipeline.run(new FastaReader().read(input), maxGapFraction);

    if (alignmentOut != null) Files.writeString(alignmentOut, Writers.fasta(r.alignment()));
    if (matrixOut != null) Files.writeString(matrixOut, Writers.phylip(r.distances()));
    output.write(r.tree().toNewick());
    return 0;
  }
}
