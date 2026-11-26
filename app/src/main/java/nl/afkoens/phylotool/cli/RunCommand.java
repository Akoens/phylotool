package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Tree;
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
  @Mixin GapOptions gaps;
  @Option(names = "--alignment-out", description = "also write the aligned FASTA") Path alignmentOut;
  @Option(names = "--matrix-out", description = "also write the distance matrix (PHYLIP)") Path matrixOut;
  @Option(names = "--max-gap-fraction", defaultValue = "1.0",
      description = "drop alignment columns with a larger gap fraction (default: ${DEFAULT-VALUE})")
  double maxGapFraction;
  @Option(names = "--bootstrap", defaultValue = "0",
      description = "bootstrap replicates for support values, 0 for none (default: ${DEFAULT-VALUE})")
  int bootstrap;
  @Option(names = "--seed", defaultValue = "1", description = "seed for the bootstrap (default: ${DEFAULT-VALUE})")
  long seed;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    if (maxGapFraction < 0 || maxGapFraction > 1)
      throw new ParameterException(spec.commandLine(), "--max-gap-fraction must be between 0 and 1");
    if (bootstrap < 0) throw new ParameterException(spec.commandLine(), "--bootstrap must be 0 or more");
    Pipeline pipeline = new Pipeline(new ProgressiveAligner(gaps.aligner()),
        new DistanceCalculator(new JukesCantor()));
    Pipeline.Result r = pipeline.run(new FastaReader().read(input), maxGapFraction);

    if (alignmentOut != null) Files.writeString(alignmentOut, Writers.fasta(r.alignment()));
    if (matrixOut != null) Files.writeString(matrixOut, Writers.phylip(r.distances()));
    Tree tree = bootstrap == 0 ? r.tree()
        : BootstrapCommand.annotate(r.alignment(), r.tree(), bootstrap, seed, maxGapFraction);
    output.write(tree.toNewick());
    return 0;
  }
}
