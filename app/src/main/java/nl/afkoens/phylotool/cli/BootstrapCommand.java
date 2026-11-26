package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;
import java.util.function.Function;

import nl.afkoens.phylotool.bootstrap.Bootstrap;
import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.AlignedFastaReader;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.tree.NeighborJoining;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Parameters;
import picocli.CommandLine.Spec;

@Command(name = "bootstrap", mixinStandardHelpOptions = true,
    description = "Build a neighbour-joining tree from an aligned FASTA file, write Newick with bootstrap support values.")
class BootstrapCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "aligned DNA FASTA file") Path input;
  @Mixin OutputOption output;
  @Option(names = "--replicates", defaultValue = "100",
      description = "number of bootstrap replicates (default: ${DEFAULT-VALUE})")
  int replicates;
  @Option(names = "--seed", defaultValue = "1", description = "seed for the column resampling (default: ${DEFAULT-VALUE})")
  long seed;
  @Option(names = "--max-gap-fraction", defaultValue = "1.0",
      description = "drop alignment columns with a larger gap fraction (default: ${DEFAULT-VALUE})")
  double maxGapFraction;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    if (replicates < 1) throw new ParameterException(spec.commandLine(), "--replicates must be at least 1");
    if (maxGapFraction < 0 || maxGapFraction > 1)
      throw new ParameterException(spec.commandLine(), "--max-gap-fraction must be between 0 and 1");
    Alignment aln = new AlignedFastaReader().read(input);
    output.write(annotate(aln, treeBuilder(maxGapFraction).apply(aln), replicates, seed, maxGapFraction).toNewick());
    return 0;
  }

  /** Neighbour joining on Jukes-Cantor distances: the tree that run and bootstrap build. */
  static Function<Alignment, Tree> treeBuilder(double maxGapFraction) {
    return aln -> NeighborJoining.build(new DistanceCalculator(new JukesCantor()).compute(aln, maxGapFraction));
  }

  /** Writes support values on the original tree; skipped replicates are reported on stderr. */
  static Tree annotate(Alignment aln, Tree original, int replicates, long seed, double maxGapFraction) {
    Bootstrap bootstrap = new Bootstrap(treeBuilder(maxGapFraction), replicates, seed);
    Tree tree = bootstrap.annotate(aln, original);
    if (bootstrap.skipped() > 0)
      System.err.println("skipped " + bootstrap.skipped() + " of " + replicates + " replicates (saturated)");
    return tree;
  }
}
