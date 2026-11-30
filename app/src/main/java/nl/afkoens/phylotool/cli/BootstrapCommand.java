package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;
import java.util.function.Function;

import nl.afkoens.phylotool.bootstrap.Bootstrap;
import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.DistanceModel;
import nl.afkoens.phylotool.io.AlignedFastaReader;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.tree.NeighborJoining;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Parameters;
import picocli.CommandLine.Spec;

/**
 * The {@code bootstrap} subcommand: a neighbour-joining tree from an aligned FASTA file, with
 * bootstrap support values. {@code run --bootstrap} reuses its static helpers.
 */
@Command(name = "bootstrap", mixinStandardHelpOptions = true,
    description = "Build a neighbour-joining tree from an aligned FASTA file, write Newick with bootstrap support values.")
class BootstrapCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "aligned DNA or protein FASTA file") Path input;
  @Mixin OutputOption output;
  @Option(names = "--replicates", defaultValue = "100",
      description = "number of bootstrap replicates (default: ${DEFAULT-VALUE})")
  int replicates;
  @Option(names = "--seed", defaultValue = "1", description = "seed for the column resampling (default: ${DEFAULT-VALUE})")
  long seed;
  @Mixin MaxGapFractionOption gapFraction;
  @Mixin AlphabetOption alphabet;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    if (replicates < 1) throw new ParameterException(spec.commandLine(), "--replicates must be at least 1");
    double maxGapFraction = gapFraction.value();
    AlignedFastaReader reader = new AlignedFastaReader(alphabet.fixed());
    Alignment aln = reader.read(input);
    alphabet.report(reader.alphabet());
    Function<Alignment, Tree> builder = treeBuilder(maxGapFraction, reader.alphabet());
    output.write(annotate(aln, builder.apply(aln), replicates, seed, builder).toNewick());
    return 0;
  }

  /** Neighbour joining on Jukes-Cantor (DNA) or Poisson (protein) distances: the tree run and bootstrap build. */
  static Function<Alignment, Tree> treeBuilder(double maxGapFraction, Alphabet alphabet) {
    DistanceCalculator calculator = new DistanceCalculator(DistanceModel.of(alphabet));
    return aln -> NeighborJoining.build(calculator.compute(aln, maxGapFraction));
  }

  /** Writes support values on the original tree; skipped replicates are reported on stderr. */
  static Tree annotate(Alignment aln, Tree original, int replicates, long seed, Function<Alignment, Tree> builder) {
    Bootstrap bootstrap = new Bootstrap(builder, replicates, seed);
    Tree tree = bootstrap.annotate(aln, original);
    if (bootstrap.skipped() > 0)
      System.err.println("skipped " + bootstrap.skipped() + " of " + replicates + " replicates (saturated)");
    return tree;
  }
}
