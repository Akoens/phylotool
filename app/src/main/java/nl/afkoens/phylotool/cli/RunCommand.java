package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.DistanceModel;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.Sequence;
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

/**
 * The {@code run} subcommand: the whole pipeline from FASTA to Newick through
 * {@link nl.afkoens.phylotool.pipeline.Pipeline}, with optional intermediate files and bootstrap.
 */
@Command(name = "run", mixinStandardHelpOptions = true,
    description = "Align a FASTA file, compute distances (Jukes-Cantor for DNA, Poisson for protein), write a neighbour-joining tree as Newick.")
class RunCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA or protein FASTA file") Path input;
  @Mixin OutputOption output;
  @Mixin GapOptions gaps;
  @Mixin AlphabetOption alphabet;
  @Option(names = "--alignment-out", description = "also write the aligned FASTA") Path alignmentOut;
  @Option(names = "--matrix-out", description = "also write the distance matrix (PHYLIP)") Path matrixOut;
  @Mixin MaxGapFractionOption gapFraction;
  @Option(names = "--bootstrap", defaultValue = "0",
      description = "bootstrap replicates for support values, 0 for none (default: ${DEFAULT-VALUE})")
  int bootstrap;
  @Option(names = "--seed", defaultValue = "1", description = "seed for the bootstrap (default: ${DEFAULT-VALUE})")
  long seed;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    double maxGapFraction = gapFraction.value();
    if (bootstrap < 0) throw new ParameterException(spec.commandLine(), "--bootstrap must be 0 or more");
    FastaReader reader = new FastaReader(alphabet.fixed());
    List<Sequence> seqs = reader.read(input);
    Alphabet used = reader.alphabet();
    alphabet.report(used);
    Pipeline pipeline = new Pipeline(new ProgressiveAligner(gaps.aligner(used)),
        new DistanceCalculator(DistanceModel.of(used)));
    Pipeline.Result r = pipeline.run(seqs, maxGapFraction);

    if (alignmentOut != null) Files.writeString(alignmentOut, Writers.fasta(r.alignment()));
    if (matrixOut != null) Files.writeString(matrixOut, Writers.phylip(r.distances()));
    Tree tree = bootstrap == 0 ? r.tree()
        : BootstrapCommand.annotate(r.alignment(), r.tree(), bootstrap, seed,
            BootstrapCommand.treeBuilder(maxGapFraction, used));
    output.write(tree.toNewick());
    return 0;
  }
}
