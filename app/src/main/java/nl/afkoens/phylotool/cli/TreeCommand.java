package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.io.PhylipReader;
import nl.afkoens.phylotool.tree.NeighborJoining;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

/** The {@code tree} subcommand: a PHYLIP distance matrix in, a neighbour-joining Newick tree out. */
@Command(name = "tree", mixinStandardHelpOptions = true,
    description = "Build a neighbour-joining tree from a PHYLIP distance matrix, write Newick.")
class TreeCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "PHYLIP distance matrix") Path input;
  @Mixin OutputOption output;

  @Override
  public Integer call() throws IOException {
    output.write(NeighborJoining.build(new PhylipReader().read(input)).toNewick());
    return 0;
  }
}
