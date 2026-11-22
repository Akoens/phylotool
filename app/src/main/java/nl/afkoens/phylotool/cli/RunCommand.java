package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.InvalidInputException;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import nl.afkoens.phylotool.tree.NeighborJoining;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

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

  @Override
  public Integer call() throws IOException {
    List<Sequence> seqs = new FastaReader().read(input);
    if (seqs.size() < 2) throw new InvalidInputException("need at least 2 sequences");
    Alignment aln = new ProgressiveAligner(NeedlemanWunsch.dnaDefaults()).align(seqs);
    DistanceMatrix dm = JukesCantor.compute(aln, maxGapFraction);

    if (alignmentOut != null) Files.writeString(alignmentOut, Writers.fasta(aln));
    if (matrixOut != null) Files.writeString(matrixOut, Writers.phylip(dm));
    output.write(NeighborJoining.build(dm).toNewick());
    return 0;
  }
}
