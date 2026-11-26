package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

@Command(name = "align", mixinStandardHelpOptions = true,
    description = "Align the first two records of a FASTA file (Needleman-Wunsch), write aligned FASTA.")
class AlignCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA FASTA file") Path input;
  @Mixin OutputOption output;

  @Override
  public Integer call() throws IOException {
    List<Sequence> seqs = new FastaReader().read(input);
    if (seqs.size() < 2) throw new InvalidInputException("need at least 2 sequences");
    Sequence a = seqs.get(0), b = seqs.get(1);
    NeedlemanWunsch.Result r = NeedlemanWunsch.dnaDefaults().align(a.residues(), b.residues());

    output.write(Writers.fasta(new Alignment(List.of(a.id(), b.id()), r.rows())));
    System.err.println("score: " + String.format(Locale.ROOT, "%.6f", r.score()));
    return 0;
  }
}
