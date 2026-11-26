package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

@Command(name = "msa", mixinStandardHelpOptions = true,
    description = "Align all records of a FASTA file progressively, write aligned FASTA in input order.")
class MsaCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA FASTA file") Path input;
  @Mixin OutputOption output;

  @Override
  public Integer call() throws IOException {
    List<Sequence> seqs = new FastaReader().read(input);
    if (seqs.size() < 2) throw new InvalidInputException("need at least 2 sequences");
    output.write(Writers.fasta(new ProgressiveAligner(NeedlemanWunsch.dnaDefaults()).align(seqs)));
    return 0;
  }
}
