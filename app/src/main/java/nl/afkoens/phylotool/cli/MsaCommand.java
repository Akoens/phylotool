package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Parameters;

/** The {@code msa} subcommand: progressive multiple alignment, written as aligned FASTA. */
@Command(name = "msa", mixinStandardHelpOptions = true,
    description = "Align all records of a FASTA file progressively, write aligned FASTA in input order.")
class MsaCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA or protein FASTA file") Path input;
  @Mixin OutputOption output;
  @Mixin GapOptions gaps;
  @Mixin AlphabetOption alphabet;

  @Override
  public Integer call() throws IOException {
    FastaReader reader = new FastaReader(alphabet.fixed());
    List<Sequence> seqs = Sequence.requireAtLeastTwo(reader.read(input));
    alphabet.report(reader.alphabet());
    output.write(Writers.fasta(new ProgressiveAligner(gaps.aligner(reader.alphabet())).align(seqs)));
    return 0;
  }
}
