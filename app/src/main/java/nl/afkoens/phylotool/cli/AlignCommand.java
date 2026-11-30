package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.Callable;

import nl.afkoens.phylotool.align.GapPenalty;
import nl.afkoens.phylotool.align.ProfileAligner;
import nl.afkoens.phylotool.align.ScoringMatrix;
import nl.afkoens.phylotool.align.SmithWaterman;
import nl.afkoens.phylotool.io.FastaReader;
import nl.afkoens.phylotool.io.Writers;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.Sequence;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Model.CommandSpec;
import picocli.CommandLine.Option;
import picocli.CommandLine.ParameterException;
import picocli.CommandLine.Parameters;
import picocli.CommandLine.Spec;

/**
 * The {@code align} subcommand: aligns the first two records of a FASTA file, globally with
 * {@link nl.afkoens.phylotool.align.ProfileAligner} or locally with
 * {@link nl.afkoens.phylotool.align.SmithWaterman}. The score goes to stderr.
 */
@Command(name = "align", mixinStandardHelpOptions = true,
    description = "Align the first two records of a FASTA file, write aligned FASTA. Global by default (Needleman-Wunsch, or Gotoh for affine gaps); --local for Smith-Waterman.")
class AlignCommand implements Callable<Integer> {
  @Parameters(index = "0", description = "DNA or protein FASTA file") Path input;
  @Mixin OutputOption output;
  @Mixin GapOptions gaps;
  @Mixin AlphabetOption alphabet;
  @Option(names = "--local", description = "local alignment (Smith-Waterman): the best-scoring region only")
  boolean local;
  @Spec CommandSpec spec;

  @Override
  public Integer call() throws IOException {
    FastaReader reader = new FastaReader(alphabet.fixed());
    List<Sequence> seqs = Sequence.requireAtLeastTwo(reader.read(input));
    alphabet.report(reader.alphabet());
    Sequence a = seqs.get(0), b = seqs.get(1);
    if (local) return local(a, b, reader.alphabet());
    ProfileAligner.Result r = gaps.aligner(reader.alphabet()).align(a.residues(), b.residues());

    output.write(Writers.fasta(new Alignment(List.of(a.id(), b.id()), r.rows())));
    System.err.println("score: " + String.format(Locale.ROOT, "%.6f", r.score()));
    return 0;
  }

  private Integer local(Sequence a, Sequence b, Alphabet alphabet) throws IOException {
    GapPenalty gap = gaps.penalty(alphabet, true);
    if (gap.open() != gap.extend())
      throw new ParameterException(spec.commandLine(), "--local needs linear gaps: give --gap-open and --gap-extend the same value");
    SmithWaterman.Result r = new SmithWaterman(ScoringMatrix.of(alphabet), gap).align(a.residues(), b.residues());

    output.write(Writers.fasta(new Alignment(List.of(a.id(), b.id()), List.of(r.rowA(), r.rowB()))));
    System.err.println("score: " + String.format(Locale.ROOT, "%.6f", r.score()));
    System.err.println("start: " + a.id() + "=" + r.startA() + " " + b.id() + "=" + r.startB());
    return 0;
  }
}
