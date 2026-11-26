package nl.afkoens.phylotool.io;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;

/** Reads what Writers.fasta writes: FASTA records of equal length in which '-' is a gap. */
public class AlignedFastaReader extends ReaderTemplate<Alignment> {

  @Override
  protected Alignment parse(String raw) {
    List<Sequence> records = FastaReader.records(raw);
    int length = records.get(0).residues().length();
    for (Sequence s : records)
      if (s.residues().length() != length)
        throw new InvalidInputException("record " + s.id() + " has length " + s.residues().length()
            + ", expected " + length);
    return toAlignment(records);
  }

  @Override
  protected Alignment validate(Alignment parsed) {
    List<Sequence> records = new ArrayList<>();
    for (int i = 0; i < parsed.ids().size(); i++)
      records.add(new Sequence(parsed.ids().get(i), parsed.rows().get(i)));
    return toAlignment(FastaReader.checkAlphabet(records, "U-"));
  }

  private static Alignment toAlignment(List<Sequence> records) {
    return new Alignment(records.stream().map(Sequence::id).toList(),
        records.stream().map(Sequence::residues).toList());
  }
}
