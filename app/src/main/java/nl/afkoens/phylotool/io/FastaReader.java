package nl.afkoens.phylotool.io;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;

public class FastaReader extends ReaderTemplate<List<Sequence>> {

  @Override
  protected List<Sequence> parse(String raw) {
    return records(raw);
  }

  @Override
  protected List<Sequence> validate(List<Sequence> parsed) {
    return checkAlphabet(parsed, "U");
  }

  /** Record structure shared with AlignedFastaReader: unique ids, uppercase residues, no empty record. */
  static List<Sequence> records(String raw) {
    List<String> ids = new ArrayList<>();
    List<StringBuilder> residues = new ArrayList<>();
    for (String rawLine : raw.lines().toList()) {
      String line = rawLine.strip();
      if (line.isEmpty()) continue;
      if (line.startsWith(">")) {
        String header = line.substring(1).strip();
        if (header.isEmpty()) throw new InvalidInputException("record without an id");
        String id = header.split("\\s+")[0];
        if (ids.contains(id)) throw new InvalidInputException("duplicate id " + id);
        ids.add(id);
        residues.add(new StringBuilder());
      } else if (ids.isEmpty()) {
        throw new InvalidInputException("sequence data before the first header");
      } else {
        residues.get(residues.size() - 1).append(line.toUpperCase());
      }
    }
    if (ids.isEmpty()) throw new InvalidInputException("no records");

    List<Sequence> out = new ArrayList<>();
    for (int i = 0; i < ids.size(); i++) {
      if (residues.get(i).isEmpty()) throw new InvalidInputException("record " + ids.get(i) + " has no sequence");
      out.add(new Sequence(ids.get(i), residues.get(i).toString()));
    }
    return out;
  }

  /**
   * Alphabet and the T/U rule shared with AlignedFastaReader; returns the records with U as T.
   * Allowed are the DNA alphabet and the characters in extra.
   */
  static List<Sequence> checkAlphabet(List<Sequence> seqs, String extra) {
    boolean anyT = false, anyU = false;
    for (Sequence s : seqs) {
      for (char c : s.residues().toCharArray()) {
        if (!Alphabet.DNA.contains(c) && extra.indexOf(c) < 0)
          throw new InvalidInputException("record " + s.id() + ": invalid character '" + c + "'");
        anyT |= c == 'T';
        anyU |= c == 'U';
      }
    }
    if (anyT && anyU) throw new InvalidInputException("file mixes T and U");

    List<Sequence> out = new ArrayList<>();
    for (Sequence s : seqs) out.add(new Sequence(s.id(), s.residues().replace('U', 'T')));
    return out;
  }
}
