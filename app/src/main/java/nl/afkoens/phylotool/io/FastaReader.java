package nl.afkoens.phylotool.io;

import java.util.ArrayList;
import java.util.List;

import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;

/**
 * Reads FASTA: a header line starting with '>' and the id as its first word, then sequence lines
 * until the next header. Blank lines are skipped, lowercase becomes uppercase, and ids must be
 * unique. The residues are checked against an alphabet, given or detected (ADR-9); for DNA a file
 * may use T or U but not both, and U becomes T.
 */
public class FastaReader extends ReaderTemplate<List<Sequence>> {

  private final Alphabet requested;
  private final String extra; // characters allowed besides the alphabet, such as '-' in aligned rows
  private Alphabet used;

  /** Reads DNA. */
  public FastaReader() {
    this(Alphabet.DNA);
  }

  /** @param alphabet the alphabet to check against, or null to detect it from the records */
  public FastaReader(Alphabet alphabet) {
    this(alphabet, "");
  }

  /** For {@link AlignedFastaReader}: also allows the characters in extra. */
  FastaReader(Alphabet alphabet, String extra) {
    this.requested = alphabet;
    this.extra = extra;
  }

  /** The alphabet the last read used: the requested one, or the detected one. */
  public Alphabet alphabet() {
    return used;
  }

  @Override
  protected List<Sequence> parse(String raw) {
    return records(raw);
  }

  @Override
  protected List<Sequence> validate(List<Sequence> parsed) {
    used = requested != null ? requested : Alphabet.detect(parsed);
    return checkAlphabet(parsed, used, extra);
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
   * The alphabet and the T/U rule; AlignedFastaReader gets them through validate. Allowed are the
   * alphabet and the characters in extra; for DNA also U, and the records come back with U as T.
   */
  private static List<Sequence> checkAlphabet(List<Sequence> seqs, Alphabet alphabet, String extra) {
    boolean dna = alphabet == Alphabet.DNA;
    if (dna) extra += "U";
    boolean anyT = false, anyU = false;
    for (Sequence s : seqs) {
      for (char c : s.residues().toCharArray()) {
        if (!alphabet.contains(c) && extra.indexOf(c) < 0)
          throw new InvalidInputException("record " + s.id() + ": invalid character '" + c + "'");
        anyT |= c == 'T';
        anyU |= c == 'U';
      }
    }
    if (!dna) return seqs;
    if (anyT && anyU) throw new InvalidInputException("file mixes T and U");

    List<Sequence> out = new ArrayList<>();
    for (Sequence s : seqs) out.add(new Sequence(s.id(), s.residues().replace('U', 'T')));
    return out;
  }
}
