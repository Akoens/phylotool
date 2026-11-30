package nl.afkoens.phylotool.model;

import java.util.List;

/**
 * One FASTA record: its id (the first word of the header) and its residues, uppercase, without
 * gaps.
 */
public record Sequence(String id, String residues) {

  /** Returns seqs, or throws InvalidInputException when it holds fewer than 2 sequences. */
  public static List<Sequence> requireAtLeastTwo(List<Sequence> seqs) {
    if (seqs.size() < 2) throw new InvalidInputException("need at least 2 sequences");
    return seqs;
  }
}
