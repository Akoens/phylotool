package nl.afkoens.phylotool.io;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.net.URISyntaxException;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alphabet;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;

class FastaReaderTest {

  private static Path resource(String name) throws URISyntaxException {
    return Path.of(FastaReaderTest.class.getResource("/fasta/" + name).toURI());
  }

  private static List<Sequence> read(String name) throws URISyntaxException {
    return new FastaReader().read(resource(name));
  }

  private static String rejected(String name) throws URISyntaxException {
    return assertThrows(InvalidInputException.class, () -> read(name)).getMessage();
  }

  // --- Reading valid files ---

  @Test
  void singleRecordIsRead() throws URISyntaxException {
    assertEquals(List.of(new Sequence("seq1", "ACGTACGTAC")), read("single.fasta"));
  }

  @Test
  void multipleRecordsAreReadInOrder() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTACGT"),
        new Sequence("seq2", "ACGTTGCA"),
        new Sequence("seq3", "TTGACCAN")), read("multi.fasta"));
  }

  @Test
  void headerIdIsFirstWordOfHeader() throws URISyntaxException {
    // single.fasta: ">seq1 Homo sapiens test" -> id "seq1"
    assertEquals("seq1", read("single.fasta").get(0).id());
  }

  @Test
  void wrappedSequenceLinesAreJoined() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTACGTACGGCCTTAAGGACG"),
        new Sequence("seq2", "TTTTTAAAAACCCCC")), read("wrapped.fasta"));
  }

  @Test
  void crlfLineEndingsAreHandled() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTACGT"),
        new Sequence("seq2", "GGCCAATT")), read("crlf.fasta"));
  }

  @Test
  void blankLinesAndTrailingWhitespaceAreIgnored() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTACGT"),
        new Sequence("seq2", "GGCCAATT")), read("blank_lines.fasta"));
  }

  // --- Malformed files ---

  @Test
  void emptyFileIsRejected() throws URISyntaxException {
    rejected("empty.fasta");
  }

  @Test
  void missingFileIsRejected() {
    assertThrows(InvalidInputException.class, () -> new FastaReader().read(Path.of("does-not-exist.fasta")));
  }

  @Test
  void sequenceBeforeFirstHeaderIsRejected() throws URISyntaxException {
    rejected("sequence_before_header.fasta");
  }

  @Test
  void headerWithoutIdIsRejected() throws URISyntaxException {
    rejected("header_without_id.fasta");
  }

  @Test
  void headerWithoutSequenceIsRejected() throws URISyntaxException {
    assertTrue(rejected("header_without_sequence.fasta").contains("seq1"));
  }

  @Test
  void duplicateIdsAreRejected() throws URISyntaxException {
    assertTrue(rejected("duplicate_ids.fasta").contains("seq1"));
  }

  // --- Alphabet validation ---

  @Test
  void unsupportedCharacterIsRejectedNamingRecordAndCharacter() throws URISyntaxException {
    String message = rejected("invalid_char.fasta");
    assertTrue(message.contains("seq2") && message.contains("'X'"));
  }

  @Test
  void ambiguityCodeNIsAccepted() throws URISyntaxException {
    // multi.fasta: seq3 contains N
    assertEquals("TTGACCAN", read("multi.fasta").get(2).residues());
  }

  @Test
  void iupacAmbiguityCodesAreAccepted() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTRYSWKM"),
        new Sequence("seq2", "BDHVNACGTA")), read("iupac.fasta"));
  }

  @Test
  void lowercaseIsNormalisedToUppercase() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("seq1", "ACGTACGT"),
        new Sequence("seq2", "ACGTNNAC")), read("lowercase.fasta"));
  }

  @Test
  void rnaOnlyFileIsConvertedToDna() throws URISyntaxException {
    assertEquals(List.of(
        new Sequence("rna1", "ACGTACGT"),
        new Sequence("rna2", "TTAACCGG")), read("rna_only.fasta"));
  }

  @Test
  void mixedTAndUIsRejected() throws URISyntaxException {
    rejected("mixed_tu.fasta");
  }

  // --- Protein ---

  @Test
  void proteinIsReadWithTheProteinAlphabet() throws URISyntaxException {
    List<Sequence> seqs = new FastaReader(Alphabet.PROTEIN).read(resource("protein.fasta"));
    assertEquals(4, seqs.size());
    assertTrue(seqs.get(3).residues().endsWith("X"));
  }

  @Test
  void autoDetectionPicksProteinOrDna() throws URISyntaxException {
    var reader = new FastaReader(null);
    reader.read(resource("protein.fasta"));
    assertEquals(Alphabet.PROTEIN, reader.alphabet());
    reader.read(resource("multi.fasta"));
    assertEquals(Alphabet.DNA, reader.alphabet());
  }

  @Test
  void autoDetectionStillRejectsDnaWithATypo() throws URISyntaxException {
    String message = assertThrows(InvalidInputException.class,
        () -> new FastaReader(null).read(resource("invalid_char.fasta"))).getMessage();
    assertTrue(message.contains("seq2") && message.contains("'X'"), message);
  }

  @Test
  void proteinWithUIsRejected() {
    String message = assertThrows(InvalidInputException.class,
        () -> new FastaReader(Alphabet.PROTEIN).read(resource("protein_with_u.fasta"))).getMessage();
    assertTrue(message.contains("seleno") && message.contains("'U'"), message);
  }
}
