package nl.afkoens.phylotool.io;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.net.URISyntaxException;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.InvalidInputException;

class AlignedFastaReaderTest {

  private static Path resource(String name) throws URISyntaxException {
    return Path.of(AlignedFastaReaderTest.class.getResource("/fasta/" + name).toURI());
  }

  @Test
  void gapsAreKept() throws URISyntaxException {
    Alignment a = new AlignedFastaReader().read(resource("aligned.fasta"));
    assertEquals(List.of("a", "b", "c"), a.ids());
    assertEquals("ACG-ACGTAC", a.rows().get(2));
  }

  @Test
  void unequalRowLengthsAreRejected() {
    assertThrows(InvalidInputException.class,
        () -> new AlignedFastaReader().read(resource("unequal_lengths.fasta")));
  }

  @Test
  void plainReaderStillRejectsGaps() {
    assertThrows(InvalidInputException.class, () -> new FastaReader().read(resource("aligned.fasta")));
  }
}
