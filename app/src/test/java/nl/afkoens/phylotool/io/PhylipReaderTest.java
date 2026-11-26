package nl.afkoens.phylotool.io;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.net.URISyntaxException;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;

class PhylipReaderTest {

  private static Path resource(String name) throws URISyntaxException {
    return Path.of(PhylipReaderTest.class.getResource("/phylip/" + name).toURI());
  }

  @Test
  void matrixIsRead() throws URISyntaxException {
    DistanceMatrix m = new PhylipReader().read(resource("additive.phy"));
    assertEquals(List.of("A", "B", "C", "D"), m.ids());
    assertEquals(7.0, m.d()[1][3]);
    assertEquals(7.0, m.d()[3][1]);
    assertEquals(0.0, m.d()[2][2]);
  }

  @Test
  void writerOutputCanBeReadBack() {
    var original = new DistanceMatrix(List.of("x", "y"), new double[][] {{0, 0.25}, {0.25, 0}});
    DistanceMatrix back = new PhylipReader().parse(Writers.phylip(original));
    assertEquals(original.ids(), back.ids());
    assertEquals(0.25, back.d()[0][1], 1e-9);
  }

  @Test
  void missingRowIsRejected() {
    assertThrows(InvalidInputException.class, () -> new PhylipReader().read(resource("missing_row.phy")));
  }

  @Test
  void asymmetricMatrixIsRejected() {
    assertThrows(InvalidInputException.class, () -> new PhylipReader().read(resource("asymmetric.phy")));
  }

  @Test
  void missingFileIsRejected() {
    assertThrows(InvalidInputException.class, () -> new PhylipReader().read(Path.of("nope.phy")));
  }
}
