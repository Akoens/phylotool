package nl.afkoens.phylotool;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.net.URISyntaxException;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import nl.afkoens.phylotool.cli.App;
import picocli.CommandLine;

/**
 * Pins the pipeline output for golden/family8.fasta as it was on 17 Nov 2026 (DNA defaults, linear
 * gaps). A regression net for refactors, not a proof of correctness.
 */
class GoldenTest {

  private static Path resource(String name) throws URISyntaxException {
    return Path.of(GoldenTest.class.getResource("/golden/" + name).toURI());
  }

  @Test
  void runReproducesGoldenFiles(@TempDir Path dir) throws Exception {
    Path nwk = dir.resolve("out.nwk"), aln = dir.resolve("out.aln.fasta"), phy = dir.resolve("out.phy");

    int code = new CommandLine(new App()).execute("run", resource("family8.fasta").toString(),
        "-o", nwk.toString(), "--alignment-out", aln.toString(), "--matrix-out", phy.toString());

    assertEquals(0, code);
    assertEquals(Files.readString(resource("family8.aln.fasta")), Files.readString(aln));
    assertEquals(Files.readString(resource("family8.phy")), Files.readString(phy));
    assertEquals(Files.readString(resource("family8.nwk")), Files.readString(nwk));
  }
}
