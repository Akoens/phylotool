package nl.afkoens.phylotool;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import nl.afkoens.phylotool.cli.App;

/** Runs the whole pipeline on every real dataset in data/ (tests run with app/ as working directory). */
class RealDataTest {

  // Six bacteria from GenBank; the Staphylococcus record holds the IUPAC code Y.
  @Test
  void second16sDatasetGivesTreeWithAllSixTaxa(@TempDir Path dir) throws Exception {
    Path nwk = dir.resolve("out.nwk");

    int code = App.commandLine().execute("run", "../data/bacteria_16s_2.fasta", "-o", nwk.toString());

    assertEquals(0, code);
    String tree = Files.readString(nwk);
    assertTrue(tree.startsWith("(") && tree.endsWith(");\n"), tree);
    for (String id : new String[] {"LC069032.1", "HE978271.1", "AJ276351.1", "X68416.1", "NR_114581.1",
        "LC508803.1"})
      assertTrue(tree.contains(id + ":"), id + " missing in " + tree);
  }

  // The other sets in data/: 16S rRNA from NCBI RefSeq (23 sequences, DNA), and from UniProt
  // Swiss-Prot cytochrome c from 20 species (the classic protein phylogeny, about 105 residues) and
  // CFTR from 6 vertebrates (about 1,480 residues).
  @ParameterizedTest
  @CsvSource({"bacteria_16s.fasta, 23", "cytochrome_c.fasta, 20", "cftr_6species.fasta, 6"})
  void dataSetGivesTreeWithEveryId(String file, int count, @TempDir Path dir) throws Exception {
    Path fasta = Path.of("../data", file);
    Path nwk = dir.resolve("out.nwk");

    int code = App.commandLine().execute("run", fasta.toString(), "-o", nwk.toString());

    assertEquals(0, code);
    String tree = Files.readString(nwk);
    List<String> ids = Files.readAllLines(fasta).stream()
        .filter(l -> l.startsWith(">")).map(l -> l.substring(1).split("\\s+")[0]).toList();
    assertEquals(count, ids.size());
    for (String id : ids) assertTrue(tree.contains(id + ":"), id + " missing in " + tree);
  }
}
