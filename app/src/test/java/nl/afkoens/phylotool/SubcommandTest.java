package nl.afkoens.phylotool;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.net.URISyntaxException;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.cli.App;

class SubcommandTest {

  record Result(int code, String out, String err) {}

  private static String resource(String name) throws URISyntaxException {
    return Path.of(SubcommandTest.class.getResource(name).toURI()).toString();
  }

  private static Result run(String... args) {
    var out = new ByteArrayOutputStream();
    var err = new ByteArrayOutputStream();
    PrintStream oldOut = System.out, oldErr = System.err;
    System.setOut(new PrintStream(out));
    System.setErr(new PrintStream(err));
    try {
      int code = App.commandLine().setErr(new java.io.PrintWriter(err, true)).execute(args);
      return new Result(code, out.toString(), err.toString());
    } finally {
      System.setOut(oldOut);
      System.setErr(oldErr);
    }
  }

  @Test
  void alignPrintsAlignedFastaAndScore() throws URISyntaxException {
    Result r = run("align", resource("/fasta/multi.fasta"));
    assertEquals(0, r.code, r.err);
    String[] lines = r.out.split("\n");
    assertEquals(4, lines.length);
    assertEquals(">seq1", lines[0]);
    assertEquals(">seq2", lines[2]);
    assertEquals(lines[1].length(), lines[3].length());
    assertEquals("ACGTACGT", lines[1].replace("-", ""));
    assertTrue(r.err.contains("score: "), r.err);
  }

  @Test
  void alignNeedsAtLeastTwoSequences() throws URISyntaxException {
    assertEquals(1, run("align", resource("/fasta/single.fasta")).code);
  }

  @Test
  void msaPrintsEqualLengthRowsInInputOrder() throws URISyntaxException {
    Result r = run("msa", resource("/fasta/multi.fasta"));
    assertEquals(0, r.code, r.err);
    String[] lines = r.out.split("\n");
    assertEquals(6, lines.length);
    assertEquals(">seq1", lines[0]);
    assertEquals(">seq3", lines[4]);
    assertEquals(lines[1].length(), lines[3].length());
    assertEquals(lines[1].length(), lines[5].length());
  }

  @Test
  void distancePrintsPhylipWithJukesCantorValues() throws URISyntaxException {
    Result r = run("distance", resource("/fasta/aligned.fasta"));
    assertEquals(0, r.code, r.err);
    String[] lines = r.out.split("\n");
    assertEquals("3", lines[0]);
    String[] rowA = lines[1].split(" ");
    assertEquals("a", rowA[0]);
    assertEquals(-0.75 * Math.log(1 - 4 * 0.1 / 3), Double.parseDouble(rowA[2]), 1e-6);
  }

  @Test
  void distanceRejectsUnequalRowLengthsWithExitCode1() throws URISyntaxException {
    Result r = run("distance", resource("/fasta/unequal_lengths.fasta"));
    assertEquals(1, r.code);
    assertTrue(r.err.startsWith("error: "), r.err);
  }

  @Test
  void maxGapFractionOutsideZeroToOneIsUsageError() throws URISyntaxException {
    assertEquals(2, run("distance", resource("/fasta/aligned.fasta"), "--max-gap-fraction", "1.5").code);
  }

  @Test
  void treePrintsNewickFromPhylipMatrix() throws URISyntaxException {
    Result r = run("tree", resource("/phylip/additive.phy"));
    assertEquals(0, r.code, r.err);
    assertEquals("((A:1.000000,B:2.000000):3.000000,C:1.000000,D:2.000000);\n", r.out);
  }

  @Test
  void subcommandsHonourOutputOption(@org.junit.jupiter.api.io.TempDir Path dir) throws Exception {
    Path out = dir.resolve("t.nwk");
    Result r = run("tree", resource("/phylip/additive.phy"), "-o", out.toString());
    assertEquals(0, r.code, r.err);
    assertEquals("", r.out);
    assertTrue(java.nio.file.Files.readString(out).endsWith(");\n"));
  }

  @Test
  void unknownSubcommandIsUsageError() {
    assertEquals(2, run("frobnicate").code);
  }

  // --- Gap options (story 4) ---

  @Test
  void positiveGapOpenIsUsageError() throws URISyntaxException {
    assertEquals(2, run("align", resource("/fasta/multi.fasta"), "--gap-open", "3").code);
  }

  @Test
  void affineGapsAreAccepted() throws URISyntaxException {
    Result r = run("align", resource("/fasta/multi.fasta"), "--gap-open", "-10", "--gap-extend", "-1");
    assertEquals(0, r.code, r.err);
  }

  // --- Local alignment (story 3) ---

  @Test
  void localAlignmentReportsScoreAndStarts() throws URISyntaxException {
    Result r = run("align", resource("/fasta/multi.fasta"), "--local");
    assertEquals(0, r.code, r.err);
    assertTrue(r.err.contains("score: ") && r.err.contains("start: "), r.err);
  }

  // --- Bootstrap (story 8) ---

  @Test
  void bootstrapIsReproducibleThroughTheSeed() throws URISyntaxException {
    String[] args = {"bootstrap", resource("/golden/family8.aln.fasta"), "--replicates", "20", "--seed", "7"};
    Result first = run(args), second = run(args);
    assertEquals(0, first.code, first.err);
    assertEquals(first.out, second.out);
    assertTrue(java.util.regex.Pattern.compile("\\)\\d+:").matcher(first.out).find(), first.out);
  }

  @Test
  void runWritesSupportValuesWhenAskedForBootstrap() throws URISyntaxException {
    Result r = run("run", resource("/golden/family8.fasta"), "--bootstrap", "10");
    assertEquals(0, r.code, r.err);
    assertTrue(java.util.regex.Pattern.compile("\\)\\d+:").matcher(r.out).find(), r.out);
  }

  @Test
  void alignHelpListsGapOptions() {
    Result r = run("align", "--help");
    assertTrue(r.out.contains("--gap-open") && r.out.contains("--gap-extend"), r.out);
  }

  // --- Protein (story 11) ---

  @Test
  void msaDetectsProteinAndSaysSo() throws URISyntaxException {
    Result r = run("msa", resource("/fasta/protein.fasta"));
    assertEquals(0, r.code, r.err);
    String[] lines = r.out.split("\n");
    assertEquals(8, lines.length);
    for (int i = 3; i < 8; i += 2) assertEquals(lines[1].length(), lines[i].length());
    assertTrue(r.err.contains("alphabet: protein (detected"), r.err);
  }

  @Test
  void forcingDnaOnProteinIsBadInput() throws URISyntaxException {
    assertEquals(1, run("msa", "--alphabet", "dna", resource("/fasta/protein.fasta")).code);
  }

  @Test
  void unknownAlphabetIsUsageError() throws URISyntaxException {
    assertEquals(2, run("msa", "--alphabet", "rna", resource("/fasta/multi.fasta")).code);
  }

  @Test
  void runOnProteinWritesNewickWithEveryId() throws URISyntaxException {
    Result r = run("run", resource("/fasta/protein.fasta"));
    assertEquals(0, r.code, r.err);
    for (String id : new String[] {"human", "horse", "yeast", "wheat"}) assertTrue(r.out.contains(id + ":"), r.out);
  }

  @Test
  void distanceOnAlignedProteinWritesPhylip() throws URISyntaxException {
    Result r = run("distance", resource("/fasta/protein_aligned.fasta"));
    assertEquals(0, r.code, r.err);
    assertTrue(r.out.startsWith("4\n"), r.out);
  }

  @Test
  void bootstrapOnAlignedProteinWritesSupport() throws URISyntaxException {
    Result r = run("bootstrap", "--replicates", "10", resource("/fasta/protein_aligned.fasta"));
    assertEquals(0, r.code, r.err);
    assertTrue(r.out.endsWith(");\n"), r.out);
  }

  @Test
  void localAlignmentWorksOnProteinWithDefaultGaps() throws URISyntaxException {
    Result r = run("align", "--local", resource("/fasta/protein.fasta"));
    assertEquals(0, r.code, r.err);
    assertTrue(r.err.contains("score: "), r.err);
  }

  @Test
  void dnaStderrHasNoAlphabetLine() throws URISyntaxException {
    assertTrue(!run("msa", resource("/fasta/multi.fasta")).err.contains("alphabet"));
  }

  @Test
  void helpListsTheAlphabetOption() {
    assertTrue(run("msa", "--help").out.contains("--alphabet"));
  }
}
