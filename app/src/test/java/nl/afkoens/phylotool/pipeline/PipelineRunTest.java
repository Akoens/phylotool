package nl.afkoens.phylotool.pipeline;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import nl.afkoens.phylotool.align.MatchMismatch;
import nl.afkoens.phylotool.align.LinearGap;
import nl.afkoens.phylotool.align.NeedlemanWunsch;
import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.distance.JukesCantor;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.msa.ProgressiveAligner;

class PipelineRunTest {

  private static Pipeline pipeline() {
    return new Pipeline(new ProgressiveAligner(new NeedlemanWunsch(MatchMismatch.dnaDefault(), new LinearGap(-2))),
        new DistanceCalculator(new JukesCantor()));
  }

  // The three sequences of fasta/multi.fasta.
  @Test
  void runReturnsAlignmentDistancesAndTree() {
    Pipeline.Result r = pipeline().run(List.of(new Sequence("seq1", "ACGTACGT"),
        new Sequence("seq2", "ACGTTGCA"), new Sequence("seq3", "TTGACCAN")), 1.0);

    assertEquals(3, r.alignment().rows().size());
    assertEquals(3, r.distances().d().length);
    assertEquals(3, r.distances().d()[0].length);
    String newick = r.tree().toNewick();
    assertTrue(newick.contains("seq1") && newick.contains("seq2") && newick.contains("seq3"), newick);
  }

  @Test
  void oneSequenceIsRejected() {
    assertThrows(InvalidInputException.class,
        () -> pipeline().run(List.of(new Sequence("seq1", "ACGT")), 1.0));
  }
}
