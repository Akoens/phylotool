package nl.afkoens.phylotool.pipeline;

import java.util.List;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import nl.afkoens.phylotool.tree.NeighborJoining;

/**
 * Runs the stages in order: multiple alignment, distances, neighbour-joining tree (story 9). The
 * aligner and the distance calculator come in through the constructor (ADR-5), so the pipeline does
 * not know about alphabets or models. Any stage that fails stops the run with its exception.
 */
public class Pipeline {

  /** The output of every stage, so the caller can also write the alignment and the matrix. */
  public record Result(Alignment alignment, DistanceMatrix distances, Tree tree) {}

  private final ProgressiveAligner aligner;
  private final DistanceCalculator distances;

  public Pipeline(ProgressiveAligner aligner, DistanceCalculator distances) {
    this.aligner = aligner;
    this.distances = distances;
  }

  /** @throws nl.afkoens.phylotool.model.InvalidInputException for fewer than 2 sequences or saturated distances */
  public Result run(List<Sequence> sequences, double maxGapFraction) {
    Alignment aln = aligner.align(Sequence.requireAtLeastTwo(sequences));
    DistanceMatrix dm = distances.compute(aln, maxGapFraction);
    return new Result(aln, dm, NeighborJoining.build(dm));
  }
}
