package nl.afkoens.phylotool.pipeline;

import java.util.List;

import nl.afkoens.phylotool.distance.DistanceCalculator;
import nl.afkoens.phylotool.model.Alignment;
import nl.afkoens.phylotool.model.DistanceMatrix;
import nl.afkoens.phylotool.model.InvalidInputException;
import nl.afkoens.phylotool.model.Sequence;
import nl.afkoens.phylotool.model.Tree;
import nl.afkoens.phylotool.msa.ProgressiveAligner;
import nl.afkoens.phylotool.tree.NeighborJoining;

/** Runs the stages in order: multiple alignment, distances, neighbour-joining tree. */
public class Pipeline {

  public record Result(Alignment alignment, DistanceMatrix distances, Tree tree) {}

  private final ProgressiveAligner aligner;
  private final DistanceCalculator distances;

  public Pipeline(ProgressiveAligner aligner, DistanceCalculator distances) {
    this.aligner = aligner;
    this.distances = distances;
  }

  public Result run(List<Sequence> sequences, double maxGapFraction) {
    if (sequences.size() < 2) throw new InvalidInputException("need at least 2 sequences");
    Alignment aln = aligner.align(sequences);
    DistanceMatrix dm = distances.compute(aln, maxGapFraction);
    return new Result(aln, dm, NeighborJoining.build(dm));
  }
}
