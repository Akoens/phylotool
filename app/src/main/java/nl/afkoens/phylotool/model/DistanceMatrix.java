package nl.afkoens.phylotool.model;

import java.util.List;

/**
 * Symmetric matrix with a zero diagonal: d[i][j] is the distance between ids i and j. Not copied on
 * construction, so callers must not change the array afterwards.
 */
public record DistanceMatrix(List<String> ids, double[][] d) {}
