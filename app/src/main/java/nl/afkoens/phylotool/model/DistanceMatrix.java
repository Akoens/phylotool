package nl.afkoens.phylotool.model;

import java.util.List;

/** Symmetric matrix with a zero diagonal. */
public record DistanceMatrix(List<String> ids, double[][] d) {}
