package nl.afkoens.phylotool.model;

/** Bad input data; the CLI maps this to exit code 1. */
public class InvalidInputException extends RuntimeException {
  public InvalidInputException(String message) {
    super(message);
  }
}
