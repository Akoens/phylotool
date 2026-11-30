package nl.afkoens.phylotool.io;

import nl.afkoens.phylotool.model.InvalidInputException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/**
 * Template Method (ADR-6): every reader loads the file, parses its structure, then validates its
 * content. {@link #read} fixes that order and is final; subclasses only fill in the two steps.
 */
public abstract class ReaderTemplate<T> {

  /** @throws InvalidInputException when the file cannot be read or its content is invalid */
  public final T read(Path path) {
    String raw;
    try {
      raw = Files.readString(path);
    } catch (IOException e) {
      throw new InvalidInputException("cannot read " + path + ": " + e.getMessage());
    }
    return validate(parse(raw));
  }

  /** Structure: turns the text into a value, or throws InvalidInputException. */
  protected abstract T parse(String raw);

  /** Content: checks and normalises the parsed value, or throws InvalidInputException. */
  protected abstract T validate(T parsed);
}
