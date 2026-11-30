package nl.afkoens.phylotool.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import picocli.CommandLine.Option;

/** Shared -o/--output option: results go to the file when set, else to stdout. */
class OutputOption {
  @Option(names = {"-o", "--output"}, description = "write the result here instead of stdout") Path output;

  /** Writes text to the -o file, or to stdout when none was given. */
  void write(String text) throws IOException {
    if (output != null) Files.writeString(output, text);
    else System.out.print(text);
  }
}
