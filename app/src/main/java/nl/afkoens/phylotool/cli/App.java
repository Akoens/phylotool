package nl.afkoens.phylotool.cli;

import nl.afkoens.phylotool.model.InvalidInputException;
import picocli.CommandLine;
import picocli.CommandLine.Command;

/**
 * The top-level {@code phylotool} command and the program entry point. It only lists the
 * subcommands; each lives in its own class (ADR-2).
 */
@Command(name = "phylotool", mixinStandardHelpOptions = true, version = "phylotool 0.1",
    description = "DNA or protein FASTA to Newick tree.",
    subcommands = {RunCommand.class, AlignCommand.class, MsaCommand.class, DistanceCommand.class,
        TreeCommand.class, BootstrapCommand.class})
public class App implements Runnable {

  public static void main(String[] args) {
    System.exit(commandLine().execute(args));
  }

  /** Bad input data exits with 1, everything else that goes wrong with 2. */
  public static CommandLine commandLine() { // also used by the tests, to run commands in-process
    return new CommandLine(new App())
        .setExecutionExceptionHandler((e, cmd, parse) -> {
          cmd.getErr().println("error: " + e.getMessage());
          return e instanceof InvalidInputException ? 1 : 2;
        });
  }

  /** Without a subcommand, print the usage. */
  @Override
  public void run() {
    new CommandLine(this).usage(System.out);
  }
}
