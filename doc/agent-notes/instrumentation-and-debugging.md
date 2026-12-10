# Instrumentation and debugging

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when debugging, profiling or adding tracing to code.

- to perform debugging tasks, agents should mainly rely on diagnostic tools already available in BoSSS
- BoSSS features an online profiling and tracing:
  - methods which should be instrumented must be augmented by a `FuncTrace`-block; 
  - parts within a method can be measured using a `BlockTrace`;
  - these objects might also be used to issue warnings, errors and information.
  - example
    ```csharp
    void SomeMethod() {
      using(var tr = new FuncTrace()) {
         using(new BlockTrace("name-of-block", tr)) {
          // etc
        }

        tr.Info("this is some info string");
        tr.Warning("it is going to be critical");
        tr.Error("something failed");
      }
    }
    ```
  - on exit, resp., at various points during runtime, each process writes
    - a `profiling_summary*.txt` which contains runtimes in text form
    - a `trace*.txt` file which contains messages when a func- or block-trace was entered
    - these files are huge, so they are best analyzed using tools such as `grep`, `tail`, ...
    - tracing can be controlled via the control object (an instance of a derivative of `BoSSS.Solution.Control.AppControl`,
      see `public/src/L3-solution/BoSSS.Solution/AppControl.cs`)
      - If a solver is set to write to a database 
        (cf. `BoSSS.Solution.Control.AppControl.savetodb`), these files are saved in the session directory within the database,
        which is also listed after the solver banner
      - Otherwise, tracing and profiling information are stored in the current work directory
      - trace-files from standard solver runs (not from the test runners) are lz4-compressed, 
      - the information which is written is controlled by `BoSSS.Solution.Control.AppControl.TracingNamespaces`
      - the test runners currently save raw text files in the current working directory
