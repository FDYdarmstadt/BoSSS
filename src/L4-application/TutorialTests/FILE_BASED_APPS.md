# File-based tutorial tests

To create a starting FBA from a C# notebook, run from the repository root:

```text
python internal/src/private-hllmnn/FileBasedApps/notebook-to-fba.py path/to/tutorial.ipynb
```

The output is written beside the notebook as `tutorial.fba.cs`; use `-o` to
choose a different output path and `--header` to choose an existing
`getbosspad.cs`. Existing files are not overwritten. Markdown and code cell
order are retained for executable cells; ordinary `using` directives are moved
to the top, standalone type declarations are moved after top-level statements,
and simple final expressions become `Display(...)`. Notebook outputs are not copied.
Standalone top-level `Display(...)` calls are followed by a cell break when
more code follows in the same cell. Markdown provides its own boundaries;
displays inside loops and other blocks are left for manual review.
The tool comments out `#r` and notebook directives and warns about them: review
the generated app, its dependencies, cell scope, implicit displays and any
side effects before running. The generated app initializes the HTML report and
ends through `BoSSSshell.End()`.

The translator is an experimental tool in the private FileBasedApps folder.
The default header uses the NuGet package. For local development, use a
`getbosspad.cs` alongside the generated FBA with its relative `#:project`
reference, and pass that file with `--header`. A header in a different
directory works in NuGet mode, but SDK 10.0.404 does not reliably resolve its
relative `#:project` from an FBA elsewhere.

`AllUpTest.RunWorksheet` dispatches `.fba.cs` files to `FileBasedAppRunner`;
existing Jupyter and worksheet tests continue through `NotebookRunner`. Register
each tutorial as an NUnit test and list its source with `NUnitFileToCopyHack`.
The runner stages the FBA and generates its own `getbosspad.cs` in the report
directory; tutorials needing additional inputs must add explicit staging support.

The runner generates a relative `#:project` reference to the checkout's
BoSSSpad project, so the smoke test needs the BoSSS source checkout and no
experimental BoSSS NuGet package. It does not read the tutorial's header.
It also needs .NET SDK 10.0.300 or newer, a compatible native installation and
gnuplot on PATH. Third-party NuGet dependencies must still be available to restore.
Build the solution in the same Debug or Release configuration first: the FBA
uses that configuration and does not rebuild the referenced projects while
PublicTestRunner is running.
A deployed test job without the project source cannot use this runner.

Run a single test from PublicTestRunner's build directory, for example:

```text
dotnet PublicTestRunner.dll nunit3 TutorialTests --test=BoSSS.Application.TutorialTests.AllUpTest.Run__FileBasedApp --result=result.xml
```

All runs share `fba-reports/` under the runner's working directory. Each app's
staged source and HTML remain there, together with one `getbosspad.cs`. The
runner creates its header only if it is absent and verifies any existing header
matches the generated configuration. Remove the staged header if it comes from
an older, incompatible runner configuration. Runs using that directory
are serialized to prevent simultaneous writes to shared source and report files.
Re-running an app replaces its staged source and report;
tutorials must have different filenames to avoid overwriting one another. Archive
`public/src/L4-application/PublicTestRunner/bin/Release/net10.0/fba-reports/*.html`
in Jenkins. Separate PublicTestRunner processes should still use separate
workspaces: they can conflict over other runner files before reaching the FBA
workspace lock. The process times out after ten minutes. A full tutorial run still
needs the existing Jupyter prerequisites for tests that have not been migrated.
