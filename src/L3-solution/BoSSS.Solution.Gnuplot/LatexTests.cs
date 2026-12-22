using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;

namespace BoSSS.Solution.Gnuplot {

    /// <summary>
    /// Tests of the LaTeX output (<see cref="LatexContainer"/>, `PlotLatex`, `SaveLaTeX`);
    /// requires `gnuplot`, found by <see cref="Gnuplot.GetGnuplotPath"/> (i.e., in the PATH or, on Windows, in the BoSSS installation); `pdflatex` is only required (and LaTeX compilation is only performed)
    /// if the environment variable `LATEXTESTS_COMPILE` is defined, non-empty and non-zero (see <see cref="CompileLatex"/>);
    /// this is the case in the GitLab job `GnuplotLatexChecking`, but not on the cluster nodes (`runjobmanager`).
    /// All output files (`.tex`, `.gp`, `.csv`, `.pdf`, `.log`) are written to the folder <see cref="OutputRoot"/>,
    /// one sub-folder per test.
    /// </summary>
    [TestFixture]
    public static class LatexTests {

        /// <summary>
        /// Folder (relative to the working directory) for the output of all tests in this class.
        /// </summary>
        public const string OutputRoot = "GnuplotLatexTestOutput";

        static readonly string[] SpecialStrings = new string[] {
            "Time [s]", "a_b", "x/y", @"back\slash", "50%", "A&B", "#1", "$u_h^2$", "x^2", "a~b", "{curly}", "Größe äöüß", "", "123", @"\section{x}", "x1", "x2", "< > |"
        };

        /// <summary>
        /// True, if the environment variable `LATEXTESTS_COMPILE` is defined, non-empty and non-zero;
        /// only then, LaTeX is checked for and the compilation is performed.
        /// </summary>
        public static bool CompileLatex {
            get {
                string v = Environment.GetEnvironmentVariable("LATEXTESTS_COMPILE");
                if(v == null)
                    return false;
                v = v.Trim();
                return v.Length > 0 && v != "0";
            }
        }

        static string PrepareOutDir(string name) {
            string dir = Path.Combine(Directory.GetCurrentDirectory(), OutputRoot, name);
            if(Directory.Exists(dir))
                Directory.Delete(dir, true);
            Directory.CreateDirectory(dir);
            return dir;
        }

        static bool ToolAvailable(string exe, string args, out string output) {
            try {
                var psi = new ProcessStartInfo(exe, args) {
                    RedirectStandardOutput = true,
                    RedirectStandardError = true,
                    RedirectStandardInput = true,
                    UseShellExecute = false
                };
                using(var p = Process.Start(psi)) {
                    p.StandardInput.Close();
                    output = p.StandardOutput.ReadToEnd() + p.StandardError.ReadToEnd();
                    p.WaitForExit();
                    return p.ExitCode == 0;
                }
            } catch(Exception e) {
                output = e.Message;
                return false;
            }
        }

        /// <summary>
        /// Checks the external tools; fails with a clear message if one is missing.
        /// </summary>
        [OneTimeSetUp]
        public static void CheckTools() {
            // same lookup as used for plotting: on Windows, the gnuplot shipped with BoSSS need not be in the PATH
            string gnuplot;
            try {
                gnuplot = Gnuplot.GetGnuplotPath();
            } catch(Exception e) {
                Assert.Fail("Unable to find gnuplot (must be in the PATH or, on Windows, in the BoSSS installation): " + e.Message);
                return;
            }
            if(!ToolAvailable(gnuplot, "--version", out string o1))
                Assert.Fail($"Unable to run '{gnuplot} --version': {o1}");
            Console.WriteLine("Found " + o1.Trim());
            if(CompileLatex && !ToolAvailable("pdflatex", "--version", out string o2))
                Assert.Fail("Unable to run 'pdflatex --version' (a LaTeX installation must be in the PATH): " + o2);
        }

        static Plot2Ddata Curve(string xlabel, string ylabel, string title, params string[] names) {
            var p = new Plot2Ddata();
            p.Xlabel = xlabel;
            p.Ylabel = ylabel;
            p.Title = title;
            int k = 1;
            foreach(var n in names) {
                p.AddDataGroup(n, new double[] { 1, 2, 3, 4 }, new double[] { k, 2 * k, 3 * k, 5 * k });
                k++;
            }
            return p;
        }

        static void CheckTexFile(string texFile, LatexContainer lc) {
            string tex = File.ReadAllText(texFile);
            Assert.IsTrue(tex.Contains(@"\providecommand"), "missing \\providecommand in " + texFile);
            Assert.IsFalse(tex.Contains("BPLTPH"), "unresolved placeholder in " + texFile);
            foreach(var m in lc.Macros.Keys) {
                Assert.IsTrue(tex.Contains(@"\providecommand{" + m + "}"), "missing default for macro " + m);
            }
        }

        /// <summary>
        /// Single plot with special characters in labels, title and curve names; 
        /// `SaveLaTeX` with minimal example, which is compiled.
        /// </summary>
        [Test]
        public static void SpecialCharacters_SinglePlot() {
            string dir = PrepareOutDir(nameof(SpecialCharacters_SinglePlot));

            // several plots, so that every string is used
            for(int i = 0; i < SpecialStrings.Length; i++) {
                string s = SpecialStrings[i];
                var p = Curve(s, SpecialStrings[(i + 1) % SpecialStrings.Length], SpecialStrings[(i + 2) % SpecialStrings.Length], s, "curve " + s);
                string tex = Path.Combine(dir, $"single{i}.tex");
                var lc = p.SaveLaTeX(tex, WriteMinimalExample: true, PerformLatexCompilation: CompileLatex);
                CheckTexFile(tex, lc);
                if(CompileLatex)
                    Assert.IsTrue(File.Exists(Path.Combine(dir, $"single{i}_main.pdf")), "no pdf for " + s);
                Assert.IsTrue(File.Exists(Path.Combine(dir, $"single{i}.gp")));
                Assert.IsTrue(File.Exists(Path.Combine(dir, $"single{i}_data_0.csv")));
            }

            // logarithmic axes
            {
                var p = Curve("h", "error_L2", "Convergence", "u", "p");
                p.LogX = true;
                p.LogY = true;
                string tex = Path.Combine(dir, "loglog.tex");
                var lc = p.SaveLaTeX(tex, WriteMinimalExample: true, PerformLatexCompilation: CompileLatex);
                CheckTexFile(tex, lc);
                if(CompileLatex)
                    Assert.IsTrue(File.Exists(Path.Combine(dir, "loglog_main.pdf")));
            }

            // all strings in one plot (also: collision of macro names, e.g. 'x1', 'x2')
            {
                var p = Curve("Time [s]", "x1", "x2", SpecialStrings);
                var lc = p.PlotLatex();
                Assert.IsTrue(lc.Macros.ContainsKey(@"\bpltxa") && lc.Macros.ContainsKey(@"\bpltxb"), "expecting disambiguated macro names for 'x1', 'x2'");
                Assert.AreEqual("Time [s]", lc.Macros[@"\bpltTimeS"]);
                Assert.IsTrue(lc.Macros.Keys.Any(k => k.StartsWith(@"\bpltstring")), "expecting generic macro for strings without letters");
                string tex = Path.Combine(dir, "all.tex");
                lc.WriteMinimalCompileableExample(Path.Combine(dir, "all_main.tex"), "all.tex", PerformLatexCompilation: CompileLatex);
                CheckTexFile(tex, lc);
            }
        }

        /// <summary>
        /// Multi-plots (array and list with layout), same strings in several subplots, empty strings.
        /// </summary>
        [Test]
        public static void SpecialCharacters_MultiPlot() {
            string dir = PrepareOutDir(nameof(SpecialCharacters_MultiPlot));

            var plots = new Plot2Ddata[2, 2];
            plots[0, 0] = Curve("Time [s]", "u_h / %", "Title #1", "a_b", "$u^2$");
            plots[0, 1] = Curve("Time [s]", "", "", "x1");
            plots[1, 0] = Curve(@"back\slash & {x}", "Größe", null, "x2");
            plots[1, 1] = null;

            string tex = Path.Combine(dir, "multi.tex");
            var lc = plots.SaveLaTeX(tex, WriteMinimalExample: true, PerformLatexCompilation: CompileLatex);
            CheckTexFile(tex, lc);
            if(CompileLatex)
                Assert.IsTrue(File.Exists(Path.Combine(dir, "multi_main.pdf")));

            var list = new List<Plot2Ddata> { plots[0, 0], plots[0, 1], plots[1, 0] };
            string tex2 = Path.Combine(dir, "list.tex");
            var lc2 = list.SaveLaTeX(tex2, new int[,] { { 0, 1 }, { 2, -1 } }, WriteMinimalExample: true, PerformLatexCompilation: CompileLatex);
            CheckTexFile(tex2, lc2);
            if(CompileLatex)
                Assert.IsTrue(File.Exists(Path.Combine(dir, "list_main.pdf")));
        }

        /// <summary>
        /// A macro which is defined before `\input` overrides the default text in the compiled output.
        /// </summary>
        [Test]
        public static void MacroOverride() {
            if(!CompileLatex)
                Assert.Ignore("LaTeX compilation is disabled (environment variable LATEXTESTS_COMPILE is not set).");
            string dir = PrepareOutDir(nameof(MacroOverride));

            var p = Curve("Time [s]", "u_h", "Title", "curve_1");
            var lc = p.SaveLaTeX(Path.Combine(dir, "fig.tex"));
            Assert.IsTrue(lc.Macros.ContainsKey(@"\bpltTimeS"));

            foreach(bool overrideIt in new[] { false, true }) {
                string main = overrideIt ? "main_override" : "main_default";
                File.WriteAllText(Path.Combine(dir, main + ".tex"),
                    "\\documentclass{article}\n\\usepackage[T1]{fontenc}\n\\usepackage{graphicx}\n\\usepackage{color}\n" +
                    (overrideIt ? "\\newcommand{\\bpltTimeS}{OVERRIDDENTEXT}\n" : "") +
                    "\\begin{document}\n\\input{fig.tex}\n\\typeout{MACROTEXT=[\\bpltTimeS]}\n\\end{document}\n");

                var psi = new ProcessStartInfo("pdflatex", $"-interaction=nonstopmode -halt-on-error {main}.tex") {
                    WorkingDirectory = dir,
                    RedirectStandardOutput = true,
                    RedirectStandardError = true,
                    RedirectStandardInput = true,
                    UseShellExecute = false
                };
                using(var proc = Process.Start(psi)) {
                    proc.StandardInput.Close();
                    string stdout = proc.StandardOutput.ReadToEnd();
                    proc.StandardError.ReadToEnd();
                    proc.WaitForExit();
                    Assert.AreEqual(0, proc.ExitCode, "pdflatex failed:\n" + stdout);
                }
                string log = File.ReadAllText(Path.Combine(dir, main + ".log"));
                if(overrideIt) {
                    StringAssert.Contains("MACROTEXT=[OVERRIDDENTEXT]", log);
                } else {
                    StringAssert.Contains("MACROTEXT=[Time {[}s{]}]", log.Replace("Time [s]", "Time {[}s{]}"));
                }

                // additionally, check the pdf text (if pdftotext is available)
                if(ToolAvailable("pdftotext", $"\"{Path.Combine(dir, main + ".pdf")}\" \"{Path.Combine(dir, main + ".txt")}\"", out _)) {
                    string txt = File.ReadAllText(Path.Combine(dir, main + ".txt"));
                    if(overrideIt) {
                        StringAssert.Contains("OVERRIDDENTEXT", txt);
                        StringAssert.DoesNotContain("Time", txt);
                    } else {
                        StringAssert.Contains("Time", txt);
                        StringAssert.DoesNotContain("OVERRIDDENTEXT", txt);
                    }
                }
            }
        }

        /// <summary>
        /// `SaveLaTeX` creates the (nested) output directory, and `SaveToPNG` etc. are not affected.
        /// </summary>
        [Test]
        public static void SaveLaTeX_CreatesDirectory() {
            string dir = PrepareOutDir(nameof(SaveLaTeX_CreatesDirectory));
            var p = Curve("x", "y", "t", "c");
            string tex = Path.Combine(dir, "a", "b", "plot.tex");
            p.PlotLatex().WriteMinimalCompileableExample(Path.Combine(dir, "c", "d", "main.tex"), PerformLatexCompilation: CompileLatex);
            if(CompileLatex)
                Assert.IsTrue(File.Exists(Path.Combine(dir, "c", "d", "main.pdf")));
            else
                Assert.IsTrue(File.Exists(Path.Combine(dir, "c", "d", "main.tex")));
            p.SaveLaTeX(tex, PerformLatexCompilation: CompileLatex);
            Assert.IsTrue(File.Exists(tex));

            // a failing compilation must be reported
            if(!CompileLatex)
                return;
            var lc = p.PlotLatex();
            lc.Macros[@"\bpltx"] = "x";
            lc.LatexCode = lc.LatexCode + "\n\\undefinedcommandxyz\n";
            Assert.Throws<IOException>(() => lc.WriteMinimalCompileableExample(Path.Combine(dir, "bad", "main.tex")));
        }
    }
}
