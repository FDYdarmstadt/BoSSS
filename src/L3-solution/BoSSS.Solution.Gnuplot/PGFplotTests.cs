using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using System.Threading;

namespace BoSSS.Solution.Gnuplot {

    /// <summary>
    /// Tests of the PGFPlots backend (`ToPGFplot`, `PlotLatex`/`SaveLaTeX` with <see cref="LatexBackend.PGFPlots"/>);
    /// `pdflatex` (with TikZ and PGFPlots) is only required, and compilation is only performed, if <see cref="LatexTests.CompileLatex"/>,
    /// i.e., if the environment variable `LATEXTESTS_COMPILE` is set (GitLab job `PGFplotLatexChecking`).
    /// Only the tests which compare with the gnuplot backend require `gnuplot`.
    /// All output is written to the folder <see cref="OutputRoot"/>, one sub-folder per test.
    /// </summary>
    [TestFixture]
    public static class PGFplotTests {

        /// <summary>
        /// Folder (relative to the working directory) for the output of all tests in this class.
        /// </summary>
        public const string OutputRoot = "PGFplotLatexTestOutput";

        static bool CompileLatex => LatexTests.CompileLatex;

        static readonly string[] SpecialStrings = new string[] {
            "Time [s]", "a_b", "x/y", @"back\slash", "50%", "A&B", "#1", "$u_h^2$", "x^2", "a~b", "{curly}", "Größe äöüß", "", "123", @"\section{x}", "x1", "x2", "< > |"
        };

        static string PrepareOutDir(string name) {
            string dir = Path.Combine(Directory.GetCurrentDirectory(), OutputRoot, name);
            if(Directory.Exists(dir))
                Directory.Delete(dir, true);
            Directory.CreateDirectory(dir);
            return dir;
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

        /// <summary>
        /// Saves (with minimal example) and, if enabled, compiles; returns the content of the figure file.
        /// </summary>
        static string Save(LatexContainer lc, string dir, string name) {
            Assert.AreEqual(LatexBackend.PGFPlots, lc.Backend);
            lc.WriteMinimalCompileableExample(Path.Combine(dir, name + "_main.tex"), name + ".tex", CompileLatex);
            if(CompileLatex)
                Assert.IsTrue(File.Exists(Path.Combine(dir, name + "_main.pdf")), "no pdf for " + name);
            string tex = File.ReadAllText(Path.Combine(dir, name + ".tex"));
            Assert.IsFalse(tex.Contains("BPLTPH"), "unresolved placeholder");
            foreach(var m in lc.Macros.Keys)
                Assert.IsTrue(tex.Contains(@"\providecommand{" + m + "}"), "missing default for macro " + m);
            return tex;
        }

        /// <summary>
        /// The inline data tables of a figure, in the order of the file.
        /// </summary>
        static List<(double x, double y)[]> Tables(string tex) {
            var r = new List<(double, double)[]>();
            foreach(Match m in Regex.Matches(tex, @"table(?:\[x=drawx, y=drawy\])? \{\r?\nx y(?: drawx drawy)?\r?\n(.*?)\};", RegexOptions.Singleline)) {
                double Parse(string s) => s switch {
                    "nan" => double.NaN,
                    "inf" => double.PositiveInfinity,
                    "-inf" => double.NegativeInfinity,
                    _ => double.Parse(s, CultureInfo.InvariantCulture)
                };
                r.Add(m.Groups[1].Value.Split(new[] { '\n' }, StringSplitOptions.RemoveEmptyEntries)
                    .Select(l => l.Trim().Split(' '))
                    .Where(c => !(c.Length == 4 && c[0] == "nan" && c[1] == "nan")) // additional rows for drawing only
                    .Select(c => (Parse(c[0]), Parse(c[1])))
                    .ToArray());
            }
            return r;
        }

        static int Count(string s, string token) => Regex.Matches(s, Regex.Escape(token)).Count;

        static double[] Numbers(string tex, string key) {
            return Regex.Matches(tex, @"(?<=\n  )" + key + @"=([-+0-9.eE]+)(cm)?")
                .Select(m => double.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture)).ToArray();
        }

        /// <summary>
        /// Special characters, empty and repeated strings, macro collisions, math; same macros as for gnuplot; single plot.
        /// </summary>
        [Test]
        public static void SpecialCharacters_SinglePlot() {
            string dir = PrepareOutDir(nameof(SpecialCharacters_SinglePlot));

            for(int i = 0; i < SpecialStrings.Length; i++) {
                string s = SpecialStrings[i];
                var p = Curve(s, SpecialStrings[(i + 1) % SpecialStrings.Length], SpecialStrings[(i + 2) % SpecialStrings.Length], s, "curve " + s);
                Save(p.ToPGFplot(), dir, $"single{i}");
            }

            var all = Curve("Time [s]", "x1", "x2", SpecialStrings);
            var lc = all.ToPGFplot();
            Assert.IsTrue(lc.Macros.ContainsKey(@"\bpltxa") && lc.Macros.ContainsKey(@"\bpltxb"), "expecting disambiguated macro names for 'x1', 'x2'");
            Assert.AreEqual("Time [s]", lc.Macros[@"\bpltTimeS"]);
            Assert.IsTrue(lc.Macros.Keys.Any(k => k.StartsWith(@"\bpltstring")), "expecting generic macro for strings without letters");
            Assert.AreEqual(lc.Macros.Count, lc.Macros.Values.Distinct().Count(), "identical strings must share one macro");
            Assert.IsTrue(lc.MacroDefinitions().Contains("{$u_h^2$}"), "math must be passed through");
            Assert.IsTrue(lc.MacroDefinitions().Contains(@"{a\_b}"), "text must be escaped");

            var lcGnuplot = all.PlotLatex();
            CollectionAssert.AreEqual(lcGnuplot.Macros.ToArray(), lc.Macros.ToArray(), "both backends must define the same macros");
            Save(lc, dir, "all");

            // repeated strings
            var rep = Curve("same", "same", "same", "same", "same").ToPGFplot();
            Assert.AreEqual(1, rep.Macros.Count);
            Save(rep, dir, "repeated");
        }

        /// <summary>
        /// Macro overrides before `\input` and programmatic changes of <see cref="LatexContainer.Macros"/>.
        /// </summary>
        [Test]
        public static void MacroOverride() {
            string dir = PrepareOutDir(nameof(MacroOverride));
            var lc = Curve("Time [s]", "u_h", "Title", "curve_1").ToPGFplot();
            lc.Macros[@"\bpltTitle"] = "Edited title";
            lc.SaveTo(Path.Combine(dir, "fig.tex"));
            StringAssert.Contains(@"\providecommand{\bpltTitle}{Edited title}", File.ReadAllText(Path.Combine(dir, "fig.tex")));

            if(!CompileLatex)
                Assert.Ignore("LaTeX compilation is disabled (environment variable LATEXTESTS_COMPILE is not set).");
            lc.WriteMinimalCompileableExample(Path.Combine(dir, "main.tex"), "fig.tex");
            string main = File.ReadAllText(Path.Combine(dir, "main.tex"));
            File.WriteAllText(Path.Combine(dir, "override.tex"), main
                .Replace(@"\begin{document}", "\\newcommand{\\bpltTimeS}{OVERRIDDENTEXT}\n\\begin{document}")
                .Replace(@"\end{document}", "\\typeout{MACROTEXT=[\\bpltTimeS]}\n\\end{document}"));
            var psi = new System.Diagnostics.ProcessStartInfo("pdflatex", "-interaction=nonstopmode -halt-on-error override.tex") {
                WorkingDirectory = dir,
                RedirectStandardOutput = true,
                RedirectStandardInput = true,
                UseShellExecute = false
            };
            using(var proc = System.Diagnostics.Process.Start(psi)) {
                proc.StandardInput.Close();
                string stdout = proc.StandardOutput.ReadToEnd();
                proc.WaitForExit();
                Assert.AreEqual(0, proc.ExitCode, "pdflatex failed:\n" + stdout);
            }
            StringAssert.Contains("MACROTEXT=[OVERRIDDENTEXT]", File.ReadAllText(Path.Combine(dir, "override.log")));
        }

        /// <summary>
        /// Array and list multi-plots; placement with empty cells, shared macros.
        /// </summary>
        [Test]
        public static void MultiPlot_Layout() {
            string dir = PrepareOutDir(nameof(MultiPlot_Layout));

            var plots = new Plot2Ddata[2, 2];
            plots[0, 0] = Curve("Time [s]", "u_h / %", "Title #1", "a_b", "$u^2$");
            plots[0, 1] = Curve("Time [s]", "", "", "x1");
            plots[1, 1] = Curve(@"back\slash & {x}", "Größe", null, "x2");
            var lc = plots.ToPGFplot(20, 16);
            string tex = Save(lc, dir, "multi");
            Assert.AreEqual(1, lc.Macros.Values.Count(v => v == "Time [s]"));
            Assert.AreEqual(3, Count(tex, @"\begin{axis}"));

            var at = Regex.Matches(tex, @"at=\{\(([0-9.]+)cm,([0-9.]+)cm\)\}")
                .Select(m => (x: double.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture), y: double.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture))).ToArray();
            Assert.IsTrue(at[0].x < 10 && at[0].y >= 8, "plot (0,0) must be upper left");
            Assert.IsTrue(at[1].x >= 10 && at[1].y >= 8, "plot (0,1) must be upper right");
            Assert.IsTrue(at[2].x >= 10 && at[2].y < 8, "plot (1,1) must be lower right, (1,0) is empty");

            var list = new List<Plot2Ddata> { plots[0, 0], plots[0, 1], plots[1, 1] };
            var lc2 = list.ToPGFplot(new int[,] { { 0, 1 }, { -1, 2 } }, 20, 16);
            Assert.AreEqual(tex, lc2.MacroDefinitions() + lc2.LatexCode, "array and list layout must be equivalent");
            Save(list.ToPGFplot(), dir, "column");

            Assert.Throws<ArgumentException>(() => list.ToPGFplot(new int[,] { { 0, 1 } }), "a plot which is not in the layout must not be dropped silently");
            Assert.Throws<ArgumentException>(() => new Plot2Ddata[2, 2].ToPGFplot());
            Assert.Throws<ArgumentException>(() => new List<Plot2Ddata>().ToPGFplot());
        }

        /// <summary>
        /// Data values and ordering (under a non-English culture), log axes, ranges, styles, legends, non-finite values; source data unchanged.
        /// </summary>
        [Test]
        public static void DataAxesStylesLegend() {
            string dir = PrepareOutDir(nameof(DataAxesStylesLegend));
            var culture = Thread.CurrentThread.CurrentCulture;
            try {
                Thread.CurrentThread.CurrentCulture = new CultureInfo("de-DE");

                double[] x = { 3.5, 1.0 / 3.0, 2.25, 1e-7 };
                double[] y = { -1.5, double.NaN, Math.PI, 1e12 };
                var p = new Plot2Ddata();
                p.AddDataGroup("first", x, y, new PlotFormat(lineColor: LineColors.Blue, dashType: DashTypes.Dashed, lineWidth: 2.5, Style: Styles.LinesPoints, pointType: PointTypes.OpenBox, pointSize: 1.5));
                p.AddDataGroup("second", new double[] { 1, 2 }, new double[] { 0.5, 0.25 }, new PlotFormat(lineColor: LineColors.Orange, Style: Styles.Points, pointType: PointTypes.UpperTriangle));
                p.XrangeMin = 0.5;
                p.XrangeMax = 3.5;
                p.YrangeMin = -2.5;
                p.YrangeMax = 4;
                p.LegendAlignment = new[] { "o", "r", "t" };
                p.LegendBox = true;
                var groups = p.dataGroups.ToArray();
                var fmt = (PlotFormat)p.dataGroups[0].Format.Clone();

                string tex = Save(p.ToPGFplot(), dir, "linear");
                var t = Tables(tex);
                Assert.AreEqual(2, t.Count);
                CollectionAssert.AreEqual(x, t[0].Select(v => v.x).ToArray());
                CollectionAssert.AreEqual(y, t[0].Select(v => v.y).ToArray());
                CollectionAssert.AreEqual(new[] { 0.5, 0.25 }, t[1].Select(v => v.y).ToArray());
                foreach(string expected in new[] { "color=bpltBlue, dashed, line width=1.25pt, mark=square, mark size=3pt", "color=bpltOrange", "only marks, mark=triangle*", "rotate=180",
                    "xmin=0.5,", "xmax=3.5", "ymin=-2.5,", "ymax=4", "unbounded coords=jump", "anchor=north west", "draw=black", @"\addlegendentry{\bpltfirst{}}" })
                    StringAssert.Contains(expected, tex);
                Assert.Less(tex.IndexOf(@"\bpltfirst{}}", StringComparison.Ordinal), tex.LastIndexOf(@"\bpltsecond{}}", StringComparison.Ordinal));
                StringAssert.DoesNotContain("mode=log", tex);
                Assert.AreEqual(tex, p.ToPGFplot().MacroDefinitions() + p.ToPGFplot().LatexCode, "output must be deterministic");

                CollectionAssert.AreEqual(groups, p.dataGroups);
                Assert.AreSame(x.GetType(), p.dataGroups[0].Abscissas.GetType());
                CollectionAssert.AreEqual(x, p.dataGroups[0].Abscissas);
                CollectionAssert.AreEqual(y, p.dataGroups[0].Values);
                Assert.AreEqual(fmt, p.dataGroups[0].Format);

                // logarithmic axes, legend variants, legend off
                var lg = new Plot2Ddata();
                for(int i = 0; i < 5; i++)
                    lg.AddDataGroup("curve" + (char)('A' + i), new double[] { 1, 2, 4, 8 }, new double[] { 1e-1 / (i + 1), 1e-3, 1e-5, 1e-20 });
                lg.LogX = true;
                lg.LogBaseX = 2;
                lg.LogY = true;
                lg.XrangeMin = 1;
                lg.XrangeMax = 16;
                lg.LegendPosition = new double[] { 16, 1e-1 };
                lg.Legend_maxrows = 2;
                lg.LegendSwap = false;
                string log = Save(lg.ToPGFplot(), dir, "loglog");
                foreach(string expected in new[] { "xmode=log", "log basis x=2", "ymode=log", "log basis y=10", "xmin=1,", "xmax=16", "legend columns=3", "transpose legend", "legend plot pos=right", "anchor=north east" })
                    StringAssert.Contains(expected, log);
                lg.ShowLegend = false;
                StringAssert.DoesNotContain("legend", Save(lg.ToPGFplot(), dir, "nolegend"));
                lg.ShowLegend = true;
                lg.LegendPosition = null;
                lg.Legend_maxrows = null;
                lg.LegendHorizontal = true;
                foreach(var al in new[] { new[] { "o", "c", "b" }, new[] { "o", "c", "t" }, new[] { "o", "l", "c" }, new[] { "i", "c", "c" }, new[] { "i", "l", "b" } }) {
                    lg.LegendAlignment = al;
                    StringAssert.Contains("legend columns=5", Save(lg.ToPGFplot(14, 12), dir, "legend_" + string.Concat(al)));
                }

                // all styles, all point and dash types, margins, fonts, empty and unnamed series
                var st = new Plot2Ddata();
                foreach(Styles s in new[] { Styles.Lines, Styles.Points, Styles.LinesPoints, Styles.Dots, Styles.Impulses, Styles.Steps, Styles.Boxes })
                    st.AddDataGroup(s.ToString(), new double[] { 1, 2, 3 }, new double[] { 1, (int)s, 3 }, new PlotFormat(Style: s));
                foreach(PointTypes pt in Enum.GetValues(typeof(PointTypes)))
                    st.AddDataGroup(null, new double[] { 1.5 }, new double[] { (int)pt }, new PlotFormat(Style: Styles.Points, pointType: pt));
                foreach(DashTypes d in Enum.GetValues(typeof(DashTypes)))
                    st.AddDataGroup("", new double[] { 1, 3 }, new double[] { (int)d, (int)d }, new PlotFormat(dashType: d));
                st.AddDataGroup(new Plot2Ddata.XYvalues("empty"));
                st.lmargin = 10;
                st.bmargin = 5;
                st.TitleFont = 20;
                st.LabelTitleFont = 14;
                st.Title = "styles";
                st.Xlabel = "x";
                string all = Save(st.ToPGFplot(16, 14), dir, "styles");
                foreach(string expected in new[] { "ycomb", "const plot mark left", "ybar", "bar width=1", "dashdotdotted", "diamond*", "at={(1.9cm,2.1cm)}" })
                    StringAssert.Contains(expected, all);
                Assert.AreEqual(8, Count(all, @"\addlegendentry"), "series without name must not show up in the legend");

                // non-finite only, far-off dummy points (see AddDummyPlotsForLegend) with explicit ranges
                var nf = new Plot2Ddata();
                nf.AddDataGroup("nothing", new double[] { 1, 2 }, new double[] { double.NaN, double.PositiveInfinity });
                Save(nf.ToPGFplot(), dir, "nonfinite");
                var dummy = Curve("x", "y", null, "a");
                dummy.AddDataGroup("dummy", new double[] { 1e55 }, new double[] { 1e56 });
                dummy.XrangeMin = 0;
                dummy.XrangeMax = 5;
                dummy.YrangeMin = 0;
                dummy.YrangeMax = 6;
                StringAssert.Contains("1E+55 1E+56 nan nan", Save(dummy.ToPGFplot(), dir, "dummy"));

                // far outside of the range, for all styles and for logarithmic axes: data must be kept
                foreach(Styles s in new[] { Styles.Lines, Styles.LinesPoints, Styles.Points, Styles.Impulses, Styles.Steps, Styles.Boxes }) {
                    var far = new Plot2Ddata();
                    far.AddDataGroup("far", new double[] { 0, 1, 2, 3, 4 }, new double[] { 1, 1e12, 2, double.NaN, -1e12 }, new PlotFormat(Style: s));
                    far.YrangeMin = 0;
                    far.YrangeMax = 3;
                    string f = Save(far.ToPGFplot(), dir, "far" + s);
                    StringAssert.Contains("table[x=drawx, y=drawy]", f);
                    foreach(string row in new[] { "\n0 1 0 1\n", "\n1 1000000000000 ", "\n3 nan 3 nan\n", "\n4 -1000000000000 " })
                        StringAssert.Contains(row, f);
                    if(s == Styles.Lines) // the segments are clipped at the border of the window
                        StringAssert.IsMatch(@"\nnan nan 1\.1[0-9]*E-11 12\n1 1000000000000 nan nan\n", f); // crosses y = 12 at x = 11e-12
                }
                var farLog = Curve("x", "y", null, "a");
                farLog.LogY = true;
                farLog.YrangeMin = 1;
                farLog.YrangeMax = 10;
                farLog.dataGroups[0].Values[1] = 1e200;
                Save(farLog.ToPGFplot(), dir, "farlog");
            } finally {
                Thread.CurrentThread.CurrentCulture = culture;
            }
        }

        /// <summary>
        /// Secondary x- and y-axes, their ranges, log settings, labels, tick visibility.
        /// </summary>
        [Test]
        public static void SecondaryAxes() {
            string dir = PrepareOutDir(nameof(SecondaryAxes));

            var p = Curve("x", "y", "two y-axes", "left");
            var r = p.AddDataGroup("right", new double[] { 1, 2, 3 }, new double[] { 10, 100, 1000 });
            r.UseY2 = true;
            p.AddDataGroup("left again", new double[] { 1, 2 }, new double[] { 3, 4 });
            p.Y2label = "second";
            p.ShowY2tics = true;
            p.LogY2 = true;
            p.Y2rangeMin = 1;
            p.Y2rangeMax = 1e4;
            string tex = Save(p.ToPGFplot(), dir, "y2");
            foreach(string expected in new[] { "axis y line*=right", @"ylabel={\bpltsecond{}}", "ymin=1,", "ymax=10000", "ytick pos=left", "yticklabel pos=right" })
                StringAssert.Contains(expected, tex);
            var t = Tables(tex);
            CollectionAssert.AreEqual(new[] { 4, 3, 2 }, t.Select(a => a.Length).ToArray(), "order of the series must be preserved");
            Assert.AreEqual(3, Count(tex, @"\addlegendentry"));

            var q = Curve("x", "y", "both", "a");
            var s = q.AddDataGroup("b", new double[] { 100, 200 }, new double[] { 1, 2 });
            s.UseX2 = true;
            s.UseY2 = true;
            q.X2label = "x two";
            q.ShowX2tics = true;
            q.ShowY2tics = false;
            q.ShowY2ticMarks = false;
            q.X2rangeMin = 0;
            q.X2rangeMax = 300;
            string tex2 = Save(q.ToPGFplot(), dir, "x2y2");
            foreach(string expected in new[] { "axis x line*=top", "xmin=0,", "xmax=300", "yticklabels={}", "ytick style={draw=none}" })
                StringAssert.Contains(expected, tex2);

            // only secondary axes in use
            var o = Curve("x", "y", null, "a");
            o.SwapYaxes();
            o.SwapXaxes();
            Save(o.ToPGFplot(), dir, "swapped");
        }

        /// <summary>
        /// Axis labels, tick labels and tick marks can be hidden independently; both backends.
        /// </summary>
        [Test]
        public static void HiddenLabelsTicksAndMarks() {
            string dir = PrepareOutDir(nameof(HiddenLabelsTicksAndMarks));

            string Gnuplot(Plot2Ddata p) => p.ToGnuplot().GetAllCommandsString();
            string Pgf(Plot2Ddata p, string name) => Save(p.ToPGFplot(), dir, name);

            var p0 = Curve("xl", "yl", null, "a");
            string g0 = Gnuplot(p0);
            string t0 = Pgf(p0, "default");
            foreach(string absent in new[] { "scale 0", "size ratio", "set format" })
                StringAssert.DoesNotContain(absent, g0);
            StringAssert.DoesNotContain("ticklabels", t0);
            StringAssert.DoesNotContain("draw=none}", t0.Replace("draw=none, fill=none", ""));

            var labels = Curve(null, null, null, "a");
            StringAssert.Contains("unset xlabel", Gnuplot(labels));
            StringAssert.DoesNotContain("xlabel=", Pgf(labels, "nolabels"));

            var numbers = Curve("xl", "yl", null, "a");
            numbers.ShowXtics = false;
            numbers.ShowYtics = false;
            StringAssert.Contains("set xtics format \" \"", Gnuplot(numbers));
            StringAssert.DoesNotContain("scale 0", Gnuplot(numbers));
            string tn = Pgf(numbers, "nonumbers");
            StringAssert.Contains("xticklabels={}", tn);
            StringAssert.Contains("yticklabels={}", tn);
            StringAssert.DoesNotContain("tick style", tn);

            var marks = Curve("xl", "yl", null, "a");
            marks.ShowXticMarks = false;
            marks.ShowYticMarks = false;
            string gm = Gnuplot(marks);
            StringAssert.Contains("set xtics scale 0,0", gm);
            StringAssert.Contains("set ytics scale 0,0", gm);
            StringAssert.DoesNotContain("set xtics format \" \"", gm);
            string tm = Pgf(marks, "nomarks");
            StringAssert.Contains("xtick style={draw=none}", tm);
            StringAssert.DoesNotContain("ticklabels", tm);

            // gnuplot settings are persistent; a subsequent subplot must be reset
            var hidden = Curve(null, null, null, "a");
            hidden.ShowXtics = false;
            hidden.ShowXticMarks = false;
            string multi = new Plot2Ddata[,] { { hidden, p0 } }.ToGnuplot().GetAllCommandsString();
            StringAssert.Contains("set xtics scale default", multi);
            StringAssert.Contains("set format x \"% h\"", multi);

            p0.PlotLatex();
            new Plot2Ddata[,] { { hidden, marks, numbers, p0 } }.PlotLatex();
        }

        /// <summary>
        /// <see cref="Plot2Ddata.EqualAxisScale"/>: equal physical unit lengths in both backends, also for non-square output and subplots.
        /// </summary>
        [Test]
        public static void EqualAxisScale() {
            string dir = PrepareOutDir(nameof(EqualAxisScale));

            Plot2Ddata Shape(bool explicitRange) {
                var p = new Plot2Ddata();
                p.AddDataGroup("shape", new double[] { 0, 4, 4, 0, 0 }, new double[] { 0, 0, 1, 1, 0 });
                p.EqualAxisScale = true;
                if(explicitRange) {
                    p.XrangeMin = -1;
                    p.XrangeMax = 5;
                    p.YrangeMin = -1;
                    p.YrangeMax = 3;
                }
                return p;
            }
            var other = Curve("x", "y", "t", "a");
            Assert.IsFalse(other.EqualAxisScale);

            // PGFPlots: measure the unit lengths, as seen by LaTeX
            int iCase = 0;
            foreach(bool explicitRange in new[] { false, true }) {
                foreach(var (w, h, multi) in new[] { (20.0, 6.0, false), (6.0, 14.0, false), (20.0, 8.0, true) }) {
                    var p = Shape(explicitRange);
                    var lc = multi ? new Plot2Ddata[,] { { other, p } }.ToPGFplot(w, h) : p.ToPGFplot(w, h);
                    string tex = lc.LatexCode;
                    double width = Numbers(tex, "width").Last(), height = Numbers(tex, "height").Last();
                    double xmin = Numbers(tex, "xmin").Last(), xmax = Numbers(tex, "xmax").Last();
                    double ymin = Numbers(tex, "ymin").Last(), ymax = Numbers(tex, "ymax").Last();
                    Assert.AreEqual(width / (xmax - xmin), height / (ymax - ymin), 1e-6);

                    string name = "equal" + (iCase++);
                    int end = lc.LatexCode.LastIndexOf(@"\end{axis}", StringComparison.Ordinal);
                    lc.LatexCode = lc.LatexCode.Insert(end,
                        "\\pgfplotsextra{\\pgfpointdiff{\\pgfplotspointaxisxy{0}{0}}{\\pgfplotspointaxisxy{1}{1}}\\pgfgetlastxy{\\ux}{\\uy}\\typeout{UNITS:\\ux:\\uy:}}\n");
                    Save(lc, dir, name);
                    if(CompileLatex) {
                        var m = Regex.Match(File.ReadAllText(Path.Combine(dir, name + "_main.log")), @"UNITS:([0-9.]+)pt:([0-9.]+)pt:");
                        Assert.IsTrue(m.Success);
                        double ux = double.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture);
                        double uy = double.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture);
                        Assert.AreEqual(ux, uy, 0.005 * ux, "x and y unit length differ");
                    }
                }
            }
            StringAssert.DoesNotContain("xmin", other.ToPGFplot().LatexCode, "default must remain unchanged");

            // gnuplot: query the unit lengths after plotting
            foreach(bool multi in new[] { false, true }) {
                string result = Path.Combine(dir, $"gnuplot{(multi ? "multi" : "single")}.txt").Replace('\\', '/');
                using(var gp = new Gnuplot()) {
                    if(multi) {
                        gp.SetMultiplot(1, 2);
                        gp.SetSubPlot(0, 0);
                        other.ToGnuplot(gp);
                        gp.SetSubPlot(0, 1);
                    }
                    Shape(true).ToGnuplot(gp);
                    gp.Cmd($"set print '{result}'");
                    gp.Cmd("print (GPVAL_TERM_XMAX - GPVAL_TERM_XMIN)/(GPVAL_X_MAX - GPVAL_X_MIN)/GPVAL_TERM_SCALE, (GPVAL_TERM_YMAX - GPVAL_TERM_YMIN)/(GPVAL_Y_MAX - GPVAL_Y_MIN)/GPVAL_TERM_SCALE");
                    gp.Cmd("set print");
                    gp.SaveToPNG(Path.Combine(dir, $"gnuplot{(multi ? "multi" : "single")}.png"), 1600, 500);
                }
                var u = File.ReadAllText(result).Split(new[] { ' ', '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries)
                    .Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                Assert.AreEqual(u[0], u[1], 0.01 * u[0], "gnuplot: x and y unit length differ");
            }
            StringAssert.Contains("set size ratio -1", Shape(false).ToGnuplot().GetAllCommandsString());
            string two = new Plot2Ddata[,] { { Shape(false), other } }.ToGnuplot().GetAllCommandsString();
            StringAssert.Contains("set size noratio", two);
            Shape(false).SaveLaTeX(Path.Combine(dir, "gnuplot.tex"));

            // incompatible combinations
            var incompatible = new Action<Plot2Ddata>[] {
                p => p.LogX = true,
                p => p.LogY = true,
                p => p.LogY2 = true,
                p => p.ShowY2tics = true,
                p => p.X2label = "x2",
                p => p.dataGroups[0].UseY2 = true,
                p => p.dataGroups[0].UseX2 = true,
            };
            foreach(var change in incompatible) {
                var p = Shape(false);
                change(p);
                StringAssert.Contains("EqualAxisScale", Assert.Throws<NotSupportedException>(() => p.ToPGFplot()).Message);
                StringAssert.Contains("EqualAxisScale", Assert.Throws<NotSupportedException>(() => p.ToGnuplot()).Message);
            }
        }

        /// <summary>
        /// Backend selection of `PlotLatex`/`SaveLaTeX`, nested directories, failing compilation.
        /// </summary>
        [Test]
        public static void BackendSelectionAndSaving() {
            string dir = PrepareOutDir(nameof(BackendSelectionAndSaving));
            var p = Curve("x", "y", "t", "c");
            var arr = new Plot2Ddata[,] { { p, p } };
            var list = new[] { p, p };
            var layout = new int[,] { { 0, 1 } };

            foreach(var lc in new[] {
                p.PlotLatex(backend: LatexBackend.PGFPlots),
                arr.PlotLatex(backend: LatexBackend.PGFPlots),
                list.PlotLatex(layout, backend: LatexBackend.PGFPlots),
                p.SaveLaTeX(Path.Combine(dir, "a", "b", "single.tex"), backend: LatexBackend.PGFPlots),
                arr.SaveLaTeX(Path.Combine(dir, "a", "b", "array.tex"), backend: LatexBackend.PGFPlots),
                list.SaveLaTeX(Path.Combine(dir, "a", "b", "list.tex"), layout, backend: LatexBackend.PGFPlots),
            }) {
                Assert.AreEqual(LatexBackend.PGFPlots, lc.Backend);
                Assert.IsNull(lc.GnuplotScript);
                Assert.IsNull(lc.GraphicsData);
            }
            CollectionAssert.AreEquivalent(new[] { "single.tex", "array.tex", "list.tex" },
                Directory.GetFiles(Path.Combine(dir, "a", "b")).Select(Path.GetFileName).ToArray(), "no other files must be written");
            foreach(string expected in new[] { @"\usepackage{pgfplots}", "plotmarks", "compat=" })
                StringAssert.Contains(expected, File.ReadAllText(Path.Combine(dir, "a", "b", "single.tex")));

            // default is still gnuplot, also for positional calls
            foreach(var lc in new[] {
                p.PlotLatex(), p.PlotLatex(" pdf ", 10, 8), arr.PlotLatex(), list.PlotLatex(), list.PlotLatex(layout, " pdf ", 14, 10),
                p.SaveLaTeX(Path.Combine(dir, "gp", "single.tex")), arr.SaveLaTeX(Path.Combine(dir, "gp", "array.tex")), list.SaveLaTeX(Path.Combine(dir, "gp", "list.tex"), layout),
            }) {
                Assert.AreEqual(LatexBackend.Gnuplot, lc.Backend);
                Assert.IsNotNull(lc.GnuplotScript);
            }

            Assert.Throws<ArgumentException>(() => p.PlotLatex(" eps ", backend: LatexBackend.PGFPlots), "gnuplot options must not be ignored silently");
            Assert.Throws<ArgumentOutOfRangeException>(() => p.PlotLatex(backend: (LatexBackend)7));

            var bad = p.ToPGFplot();
            string main = Path.Combine(dir, "example", "c", "main.tex");
            Save(bad, Path.Combine(dir, "example", "c"), "fig");
            bad.LatexCode += "\n\\undefinedcommandxyz\n";
            if(CompileLatex)
                Assert.Throws<IOException>(() => bad.WriteMinimalCompileableExample(main));
        }

        /// <summary>
        /// Invalid input and unsupported settings are reported.
        /// </summary>
        [Test]
        public static void InvalidInput() {
            var invalid = new Action<Plot2Ddata>[] {
                p => p.dataGroups = new Plot2Ddata.XYvalues[0],
                p => p.dataGroups = null,
                p => p.dataGroups[0] = null,
                p => p.dataGroups[0].Values = null,
                p => p.dataGroups[0].Values = new double[] { 1 },
                p => { p.LogY = true; p.dataGroups[0].Values[1] = 0; },
                p => { p.LogX = true; p.dataGroups[0].Abscissas[1] = -1; },
                p => { p.LogX = true; p.LogBaseX = 1; },
                p => p.XrangeMin = 1,
                p => { p.YrangeMin = 2; p.YrangeMax = 1; },
                p => { p.YrangeMin = 0; p.YrangeMax = double.NaN; },
                p => { p.LogY = true; p.YrangeMin = 0; p.YrangeMax = 1; },
                p => p.dataGroups[0].Format.Style = Styles.Errorbars,
                p => p.dataGroups[0].Format.Style = Styles.Boxerrorbars,
                p => { p.LogX = true; p.dataGroups[0].Format.Style = Styles.Boxes; },
                p => p.dataGroups[0].Format.DashType = (DashTypes)42,
                p => p.dataGroups[0].Format.PointType = (PointTypes)42,
                p => p.dataGroups[0].Format.LineColor = (LineColors)42,
                p => p.dataGroups[0].Format.LineWidth = -1,
                p => p.LegendAlignment = new[] { "x", "r", "t" },
                p => p.LegendPosition = new double[] { 1 },
                p => p.Legend_maxrows = 0,
                p => p.LegendFont = -1,
                p => p.lmargin = double.NaN,
                p => p.lmargin = 1000,
            };
            for(int i = 0; i < invalid.Length; i++) {
                var p = Curve("x", "y", "t", "c");
                invalid[i](p);
                var e = Assert.Catch(() => p.ToPGFplot(), "case " + i);
                Assert.IsTrue(e is ArgumentException || e is NotSupportedException, $"case {i}: {e}");
                Assert.IsNotEmpty(e.Message);
            }
            Assert.Throws<ArgumentException>(() => Curve("x", "y", "t", "c").ToPGFplot(0, 1));

            // stored objects with raw gnuplot commands must not be loaded silently
            string json = Curve("x", "y", "t", "c").Serialize();
            Assert.IsFalse(json.Contains("GnuplotCommandsB4Plotting"));
            var back = Plot2Ddata.Deserialize(json);
            Assert.AreEqual("x", back.Xlabel);
            int brace = json.IndexOf('{') + 1;
            int afterType = json.IndexOf("\"dataGroups\"", StringComparison.Ordinal);
            Assert.Greater(afterType, brace);
            string legacy = json.Insert(afterType, "\"GnuplotCommandsB4Plotting\": [ \"set size ratio -1\" ], ");
            var ex = Assert.Catch(() => Plot2Ddata.Deserialize(legacy));
            StringAssert.Contains("set size ratio -1", ex.ToString());
            Plot2Ddata.Deserialize(json.Insert(afterType, "\"GnuplotCommandsB4Plotting\": null, "));
        }
    }
}
