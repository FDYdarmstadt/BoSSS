using ilPSP;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;

namespace BoSSS.Solution.Gnuplot {

    /// <summary>
    /// Selects how the LaTeX output of a <see cref="Plot2Ddata"/> is generated.
    /// </summary>
    public enum LatexBackend {

        /// <summary>
        /// gnuplot, terminal `cairolatex` (default): a `.tex`-file with the texts and a `.pdf`/`.eps`-file with the graphics
        /// </summary>
        Gnuplot = 0,

        /// <summary>
        /// Editable TikZ/PGFPlots source code, generated without gnuplot, see <see cref="GnuplotExtensions.ToPGFplot(Plot2Ddata, double, double)"/>
        /// </summary>
        PGFPlots = 1
    }

    /// <summary>
    /// Memory-image of the LaTeX output of a plot; either from gnuplot (internally, the gnuplot terminal `cairolatex` is used)
    /// or PGFPlots source code (<see cref="Backend"/>);
    /// created by `PlotLatex(...)` or `ToPGFplot(...)`, see <see cref="GnuplotExtensions"/>.
    /// </summary>
    /// <remarks>
    /// All user-defined strings (labels, titles, curve names) are not written directly into the LaTeX code, 
    /// but are represented by macros (see <see cref="Macros"/>), e.g. the label `Time [s]` is represented by `\bpltTimeS`.
    /// The generated `.tex`-file starts with a `\providecommand` for each macro, 
    /// so a user can override any text by `\newcommand{\bpltTimeS}{Zeit}` before the `\input` of the generated file.
    /// </remarks>
    [Serializable]
    public class LatexContainer {

        /// <summary>
        /// The backend which created this object; for <see cref="LatexBackend.PGFPlots"/>, only <see cref="LatexCode"/> and <see cref="Macros"/> are used.
        /// </summary>
        public LatexBackend Backend = LatexBackend.Gnuplot;

        /// <summary>
        /// Content of data files used in <see cref="GnuplotScript"/>.
        /// </summary>
        public string[] DataFiles;

        /// <summary>
        /// Names of <see cref="DataFiles"/>.
        /// </summary>
        public string[] DataFileNames;

        /// <summary>
        /// The gnuplot source code.
        /// </summary>
        public string GnuplotScript;

        /// <summary>
        /// LaTeX-code which is read via the '\input'
        /// </summary>
        public string LatexCode;

        /// <summary>
        /// The content of the pdf or eps file.
        /// </summary>
        public byte[] GraphicsData;

        /// <summary>
        /// The filename of the pdf or eps file.
        /// </summary>
        public string GraphicsFilename;

        /// <summary>
        /// LaTeX macros (key: name of the macro including the leading backslash, e.g. `\bpltTimeS`) 
        /// which represent the user-defined strings (value: original text, e.g. `Time [s]`).
        /// The original text is escaped when written to the `.tex`-file (<see cref="SaveTo(string)"/>),
        /// unless it contains a `$` (then it is considered to be LaTeX/math code).
        /// The values can be modified before saving.
        /// </summary>
        public Dictionary<string, string> Macros = new Dictionary<string, string>();

        /// <summary>
        /// The `\providecommand` definitions for <see cref="Macros"/>.
        /// </summary>
        public string MacroDefinitions() {
            var sb = new StringBuilder();
            foreach(var kv in Macros) {
                sb.AppendLine("\\providecommand{" + kv.Key + "}{" + LatexStringRegistry.EscapeForLatex(kv.Value) + "}");
            }
            return sb.ToString();
        }

        /// <summary>
        /// Saves the LaTeX-code and graphics data (<see cref="GraphicsData"/>) to a specific
        /// file/directory; the directory is created if it does not exist.
        /// </summary>
        /// <param name="TexInputFilePath">
        /// Name and path of LaTeX-file, which can be imported into a main file via the 
        /// `\input{...}`-command in LaTeX, e.g. `C:\Users\someone\grafik.tex`.
        /// Besides this file, 
        /// the gnuplot script (`.gp`), the data files (`_data_&lt;i>.csv`) and the graphics (`.pdf` or `.eps`) are written to the same directory.
        /// For <see cref="LatexBackend.PGFPlots"/>, only this file is written (the data is contained in it).
        /// </param>
        public void SaveTo(string TexInputFilePath) {
            if(!TexInputFilePath.EndsWith(".tex"))
                throw new ArgumentException("Expecting name to end with '.tex'.");

            string OutDir = Path.GetDirectoryName(Path.GetFullPath(TexInputFilePath));
            Directory.CreateDirectory(OutDir);
            if(Backend == LatexBackend.PGFPlots) {
                File.WriteAllText(TexInputFilePath, MacroDefinitions() + this.LatexCode);
                return;
            }
            string name = Path.GetFileNameWithoutExtension(TexInputFilePath);
            string tempName = Path.GetFileNameWithoutExtension(this.GraphicsFilename);
            string graphicsExt = Path.GetExtension(this.GraphicsFilename);

            string gpCode = this.GnuplotScript;
            for(int i = 0; i < this.DataFiles.Length; i++) {
                string csvTempName = this.DataFileNames[i];
                Debug.Assert(csvTempName.Contains(tempName));

                string csvName = name + "_data_" + i + ".csv";
                gpCode = gpCode.Replace(csvTempName, csvName);

                File.WriteAllText(Path.Combine(OutDir, csvName), this.DataFiles[i]);
            }
            gpCode = gpCode.Replace(tempName + ".tex", name + ".tex");

            File.WriteAllText(Path.Combine(OutDir, name + ".gp"), gpCode);

            File.WriteAllText(TexInputFilePath, MacroDefinitions() + this.LatexCode.Replace(tempName, name));
            File.WriteAllBytes(Path.Combine(OutDir, name + graphicsExt), this.GraphicsData);

        }

        /// <summary>
        /// `True`, if the graphics data <see cref="GraphicsData"/> represents a pdf-file, `false` if it represents an eps-file.
        /// </summary>
        public bool PdfLatex {
            get {
                return Backend == LatexBackend.PGFPlots || this.GraphicsFilename.ToLowerInvariant().EndsWith(".pdf");
            }
        }


        /// <summary>
        /// Writes a minimal LaTeX main file, which includes the graphics, and (optionally) compiles it.
        /// </summary>
        /// <param name="MinimalExampleFilePath">
        /// Path and filename of the LaTeX-main file, e.g. `c:\temp\miniex.tex`.
        /// </param>
        /// <param name="GraphicsFile">
        /// Name of the LaTeX file with the figure (written by <see cref="SaveTo(string)"/> into the same directory as the main file), e.g. `figure.tex`. 
        /// </param>
        /// <param name="PerformLatexCompilation">
        /// If true, the `latex` or `pdflatex` compiler will be called; 
        /// if the compilation fails, an exception is thrown.
        /// </param>
        public void WriteMinimalCompileableExample(string MinimalExampleFilePath, string GraphicsFile = null, bool PerformLatexCompilation = true) {
            string outDir = Path.GetDirectoryName(Path.GetFullPath(MinimalExampleFilePath));
            Directory.CreateDirectory(outDir);
            string fileName = Path.GetFileNameWithoutExtension(MinimalExampleFilePath);
            if(GraphicsFile != null)
                GraphicsFile = Path.GetFileName(GraphicsFile);
            if(GraphicsFile.IsEmptyOrWhite())
                GraphicsFile = "latexfigure.tex";
            if(GraphicsFile.Equals(Path.GetFileName(MinimalExampleFilePath), StringComparison.OrdinalIgnoreCase))
                throw new ArgumentException("Name of the main file and of the graphics file must differ.");

            // save graphic
            //////////////////////////////////
            this.SaveTo(Path.Combine(outDir, GraphicsFile));

            // write minimal main LaTeX file
            //////////////////////////////////
            using(var stw = new StreamWriter(MinimalExampleFilePath)) {

                stw.WriteLine(@"\documentclass{article}");
                stw.WriteLine(@"\usepackage[T1]{fontenc}");

                if(Backend == LatexBackend.PGFPlots) {
                    stw.WriteLine(@"\usepackage{tikz}");
                    stw.WriteLine(@"\usepackage{pgfplots}");
                    stw.WriteLine(@"\usetikzlibrary{plotmarks}");
                    stw.WriteLine(@"\pgfplotsset{compat=" + PgfplotsWriter.Compat + "}");
                }

                if(!this.PdfLatex)
                    stw.WriteLine(@"\usepackage[dvips]{graphicx}");
                else
                    stw.WriteLine(@"\usepackage{graphicx}");
                if(!this.PdfLatex) {
                    stw.WriteLine(@"\usepackage{psfrag}");
                    stw.WriteLine(@"\usepackage{epsfig}");
                }
                stw.WriteLine(@"\usepackage{amsmath}");
                stw.WriteLine(@"\usepackage{amssymb}");
                stw.WriteLine(@"\usepackage{color}");

                stw.WriteLine(@"\begin{document}");
                stw.WriteLine(@"\pagenumbering{gobble}"); // surpress page number
                stw.WriteLine(@"\begin{figure}");
                stw.WriteLine(@"\begin{center}");
                stw.WriteLine("\\input{{{0}}}", GraphicsFile);
                stw.WriteLine(@"\end{center}");
                stw.WriteLine(@"\rule{0cm}{1.1cm}");
                stw.WriteLine(@"\caption{");
                stw.WriteLine(@"\LaTeX figure caption goes here.");
                stw.WriteLine(@"}");
                stw.WriteLine(@"\end{figure}");
                stw.WriteLine(@"\end{document}");

                stw.Flush();
            }

            if(PerformLatexCompilation) {
                string LatexExe = this.PdfLatex ? "pdflatex" : "latex", DvipsExe = "dvips";

                // compile LaTeX
                //////////////////////
                RunTool(outDir, LatexExe, "-interaction=nonstopmode -halt-on-error " + fileName + ".tex", fileName + ".compile.log");

                // use dvips
                ////////////////////////
                if(!this.PdfLatex) {
                    RunTool(outDir, DvipsExe, fileName + ".dvi", fileName + ".dvips.log");
                }
            }
        }

        /// <summary>
        /// Runs an external tool; throws an exception if it fails.
        /// The output of the tool is written to <paramref name="logFile"/> in <paramref name="workDir"/>.
        /// </summary>
        static void RunTool(string workDir, string exe, string args, string logFile) {
            if(Path.DirectorySeparatorChar == '\\' && !exe.EndsWith(".exe"))
                exe += ".exe";

            var psi = new ProcessStartInfo();
            psi.WorkingDirectory = workDir;
            psi.Arguments = args;
            psi.FileName = exe;
            psi.RedirectStandardOutput = true;
            psi.RedirectStandardError = true;
            psi.RedirectStandardInput = true;
            psi.UseShellExecute = false;

            var output = new StringBuilder();
            int exitCode;
            using(var p = new Process()) {
                p.StartInfo = psi;
                p.OutputDataReceived += (sender, e) => { if(e.Data != null) lock(output) output.AppendLine(e.Data); };
                p.ErrorDataReceived += (sender, e) => { if(e.Data != null) lock(output) output.AppendLine(e.Data); };
                try {
                    p.Start();
                } catch(Exception e) {
                    throw new IOException($"Unable to start '{exe}' (is it installed and in the PATH?): {e.Message}", e);
                }
                p.StandardInput.Close(); // so that LaTeX can never wait for user input
                p.BeginOutputReadLine();
                p.BeginErrorReadLine();
                p.WaitForExit();
                exitCode = p.ExitCode;
            }

            string log;
            lock(output) log = output.ToString();
            File.WriteAllText(Path.Combine(workDir, logFile), log);

            if(exitCode != 0) {
                string tail = string.Join(System.Environment.NewLine, log.Split('\n').Reverse().Take(30).Reverse());
                throw new IOException($"'{exe} {args}' exited with code {exitCode} (directory: {workDir}, log: {logFile}); last lines of output:{System.Environment.NewLine}{tail}");
            }
        }

    }
}
