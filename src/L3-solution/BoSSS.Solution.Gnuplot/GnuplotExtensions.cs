/* =======================================================================
Copyright 2017 Technische Universitaet Darmstadt, Fachgebiet fuer Stroemungsdynamik (chair of fluid dynamics)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/

using ilPSP;
using BoSSS.Platform;
using BoSSS.Solution.Gnuplot;
using System.Drawing;
using System.IO;
using System;
using System.Diagnostics;
using System.Linq;
using System.Collections.Generic;
//using Microsoft.AspNetCore.Html;

namespace BoSSS.Solution.Gnuplot {


    /// <summary>
    /// Spice up <see cref="Plot2Ddata"/>
    /// </summary>
    public static class GnuplotExtensions {
        
        
        /// <summary>
        /// Executes a pre-configured Gnuplot object and saves the 
        /// plot to a PNG file (`set terminal pngcairo`).
        /// </summary>
        /// <param name="gp">
        /// pre-configured Gnuplot; must already contain the data to plot.
        /// </param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        /// <param name="OutfileName">Path/filename for output PNG.</param>
        static public void SaveToPNG(this Gnuplot gp, string OutfileName, int xRes = 800, int yRes = 600) {

            if(xRes <= 0)
                throw new ArgumentOutOfRangeException();
            if(yRes <= 0)
                throw new ArgumentOutOfRangeException();

            // set terminal
            gp.Terminal = string.Format("pngcairo size {0},{1}", xRes, yRes);

            // set output file
            gp.OutputFile = OutfileName;

            // call gnuplot
            int exCode = gp.RunAndExit(); // run & close gnuplot
            if (exCode != 0) {
                throw new IOException("Gnuplot-internal error: exit code " + exCode);
            }

            // return image
            var fi = (new FileInfo(OutfileName));
            if (fi.Exists && fi.Length > 0) {
                
            } else {
                throw new IOException($"Gnuplot output file empty or non-existent.");
            }
        }
        
        /// <summary>
        /// Plot to a scalable vector graphics file (`set terminal svg`).
        /// </summary>
        /// <param name="gp"></param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        /// <param name="OutfileName">Path/filename for output SVG.</param>
        static public void SaveToSVG(this Gnuplot gp, string OutfileName, int xRes = 800, int yRes = 600) {
            if(xRes <= 0)
                throw new ArgumentOutOfRangeException();
            if(yRes <= 0)
                throw new ArgumentOutOfRangeException();


            // set terminal
            gp.Terminal = string.Format("svg enhanced background rgb 'white' size {0},{1}", xRes, yRes);

            // set output file
            gp.OutputFile = OutfileName;

            // call gnuplot
            int exCode = gp.RunAndExit(); // run & close gnuplot
            if (exCode != 0) {
                throw new IOException("Gnuplot-internal error: exit code " + exCode);
            }

            // return image
            var fi = (new FileInfo(OutfileName));
            if (fi.Exists && fi.Length > 0) {
            } else {
                throw new IOException($"Gnuplot output file empty or non-existent.");
            }
        }


        /// <summary>
        /// Plotting using Gnuplot with LaTeX output (gnuplot terminal `cairolatex`).
        /// </summary>
        /// <param name="xSize">Horizontal size in centimeters, ignored if <paramref name="xSize"/> or <paramref name="ySize"/> is negative.</param>
        /// <param name="ySize">Vertical size in centimeters.</param>
        /// <param name="Options">
        /// Options for gnuplot cairolatex terminal
        /// </param>
        /// <param name="plot"></param>
        /// <returns>
        /// A memory-image of the LaTeX output.
        /// </returns>
        static public LatexContainer PlotLatex(this Plot2Ddata plot,
            string Options = " pdf  ",
            double xSize = 14, double ySize = 10.5) {

            using(var gp = plot.ToGnuplot(null, true)) {
                return gp.PlotLatex(Options, xSize, ySize);
            }
        }

        /// <summary>
        /// Plotting using Gnuplot with LaTeX output (gnuplot terminal `cairolatex`).
        /// </summary>
        /// <param name="xSize">Horizontal size in centimeters, ignored if <paramref name="xSize"/> or <paramref name="ySize"/> is negative.</param>
        /// <param name="ySize">Vertical size in centimeters.</param>
        /// <param name="Options">
        /// Options for gnuplot cairolatex terminal
        /// </param>
        /// <param name="plots"></param>
        /// <returns>
        /// A memory-image of the LaTeX output.
        /// </returns>
        static public LatexContainer PlotLatex(this Plot2Ddata[,] plots,
            string Options = " pdf  ",
            double xSize = 14, double ySize = 10.5) {

            using(var gp = plots.ToGnuplot(null, true)) {
                return gp.PlotLatex(Options, xSize, ySize);
            }
        }

        /// <summary>
        /// Plotting using Gnuplot with LaTeX output (gnuplot terminal `cairolatex`).
        /// </summary>
        /// <param name="plots">a list of plots</param>
        /// <param name="layout">see <see cref="ToGnuplot(IEnumerable{Plot2Ddata}, int[,])"/></param>
        /// <param name="xSize">Horizontal size in centimeters, ignored if <paramref name="xSize"/> or <paramref name="ySize"/> is negative.</param>
        /// <param name="ySize">Vertical size in centimeters.</param>
        /// <param name="Options">
        /// Options for gnuplot cairolatex terminal
        /// </param>
        /// <returns>
        /// A memory-image of the LaTeX output.
        /// </returns>
        static public LatexContainer PlotLatex(this IEnumerable<Plot2Ddata> plots, int[,] layout = null,
            string Options = " pdf  ",
            double xSize = 14, double ySize = 10.5) {

            using(var gp = plots.ToGnuplot(layout, true)) {
                return gp.PlotLatex(Options, xSize, ySize);
            }
        }

        /// <summary>
        /// Plotting using Gnuplot with LaTeX output (gnuplot terminal `cairolatex`).
        /// </summary>
        /// <param name="xSize">Horizontal size in centimeters, ignored if <paramref name="xSize"/> or <paramref name="ySize"/> is negative.</param>
        /// <param name="ySize">Vertical size in centimeters.</param>
        /// <param name="Options">
        /// Options for gnuplot cairolatex terminal
        /// </param>
        /// <param name="gp"></param>
        /// <returns>
        /// A memory-image of the LaTeX output.
        /// </returns>
        /// <remarks>
        /// Labels, titles and curve names are only represented by LaTeX macros (<see cref="LatexContainer.Macros"/>)
        /// if <see cref="Gnuplot.LatexMode"/> was set before they were added to <paramref name="gp"/>
        /// (this is always the case if <paramref name="gp"/> was created from a <see cref="Plot2Ddata"/> by `PlotLatex`).
        /// </remarks>
        static public LatexContainer PlotLatex(this Gnuplot gp,
            string Options = " pdf  ",
            double xSize = 14, double ySize = 10.5) {

            // return object
            var clc = new LatexContainer();

            // set terminal
            if(xSize >= 0 && ySize >= 0)
                gp.Terminal = string.Format("cairolatex {0} size {1}cm,{2}cm", Options != null ? Options : " ", xSize.ToStringDot(), ySize.ToStringDot());
            else
                gp.Terminal = string.Format("cairolatex {0}", Options != null ? Options : " ");

            // set output file
            string baseName = Path.Combine(Path.GetTempPath(), Guid.NewGuid().ToString());
            string TexOutfileName = baseName + ".tex";
            gp.OutputFile = TexOutfileName;

            string GraphisOut = baseName;
            var registry = gp.LatexStrings;

            // gnuplot script
            string AllCommandsWithPlaceholders;
            {
                string[] tmpFiles = gp.TempFilesPath.ToArray();

                clc.DataFiles = new string[tmpFiles.Length];
                clc.DataFileNames = new string[tmpFiles.Length];

                string AllCommands = gp.GetAllCommandsString();

                for(int i = 0; i < tmpFiles.Length; i++) {
                    string tmpFile = tmpFiles[i];

                    string scriptName = tmpFile.Replace(Path.DirectorySeparatorChar, '/');
                    string newName = baseName + "_data_" + i + ".csv";

                    AllCommands = AllCommands.Replace(scriptName, newName);

                    clc.DataFiles[i] = File.ReadAllText(tmpFile);
                    clc.DataFileNames[i] = newName;
                }

                AllCommands = AllCommands.Replace(TexOutfileName, Path.GetFileName(TexOutfileName));

                AllCommands = AllCommands + System.Environment.NewLine + "exit" + System.Environment.NewLine;

                AllCommandsWithPlaceholders = AllCommands;
            }

            // macros
            string[] macroNames = null;
            if(registry != null) {
                macroNames = registry.AssignMacroNames();
                for(int i = 0; i < macroNames.Length; i++)
                    clc.Macros.Add(macroNames[i], registry.Strings[i]);

                // in the script which is stored, use the original strings
                clc.GnuplotScript = registry.ReplacePlaceholders(AllCommandsWithPlaceholders,
                    i => registry.Strings[i].Replace("\\", "\\\\").Replace("\"", "\\\""));
            } else {
                clc.GnuplotScript = AllCommandsWithPlaceholders;
            }

            // call gnuplot
            {
                int exCode = gp.RunAndExit(); // run & close gnuplot
                if(exCode != 0) {
                    throw new IOException("Gnuplot-internal error: exit code " + exCode);
                }
            }

            // return graphics
            {
                string TexContent = File.ReadAllText(TexOutfileName);

                string GraphisOut_ext = null;
                if(File.Exists(GraphisOut + ".eps"))
                    GraphisOut_ext = ".eps";
                else if(File.Exists(GraphisOut + ".pdf"))
                    GraphisOut_ext = ".pdf";
                else
                    throw new FileNotFoundException(string.Format("Unable to find either eps or pdf file: {0}.pdf or {0}.eps.", GraphisOut));

                byte[] PdfOrEps = File.ReadAllBytes(GraphisOut + GraphisOut_ext);
                TexContent = TexContent.Replace(GraphisOut, Path.GetFileNameWithoutExtension(baseName)); // hack replacement of absolute path.

                // tick labels of logarithmic axes (gnuplot writes '10^{-1}' in text mode): put them into math mode
                TexContent = System.Text.RegularExpressions.Regex.Replace(TexContent, @"\\strut\{\}(10\^\{-?[0-9]+\})", @"\strut{}$$$1$$");

                if(registry != null) {
                    TexContent = registry.ReplacePlaceholders(TexContent, i => macroNames[i] + "{}");
                }

                clc.LatexCode = TexContent;
                clc.GraphicsData = PdfOrEps;
                clc.GraphicsFilename = Path.GetFileName(GraphisOut) + GraphisOut_ext;

                try {
                    File.Delete(TexOutfileName);
                    File.Delete(GraphisOut + GraphisOut_ext);
                } catch(Exception) { }
            }

            return clc;
        }

        /// <summary>
        /// Writes a 2D plot into a LaTeX file (and the accompanying graphics/data files, see <see cref="LatexContainer.SaveTo(string)"/>);
        /// shortcut for <see cref="PlotLatex(Plot2Ddata, string, double, double)"/> and <see cref="LatexContainer.SaveTo(string)"/>.
        /// </summary>
        /// <param name="plot">data to plot</param>
        /// <param name="TexInputFilePath">path of the `.tex`-file, e.g. `figures/fig.tex`; the directory is created if necessary.</param>
        /// <param name="WriteMinimalExample">
        /// If true, additionally a minimal main file `&lt;name>_main.tex` is written and compiled, see <see cref="LatexContainer.WriteMinimalCompileableExample(string, string, bool)"/>.
        /// </param>
        /// <param name="Options">Options for gnuplot cairolatex terminal</param>
        /// <param name="xSize">Horizontal size in centimeters</param>
        /// <param name="ySize">Vertical size in centimeters</param>
        /// <param name="PerformLatexCompilation">
        /// Only relevant if <paramref name="WriteMinimalExample"/> is true: if false, the minimal example is written, but not compiled.
        /// </param>
        static public LatexContainer SaveLaTeX(this Plot2Ddata plot, string TexInputFilePath, bool WriteMinimalExample = false,
            string Options = " pdf  ", double xSize = 14, double ySize = 10.5, bool PerformLatexCompilation = true) {
            return SaveLaTeX(plot.PlotLatex(Options, xSize, ySize), TexInputFilePath, WriteMinimalExample, PerformLatexCompilation);
        }

        /// <summary>
        /// Writes a 2D multi-plot into a LaTeX file, see <see cref="SaveLaTeX(Plot2Ddata, string, bool, string, double, double, bool)"/>.
        /// </summary>
        static public LatexContainer SaveLaTeX(this Plot2Ddata[,] plots, string TexInputFilePath, bool WriteMinimalExample = false,
            string Options = " pdf  ", double xSize = 14, double ySize = 10.5, bool PerformLatexCompilation = true) {
            return SaveLaTeX(plots.PlotLatex(Options, xSize, ySize), TexInputFilePath, WriteMinimalExample, PerformLatexCompilation);
        }

        /// <summary>
        /// Writes a list of 2D plots, arranged according to <paramref name="layout"/>, into a LaTeX file, 
        /// see <see cref="SaveLaTeX(Plot2Ddata, string, bool, string, double, double, bool)"/>.
        /// </summary>
        static public LatexContainer SaveLaTeX(this IEnumerable<Plot2Ddata> plots, string TexInputFilePath, int[,] layout = null, bool WriteMinimalExample = false,
            string Options = " pdf  ", double xSize = 14, double ySize = 10.5, bool PerformLatexCompilation = true) {
            return SaveLaTeX(plots.PlotLatex(layout, Options, xSize, ySize), TexInputFilePath, WriteMinimalExample, PerformLatexCompilation);
        }

        /// <summary>
        /// Executes a pre-configured Gnuplot object and saves the result into a LaTeX file,
        /// see <see cref="SaveLaTeX(Plot2Ddata, string, bool, string, double, double, bool)"/>.
        /// </summary>
        static public LatexContainer SaveLaTeX(this Gnuplot gp, string TexInputFilePath, bool WriteMinimalExample = false,
            string Options = " pdf  ", double xSize = 14, double ySize = 10.5, bool PerformLatexCompilation = true) {
            return SaveLaTeX(gp.PlotLatex(Options, xSize, ySize), TexInputFilePath, WriteMinimalExample, PerformLatexCompilation);
        }

        static LatexContainer SaveLaTeX(LatexContainer lc, string TexInputFilePath, bool WriteMinimalExample, bool PerformLatexCompilation) {
            lc.SaveTo(TexInputFilePath);
            if(WriteMinimalExample) {
                string dir = Path.GetDirectoryName(Path.GetFullPath(TexInputFilePath));
                string name = Path.GetFileNameWithoutExtension(TexInputFilePath);
                lc.WriteMinimalCompileableExample(Path.Combine(dir, name + "_main.tex"), Path.GetFileName(TexInputFilePath), PerformLatexCompilation: PerformLatexCompilation);
            }
            return lc;
        }

        /// <summary>
        /// Add a Log slope to the <see cref="Gnuplot"/>
        /// </summary>
        /// <param name="gp"></param>
        /// <param name="_2DData"></param>
        /// <param name="mode">'a' = average, '+' = max, '-' = min</param>
        /// <param name="round"></param>
        /// <param name="format"></param>
        public static void PlotLogSlope(this Gnuplot gp, Plot2Ddata _2DData, char mode = 'a', PlotFormat format = null, double round = 0.5) {

            var slopes = _2DData.Regression();
            double slope = 0.0;
            if(mode == '+') {
                slope = slopes.Max(kv => kv.Value);
            }else if (mode == '-') {
                slope = slopes.Min(kv => kv.Value);
            } else {
                slope = slopes.Average(kv => kv.Value);
            }

            double yMin_mag = double.MaxValue;
            double yMax_mag = double.MinValue;
            double xMin_mag = double.MaxValue;
            double xMax_mag = double.MinValue;

            foreach (var grp in _2DData.dataGroups) {
                yMin_mag = Math.Min(yMin_mag, Math.Log(grp.Values.Min(), 10));
                yMax_mag = Math.Max(yMax_mag, Math.Log(grp.Values.Max(), 10));
                xMin_mag = Math.Min(xMin_mag, Math.Log(grp.Abscissas.Min(), 10));
                xMax_mag = Math.Max(xMax_mag, Math.Log(grp.Abscissas.Max(), 10));
            }

            double[] point = new double[2];
            point[0] = Math.Pow(10, xMin_mag + (1.0 / 3.0) * (xMax_mag - xMin_mag));
            point[1] = slope > 0 ? Math.Pow(10, yMin_mag) : Math.Pow(10, yMax_mag);
            double size = Math.Pow(10, xMin_mag + (1.0 / 3.0 + 1.0 / 10.0) * (xMax_mag - xMin_mag)) - point[0];

            gp.PlotLogSlope(slope, point, null, format, true, false, false, slope != 0.0, size, 'a', round);
        }

        /// <summary>
        /// Single plot window:
        /// Converts <see cref="Plot2Ddata"/> into a Gnuplot object.
        /// </summary>
        public static Gnuplot ToGnuplot(this Plot2Ddata _2DData, GnuplotPageLayout layout = null) {
            return ToGnuplot(_2DData, layout, false);
        }

        internal static Gnuplot ToGnuplot(this Plot2Ddata _2DData, GnuplotPageLayout layout, bool latexMode) {
            if (layout != null)
                throw new NotImplementedException("todo");

            Gnuplot gp = new Gnuplot();
            gp.LatexMode = latexMode;

            _2DData.ToGnuplot(gp);
            return gp;
        }

        /// <summary>
        /// Multiple plot windows:
        /// Converts <see cref="Plot2Ddata"/> into a Gnuplot object.
        /// </summary>
        public static Gnuplot ToGnuplot(this Plot2Ddata[,] _2DData, GnuplotPageLayout layout = null) {
            return ToGnuplot(_2DData, layout, false);
        }

        internal static Gnuplot ToGnuplot(this Plot2Ddata[,] _2DData, GnuplotPageLayout layout, bool latexMode) {
            if (layout != null)
                throw new NotImplementedException("todo");
            if (_2DData.GetLowerBound(0) != 0)
                throw new ArgumentException();
            if (_2DData.GetLowerBound(1) != 0)
                throw new ArgumentException();
            if (_2DData.GetLength(0) <= 0)
                throw new ArgumentException();
            if (_2DData.GetLength(1) <= 0)
                throw new ArgumentException();

            Gnuplot gp = new Gnuplot();
            gp.LatexMode = latexMode;

            gp.SetMultiplot(_2DData.GetLength(0), _2DData.GetLength(1));

            for (int iRow = 0; iRow < _2DData.GetLength(0); iRow++) {
                for (int iCol = 0; iCol < _2DData.GetLength(1); iCol++) {
                    if (_2DData[iRow, iCol] != null) {
                        gp.SetSubPlot(iRow, iCol);
                        _2DData[iRow, iCol].ToGnuplot(gp);
                    }
                }
            }
            return gp;
        }

        /// <summary>
        /// Multiple plot windows:
        /// Converts multiple <see cref="Plot2Ddata"/> into a Gnuplot object.
        /// </summary>
        /// <param name="_2DData">a list of plots</param>
        /// <param name="layout">
        /// describes the 2d-multiplot arrangement
        /// - 1st index: multiplot row index
        /// - 2nd index: multiplot column index
        /// - content: index into <paramref name="_2DData"/>
        /// </param>
        public static Gnuplot ToGnuplot(this IEnumerable<Plot2Ddata> _2DData, int[,] layout = null) {
            return ToGnuplot(_2DData, layout, false);
        }

        internal static Gnuplot ToGnuplot(this IEnumerable<Plot2Ddata> _2DData, int[,] layout, bool latexMode) {

            if(layout == null) {
                layout = new int[_2DData.Count(), 1];
                for(int iRow = 0; iRow < layout.GetLength(0); iRow++) {
                    layout[iRow, 0] = iRow;
                }
            }
   

            Gnuplot gp = new Gnuplot();
            gp.LatexMode = latexMode;

            gp.SetMultiplot(layout.GetLength(0), layout.GetLength(1));
           
            for(int iRow = 0; iRow < layout.GetLength(0); iRow++) {
                for(int iCol = 0; iCol < layout.GetLength(1); iCol++) {
                    int elem = layout[iRow, iCol];
                    if(elem >= 0 && elem < _2DData.Count()) {
                        gp.SetSubPlot(iRow, iCol);
                        _2DData.ElementAt(elem).ToGnuplot(gp);
                    }
                }
            }
            return gp;
        }


        /// <summary>
        /// <see cref="Plot2Ddata"/> into an alive Gnuplot object and executes Gnuplot interactively
        /// </summary>
        /// <param name="_2DData"></param>
        /// <param name="layout"></param>
        public static void PlotInteractive(this Plot2Ddata[,] _2DData, GnuplotPageLayout layout = null) {
            using(var gp = ToGnuplot(_2DData, layout)) {
                Console.WriteLine("Executing Gnulpot...");
                gp.Execute();

                Console.WriteLine("Press any key to continue...");
                Console.ReadKey(true);
                Console.WriteLine("killing gnuplot...");

            }
        }

        /// <summary>
        /// <see cref="Plot2Ddata"/> into an alive Gnuplot object and executes Gnuplot interactively
        /// </summary>
        public static void PlotInteractive(this Plot2Ddata _2DData, GnuplotPageLayout layout = null) {
            using(var gp = ToGnuplot(_2DData, layout)) {
                Console.WriteLine("Executing Gnulpot...");
                gp.Execute();

                Console.WriteLine("Press any key to continue...");
                Console.ReadKey(true);
                Console.WriteLine("killing gnuplot...");

            }
        }

        /// <summary>
        /// Writes a 2D multi-plot to Gnuplot and saves the 
        /// plot to a PNG file ('set terminal png').
        /// </summary>
        static public void SaveToPNG(this Plot2Ddata[,] _2DData, string OutfileName, int xRes = 800, int yRes = 600) {
            using (var gp = _2DData.ToGnuplot()) {
                gp.SaveToPNG(OutfileName, xRes, yRes);
            }
        }

        /// <summary>
        /// Writes a 2D plot to Gnuplot and saves the 
        /// plot to a PNG file ('set terminal png').
        /// </summary>
        /// <param name="_2DData">data to plot</param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        /// <param name="OutfileName">Path/filename for output PNG.</param>
        static public void SaveToPNG(this Plot2Ddata _2DData, string OutfileName, int xRes = 800, int yRes = 600) {
            using (var gp = _2DData.ToGnuplot()) {
                gp.SaveToPNG(OutfileName, xRes, yRes);
            }
        }

        /// <summary>
        /// Writes a 2D multi-plot to Gnuplot and saves the 
        /// plot to a scalable vector graphics (SVG)  file ('set terminal svg').
        /// </summary>
        static public void SaveToSVG(this Plot2Ddata[,] _2DData, string OutfileName, GnuplotPageLayout layout = null) {
            using (var gp = _2DData.ToGnuplot(layout)) {
                gp.SaveToSVG(OutfileName);
            }
        }

        /// <summary>
        /// Writes a 2D plot to Gnuplot and saves the 
        /// plot to a scalable vector graphics (SVG) file ('set terminal svg').
        /// </summary>
        /// <param name="_2DData">data to plot</param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        /// <param name="OutfileName">Path/filename for output PNG.</param>
        static public void SaveToSVG(this Plot2Ddata _2DData, string OutfileName, int xRes = 800, int yRes = 600) {
            using (var gp = _2DData.ToGnuplot()) {
                gp.SaveToSVG(OutfileName, xRes, yRes);
            }
        }
    }
}
