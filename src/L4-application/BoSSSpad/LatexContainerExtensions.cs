using BoSSS.Solution.Gnuplot;
using System;
using System.IO;

namespace BoSSS.Application.BoSSSpad {

    /// <summary>
    /// BoSSSpad-specific (preview) extensions for <see cref="LatexContainer"/>
    /// </summary>
    public static class LatexContainerExtensions {

        /// <summary>
        /// Compiles the Latex document (to pdf or eps, depending on <see cref="LatexContainer.PdfLatex"/>),
        /// and converts the output to a SVG image, which can be previewed in Jupyter.
        /// </summary>
        /// <remarks>
        /// Requires the following programs to be correctly installed and in the PATH environment variable:
        /// - pdflatex
        /// - pdfcrop (if <paramref name="trimPage"/> is true)
        /// - pdf2svg https://github.com/dawbarton/pdf2svg (binaries for windows see: https://github.com/jalios/pdf2svg-windows)
        /// </remarks>
        public static Microsoft.AspNetCore.Html.HtmlString PreviewSVG(this LatexContainer lc, bool trimPage = true) {

            // get a temporary directory
            // =========================
            DirectoryInfo WorkingDirectory;
            {
                var rnd = new Random();
                bool Exists = false;
                do {
                    var tempPath = Path.GetTempPath();
                    var tempDir = rnd.Next().ToString();
                    WorkingDirectory = new DirectoryInfo(Path.Combine(tempPath, tempDir));
                    Exists = WorkingDirectory.Exists;
                    if (!Exists) {
                        WorkingDirectory.Create();
                    }
                } while (Exists == true);
            }

            // write data & compile
            // ====================
            string mainTexFile = Path.Combine(WorkingDirectory.FullName, "main.tex");
            lc.WriteMinimalCompileableExample(mainTexFile, PerformLatexCompilation: true);

            // try to read an image
            // ====================
            if (lc.PdfLatex) {
                // Pdf Output: using 'pdfcrop' to crop, using small tool pdf2svg to get an svg
                string mainPdfFile = Path.ChangeExtension(mainTexFile, ".pdf");
                if (!File.Exists(mainPdfFile))
                    throw new IOException("Unable to find PDF output.");

                string cropPdfFile = Path.Combine(Path.GetDirectoryName(mainTexFile), Path.GetFileNameWithoutExtension(mainPdfFile) + "-crop.pdf");
                string mainSvgFile = Path.ChangeExtension(mainTexFile, ".svg");

                try {
                    if (trimPage)
                        CallConversion(WorkingDirectory, "pdfcrop", $" {mainPdfFile} {cropPdfFile} ", cropPdfFile);
                    else
                        cropPdfFile = mainPdfFile;

                    CallConversion(WorkingDirectory, "pdf2svg", $" {Path.GetFileName(cropPdfFile)} {Path.GetFileName(mainSvgFile)} 1", mainSvgFile);
                } catch (Exception e) {
                    Console.Error.WriteLine("Unable to convert to svg: " + e.Message + "  (" + e.GetType().Name + ")");
                    return null;
                }

                // return image
                var fi = (new FileInfo(mainSvgFile));
                if (fi.Exists && fi.Length > 0) {
                    string SVGtext = File.ReadAllText(mainSvgFile);
                    File.Delete(mainSvgFile);
                    return new Microsoft.AspNetCore.Html.HtmlString(SVGtext);
                } else {
                    Console.Error.WriteLine("Gnuplot output file empty or non-existent.");
                    return null;
                }

            } else {
                throw new NotImplementedException("Todo: implement conversion using 'dvi -> ps -> pdf -> svg' tools.");
            }
        }

        static void CallConversion(DirectoryInfo WorkingDirectory, string ConversionTool, string arguments, string resultFile) {
            if (Path.DirectorySeparatorChar == '\\') {
                ConversionTool += ".exe";
            }

            var psi = new System.Diagnostics.ProcessStartInfo();
            psi.WorkingDirectory = WorkingDirectory.FullName;
            psi.Arguments = arguments;
            psi.FileName = ConversionTool;

            var p = new System.Diagnostics.Process();
            p.StartInfo = psi;
            p.Start();
            p.WaitForExit();

            if (p.ExitCode != 0 || !File.Exists(resultFile))
                throw new Exception("'" + ConversionTool + "' exited with: " + p.ExitCode + ",  directory is " + WorkingDirectory.FullName);
        }
    }
}
