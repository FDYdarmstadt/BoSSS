using System;
using System.IO;
using System.Runtime.CompilerServices;
using BoSSS.Application.FileBasedApps;
using Microsoft.AspNetCore.Html;
using MPI.Wrappers;

namespace BoSSS.Application.BoSSSpad {
    public static partial class BoSSSshell {
        static readonly object HtmlInitializationSync = new object();
        // Set only at the successful end of the existing parameterless Init().
        static bool htmlShellInitialized;
        static volatile bool fileBasedAppActive;

        static partial void OnShellInitialized() => htmlShellInitialized = true;

        /// <summary>
        /// Initializes a file-based app and creates a source-enabled report next
        /// to its calling .fba.cs file, using the same basename.
        /// When false, performs the existing parameterless initialization.
        /// </summary>
        public static void Init(bool useFileBasedApp,
            [CallerFilePath] string sourcePath = "", [CallerLineNumber] int sourceLine = 0) {
            if (!useFileBasedApp) {
                fileBasedAppActive = false;
                Init();
                return;
            }
            if (string.IsNullOrWhiteSpace(sourcePath))
                throw new ArgumentException("A calling .fba.cs source file is required.", nameof(sourcePath));
            string fileName = Path.GetFileName(sourcePath);
            if (fileName.Length <= ".fba.cs".Length || !fileName.EndsWith(".fba.cs", StringComparison.OrdinalIgnoreCase))
                throw new ArgumentException("The file-based app source must be named <name>.fba.cs.", nameof(sourcePath));
            string path = Path.ChangeExtension(Path.GetFullPath(sourcePath), ".html");
            lock (HtmlInitializationSync) {
                if (!htmlShellInitialized)
                    Init();
                csMPI.Raw.Comm_Rank(csMPI.Raw._COMM.WORLD, out int rank);
                if (rank == 0) {
                    HtmlOutput.Start(path, captureConsole: true,
                        sourcePath: sourcePath, sourceLine: sourceLine,
                        startupMessage: "BoSSSpad FBA is writing to " + path);
                }
                fileBasedAppActive = true;
            }
        }

        /// <summary>Closes the current source cell when source rendering is active.</summary>
        public static void CellBreak([CallerFilePath] string sourcePath = "", [CallerLineNumber] int sourceLine = 0) =>
            HtmlOutput.CellBreak(sourcePath, sourceLine);

        /// <summary>
        /// Closes the FBA report, finalizes MPI, and exits the process.
        /// In an MPI run, every rank must reach finalization.
        /// </summary>
        public static void End() {
            if (!fileBasedAppActive)
                throw new InvalidOperationException("BoSSSshell.End() is only available after Init(useFileBasedApp: true).");
            try {
                HtmlOutput.Close();
            } finally {
                // Initialized stays true after finalization. The BoSSS MPI driver
                // guards against calling native MPI_Finalize twice.
                if (csMPI.Raw.Initialized())
                    BoSSS.Solution.Application.FinalizeMPI();
            }
            Environment.Exit(0);
        }

        /// <summary>
        /// Appends Markdown to the optional report and returns the rendered HTML
        /// for inline notebook display. Raw HTML and unsafe URL schemes are disabled.
        /// </summary>
        public static HtmlString Markdown(string markdown,
            [CallerFilePath] string sourcePath = "", [CallerLineNumber] int sourceLine = 0) {
            string html = HtmlOutput.RenderMarkdown(markdown);
            HtmlOutput.BreakBeforeMarkdown(sourcePath, sourceLine);
            HtmlOutput.WriteMarkdown(markdown);
            HtmlOutput.BreakAfterMarkdown(sourcePath, sourceLine);
            return new HtmlString(html);
        }

        /// <summary>
        /// Displays a value and appends it to the optional report. HTML values are rendered as markup.
        /// Tables show at most 100 rows. Use the return value as the final expression
        /// in a notebook cell for inline display.
        /// </summary>
        public static HtmlString Display(object value) {
            if (value is HtmlString htmlValue) {
                HtmlOutput.WriteHtmlValue(htmlValue);
                return htmlValue;
            }
            if (value is string text && text.TrimStart() is string candidate && candidate.Length > 1 &&
                candidate[0] == '<' && (char.IsLetter(candidate[1]) || candidate[1] == '!' || candidate[1] == '?')) {
                var markup = new HtmlString(text);
                HtmlOutput.WriteHtmlValue(markup);
                return markup;
            }
            string html = DisplayRenderer.Render(value);
            HtmlOutput.WriteDisplay(html);
            return new HtmlString(html);
        }
    }
}
