#nullable enable

using System;
using System.Diagnostics;
using System.Collections.Generic;
using Microsoft.AspNetCore.Html;
using System.IO;
using System.Net;
using System.Security.Cryptography;
using System.Text;
using System.Xml.Linq;
using Markdig;
using Markdig.Extensions.Mathematics;
using Markdig.Renderers;
using Markdig.Renderers.Html;

namespace BoSSS.Application.FileBasedApps {
    /// <summary>Process-wide optional output destination, with no notebook dependency.</summary>
    internal static class HtmlOutput {
        static readonly object Sync = new object();
        static readonly MarkdownPipeline MarkdownPipeline = new MarkdownPipelineBuilder().DisableHtml().UseMathematics().Build();
        static Document? current;
        static long svgSequence;
        static TextWriter? previousOut, previousError, capturedOut, capturedError;

        static HtmlOutput() {
            AppDomain.CurrentDomain.ProcessExit += (_, _) => CloseAtExit();
            AppDomain.CurrentDomain.UnhandledException += (_, args) => RecordUnhandledAndClose(args.ExceptionObject);
        }

        internal static void RecordUnhandledAndClose(object error) {
            try {
                if (Environment.ExitCode == 0)
                    Environment.ExitCode = 1;
                lock (Sync) {
                    if (current != null) {
                        bool sourceMapped = error is Exception exception && current.MarkFailure(exception);
                        string message = error?.ToString() ?? "Unknown unhandled exception";
                        current.Emit("<section class=\"unhandled-error\"><strong>Unhandled exception</strong>" +
                            "<pre>" + WebUtility.HtmlEncode(message) + "</pre>" +
                            (current.HasSourceCells && !sourceMapped ?
                                "<p>Source location unavailable; this cell may include code that did not run.</p>" : "") +
                            "</section>");
                    }
                }
            } catch (Exception ex) {
                (previousError ?? Console.Error).WriteLine("Recording the unhandled exception failed: " + ex.Message);
            } finally {
                CloseAtExit();
            }
        }

        static void CloseAtExit() {
            try {
                Close();
            } catch (Exception ex) {
                // An exit callback must not terminate the process a second time.
                (previousError ?? Console.Error).WriteLine("Closing HTML output failed: " + ex.Message);
            }
        }

        internal static bool IsActive {
            get { lock (Sync) return current != null; }
        }

        internal static void Start(string path, bool captureConsole = true, string? sourcePath = null, int sourceLine = 0, string? startupMessage = null) {
            ArgumentException.ThrowIfNullOrWhiteSpace(path);
            string fullPath = Path.GetFullPath(path);
            // Validate and read source before rotating an existing report.
            var cells = sourcePath == null ? null : new SourceCells(sourcePath, sourceLine);
            lock (Sync) {
                // Reopening the same path deliberately starts a new report. For other
                // paths, an open failure leaves the previous report and console intact.
                if (current?.Path == fullPath)
                    Close();
                var next = new Document(fullPath, cells);
                try {
                    Close();
                    current = next;
                    if (startupMessage != null)
                        Console.WriteLine(startupMessage);
                    if (!captureConsole)
                        return;
                    previousOut = Console.Out;
                    previousError = Console.Error;
                    Console.SetOut(new TeeWriter(previousOut, next, false));
                    capturedOut = Console.Out; // Console.SetOut adds its own synchronization wrapper.
                    Console.SetError(new TeeWriter(previousError, next, true));
                    capturedError = Console.Error;
                } catch {
                    next.Dispose();
                    current = null;
                    throw;
                }
            }
        }

        internal static void CellBreak(string sourcePath, int sourceLine) {
            lock (Sync) current?.Break(sourcePath, sourceLine);
        }
        internal static void BreakBeforeMarkdown(string sourcePath, int sourceLine) {
            lock (Sync) current?.BreakBeforeMarkdown(sourcePath, sourceLine);
        }

        internal static void BreakAfterMarkdown(string sourcePath, int sourceLine) {
            lock (Sync) current?.BreakAfterMarkdown(sourcePath, sourceLine);
        }

        internal static void WriteMarkdown(string markdown) {
            string html = RenderMarkdownForReport(markdown);
            WriteHtml(html);
        }

        internal static void WriteText(string text, bool error) {
            lock (Sync) current?.EmitConsole("<span class=\"console " + (error ? "stderr" : "stdout") + "\">" +
                WebUtility.HtmlEncode(text) + "</span>");
        }

        internal static string RenderMarkdown(string markdown) {
            ArgumentNullException.ThrowIfNull(markdown);
            using var writer = new StringWriter();
            var renderer = new HtmlRenderer(writer) { LinkRewriter = SafeUrl };
            MarkdownPipeline.Setup(renderer);
            renderer.ObjectRenderers.Insert(0, new InlineMathPlaceholder());
            renderer.ObjectRenderers.Insert(0, new BlockMathPlaceholder());
            renderer.Render(Markdig.Markdown.Parse(markdown, MarkdownPipeline));
            writer.Flush();
            return writer.ToString();
        }

        static string RenderMarkdownForReport(string markdown) => RenderMarkdown(markdown);

        static string MathPlaceholder(string latex, bool display) {
            string tag = display ? "div" : "span";
            string mode = display ? "block" : "inline";
            string escaped = WebUtility.HtmlEncode(latex);
            return "<" + tag + " class=\"bosss-math bosss-math-" + mode + "\" data-bosss-math=\"" +
                mode + "\" data-tex=\"" + escaped + "\">" + escaped + "</" + tag + ">";
        }

        sealed class InlineMathPlaceholder : HtmlObjectRenderer<MathInline> {
            protected override void Write(HtmlRenderer renderer, MathInline value) =>
                renderer.Write(MathPlaceholder(value.Content.ToString(), false));
        }

        sealed class BlockMathPlaceholder : HtmlObjectRenderer<MathBlock> {
            protected override void Write(HtmlRenderer renderer, MathBlock value) {
                renderer.EnsureLine();
                renderer.WriteLine(MathPlaceholder(value.Lines.ToString(), true));
            }
        }

        static string SafeUrl(string url) {
            // Raw HTML is disabled above. Reject script/data/file and malformed
            // links too; ordinary local report-relative links and web links work.
            if (!Uri.TryCreate(url, UriKind.RelativeOrAbsolute, out var uri))
                return "#";
            if (!uri.IsAbsoluteUri)
                return url.StartsWith("//", StringComparison.Ordinal) ? "#" : url;
            return uri.Scheme == "https" || uri.Scheme == "http" || uri.Scheme == "mailto" ? url : "#";
        }

        // Only internally generated Markdown HTML enters this path.
        internal static void WriteHtml(string html) {
            lock (Sync) current?.Emit("<section class=\"markdown\">" + html + "</section>");
        }

        internal static void WriteDisplay(string html) {
            lock (Sync) current?.Emit("<section class=\"display\">" + html + "</section>");
        }

        internal static void WriteHtmlValue(HtmlString value, bool fromPlotNow = false) {
            string html = value.Value ?? "";
            lock (Sync) {
                if (current == null) return;
                if (fromPlotNow) current.RememberPlot(value);
                else if (current.ConsumePlot(value)) return;
                if (html.TrimStart().StartsWith("<svg", StringComparison.OrdinalIgnoreCase) ||
                    (html.TrimStart().StartsWith("<?xml", StringComparison.OrdinalIgnoreCase) && html.IndexOf("<svg", StringComparison.OrdinalIgnoreCase) >= 0))
                    WriteSvg(html);
                else
                    current.Emit("<section class=\"display\">" + html + "</section>");
            }
        }

        internal static void WriteSvg(string svg) {
            ArgumentNullException.ThrowIfNull(svg);
            // Strip Gnuplot's XML declaration / doctype before embedding the SVG
            // element in HTML. The output is generated by our plotting backend.
            int start = svg.IndexOf("<svg", StringComparison.Ordinal);
            int end = svg.LastIndexOf("</svg>", StringComparison.Ordinal);
            if (start < 0 || end < start)
                throw new InvalidDataException("The plot did not produce an SVG element.");
            lock (Sync) {
                if (current == null) return;
                var element = XElement.Parse(svg.Substring(start, end + 6 - start), LoadOptions.PreserveWhitespace);
                string prefix = "plot-" + (++svgSequence) + "-";
                // Embedded SVGs share the HTML document's ID space. Keep each
                // plot's definitions and href/url references independent.
                var ids = new System.Collections.Generic.Dictionary<string, string>();
                foreach (var node in element.DescendantsAndSelf()) {
                    var id = node.Attribute("id");
                    if (id == null) continue;
                    ids[id.Value] = prefix + id.Value;
                    id.Value = prefix + id.Value;
                }
                foreach (var node in element.DescendantsAndSelf())
                    foreach (var attribute in node.Attributes())
                        foreach (var id in ids) {
                            attribute.Value = attribute.Value.Replace("url(#" + id.Key + ")", "url(#" + id.Value + ")");
                            if (attribute.Name.LocalName == "href" && attribute.Value == "#" + id.Key)
                                attribute.Value = "#" + id.Value;
                        }
                string renderedSvg = element.ToString(SaveOptions.DisableFormatting);
                string svgData = Convert.ToBase64String(Encoding.UTF8.GetBytes(renderedSvg));
                current.Emit("<figure class=\"plot\">" + renderedSvg +
                    "<figcaption><a class=\"plot-download\" download=\"plot-" + svgSequence + ".svg\" " +
                    "href=\"data:image/svg+xml;base64," + svgData + "\">Download SVG</a></figcaption></figure>");
            }
        }

        internal static void Close() {
            lock (Sync) {
                try {
                    current?.Dispose();
                } finally {
                    current = null;
                    // Do not undo console redirection installed by somebody else.
                    if (previousOut != null && ReferenceEquals(Console.Out, capturedOut))
                        Console.SetOut(previousOut);
                    if (previousError != null && ReferenceEquals(Console.Error, capturedError))
                        Console.SetError(previousError);
                    capturedOut = capturedError = null;
                }
            }
        }

        sealed class Document : IDisposable {
            long contentEnd;
            bool created, disposed, consoleOpen;
            readonly SourceCells? cells;
            readonly HashSet<HtmlString> pendingPlots = new HashSet<HtmlString>(ReferenceEqualityComparer.Instance);
            internal void RememberPlot(HtmlString value) => pendingPlots.Add(value);
            internal bool ConsumePlot(HtmlString value) => pendingPlots.Remove(value);
            readonly DateTimeOffset startedAt = DateTimeOffset.UtcNow;
            readonly Stopwatch elapsed = Stopwatch.StartNew();
            readonly string scriptNonce;
            static readonly byte[] Footer = Encoding.UTF8.GetBytes("</details></div></main></body></html>\n");
            static readonly string Logo = LoadLogo();
            internal string Path { get; }

            static string LoadLogo() {
                using var stream = typeof(HtmlOutput).Assembly.GetManifestResourceStream("BoSSS.FileBasedApps.Logo.svg")
                    ?? throw new InvalidOperationException("BoSSS logo resource not found.");
                using var reader = new StreamReader(stream);
                return XElement.Parse(reader.ReadToEnd()).ToString(SaveOptions.DisableFormatting);
            }

            internal Document(string path, SourceCells? cells) {
                Path = path;
                this.cells = cells;
                string title = WebUtility.HtmlEncode(System.IO.Path.GetFileNameWithoutExtension(path));
                string mathNonce = Convert.ToBase64String(RandomNumberGenerator.GetBytes(18));
                scriptNonce = mathNonce;
                Append("<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">" +
                        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">" +
                        "<meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; " +
                        "script-src 'nonce-" + mathNonce + "' https://cdn.jsdelivr.net; " +
                        "style-src 'unsafe-inline' https://cdn.jsdelivr.net; font-src https://cdn.jsdelivr.net; " +
                        "img-src data:; base-uri 'none'; form-action 'none'\">" +
                        "<title>" + title + "</title>" +
                        "<link rel=\"stylesheet\" href=\"https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.css\">" +
                        "<script defer src=\"https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js\"></script>" +
                        "<script nonce=\"" + mathNonce + "\">document.addEventListener('DOMContentLoaded',function(){" +
                        "document.querySelectorAll('[data-bosss-math]').forEach(function(node){try{" +
                        "katex.render(node.dataset.tex,node,{displayMode:node.dataset.bosssMath==='block'," +
                        "throwOnError:false,trust:false,maxExpand:1000,maxSize:50})" +
                        "}catch(e){node.textContent=node.dataset.tex;node.classList.add('math-error')}})});</script><style>" +
                        "*{box-sizing:border-box}body{margin:0;background:#f2f5f7;color:#243642;font:14px/1.6 system-ui,sans-serif}" +
                        "main{width:calc(100% - 32px);max-width:1800px;margin:16px auto;padding:24px 32px 40px;background:white;border:1px solid #e0e8ec;border-radius:10px}" +
                        ".report-header{display:flex;align-items:center;gap:16px;padding:0 0 20px;margin-bottom:20px;border-bottom:1px solid #dce6eb}.report-logo{width:68px;flex:none}.report-logo svg{display:block;width:100%;height:auto}.report-header small{display:block;color:#56717e;font-size:11px;font-weight:700;letter-spacing:.1em;text-transform:uppercase}.report-header strong{display:block;color:#163a52;font-size:19px;line-height:1.3;overflow-wrap:anywhere}" +
                        "h1,h2,h3{line-height:1.25;color:#163a52}h1{font-size:1.6em}h2{margin-top:1.5em;font-size:1.25em}" +
                        ".console-output{max-height:15em;overflow-y:auto;overflow-x:hidden;margin:10px 0;padding:12px 14px;border-left:3px solid #9fb7c3;border-radius:4px;background:#f3f6f8;color:#334b58;white-space:pre-wrap;overflow-wrap:anywhere;font:13px/1.55 Consolas,monospace}.console{white-space:pre-wrap;overflow-wrap:anywhere}" +
                        ".stderr{color:#a32020}.plot{margin:24px 0}.plot svg{max-width:100%;height:auto}" +
                        ".plot-download{display:inline-block;margin-top:8px;font-size:14px;color:#245a83}" +
                        ".unhandled-error{border-left:4px solid #a32020;padding:8px 16px;background:#fff2f2;color:#761919}" +
                        ".unhandled-error pre{white-space:pre-wrap;overflow-wrap:anywhere;background:transparent}" +
                        ".display{margin:4px 0;font-size:13px;line-height:1.4}.display-value{margin:0}.display-array{margin:0;font-family:Consolas,monospace;white-space:pre-wrap;overflow-wrap:anywhere}" +
                        ".display-table{width:max-content;max-width:100%;overflow-x:auto;margin:4px 0}table{border-collapse:collapse;max-width:100%}.display-table table{font-size:12px}" +
                        ".display-table th,.display-table td{border:0;padding:2px 8px;text-align:left;vertical-align:top}.display-table th{white-space:nowrap;background:#eef3f7}.display-table tbody tr:nth-child(even){background:#f3f6f8}" +
                        ".bosss-math-block{display:block;overflow-x:auto;overflow-y:hidden}" +
                        "th,td{border:1px solid #cbd5df;padding:6px 10px;text-align:left}th{background:#eef3f7}" +
                        ".source-cell{margin:0;padding:20px 0;border-top:1px solid #e5edf1}.source-code summary{cursor:pointer;color:#31546e;font-weight:600}.source-lines{color:#6d8390;font-size:.9em;font-weight:400}" +
                        ".source-code pre{margin:8px 0}.token-keyword{color:#7b2d8e;font-weight:600}" +
                        ".token-string{color:#a43b24}.token-comment{color:#51805b}.token-number{color:#126b8d}" +
                        ".execution-time{color:#56717e;font-size:12px;white-space:nowrap;margin-left:auto}" +
                        ".view-radio{position:absolute;opacity:0}.view-controls{display:flex;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:16px}" +
                        ".view-controls label{cursor:pointer;padding:6px 10px;border:1px solid #cad9e0;border-radius:5px;background:#f7fafb;font-size:12px}" +
                        "#view-full:focus-visible~.view-controls label[for=view-full],#view-cells:focus-visible~.view-controls label[for=view-cells],#view-clean:focus-visible~.view-controls label[for=view-clean]{outline:2px solid #163a52}" +
                        "#view-full:checked~.view-controls label[for=view-full],#view-cells:checked~.view-controls label[for=view-cells],#view-clean:checked~.view-controls label[for=view-clean]{background:#163a52;color:white}" +
                        ".full-source,.cell-code-full,.cell-code-clean{display:none}" +
                        "#view-full:checked~.full-source,#view-cells:checked~.report-output .cell-code-full,#view-clean:checked~.report-output .cell-code-clean{display:block}" +
                        "#view-full:checked~.report-output .source-code,#view-full:checked~.report-output .relocated-definition,#view-full:checked~.report-output .source-cell.output-empty{display:none}" +
                        ".output-heading{display:none}#view-full:checked~.report-output .output-heading{display:list-item;cursor:pointer}" +
                        "#view-clean:checked~.report-output .source-code.clean-empty{display:none}" +
                        "pre{overflow:auto;background:#f4f6f8;padding:16px}code{font-family:Consolas,monospace}" +
                        ".definitions-notice{margin:0 0 16px;color:#56717e;font-size:12px}" +
                        ".relocated-definition{margin:8px 0;padding:12px 16px;border-left:4px solid #9fb7c3;background:#f3f6f8}.relocated-definition summary{cursor:pointer;color:#31546e;font-weight:600}.relocated-definition pre{margin:8px 0 0}.relocated-note{margin:6px 0;color:#56717e;font-size:12px}.relocated-note a{color:inherit}" +
                        ".additional-definitions{margin:24px 0 0;padding:20px;background:white;border:1px solid #dce6eb;border-radius:8px}.additional-definitions summary{cursor:pointer;color:#31546e;font-weight:600}.additional-definitions pre{margin-bottom:0}" +
                        "#view-full:checked~.report-output .additional-definitions{display:none}" +
                        "main:has(#view-full:checked){max-width:1800px;display:grid;grid-template-columns:minmax(0,1fr);gap:16px 0;background:transparent;border-color:transparent}" +
                        "main:has(#view-full:checked)>.report-header,main:has(#view-full:checked)>.view-controls,main:has(#view-full:checked)>.definitions-notice{grid-column:1/-1}" +
                        "#view-full:checked~.full-source,#view-full:checked~.report-output{min-width:0;background:white;border:1px solid #e0e8ec;border-radius:10px;padding:20px}" +
                        "#view-full:checked~.full-source,#view-full:checked~.report-output{grid-column:1}" +
                        "@media(max-width:900px){main:has(#view-full:checked){grid-template-columns:minmax(0,1fr)}}" +
                        "@media(max-width:700px){main{width:100%;margin:0;padding:20px;border:0;border-radius:0}.report-logo{width:52px}}" +
                        "</style></head><body><main><header class=\"report-header\"><span class=\"report-logo\" role=\"img\" aria-label=\"BoSSS logo\">" +
                        Logo + "</span><div><small>BoSSSpad report</small><strong>" + title + "</strong></div></header>");
                if (cells != null) Append(
                    "<input class=\"view-radio\" type=\"radio\" name=\"source-view\" id=\"view-full\" aria-label=\"Full source\">" +
                    "<input class=\"view-radio\" type=\"radio\" name=\"source-view\" id=\"view-cells\" aria-label=\"Code cells\">" +
                    "<input class=\"view-radio\" type=\"radio\" name=\"source-view\" id=\"view-clean\" aria-label=\"Code cells without Markdown and breaks\" checked>" +
                    "<div class=\"view-controls\" role=\"group\" aria-label=\"Source view\">" +
                    "<label for=\"view-full\">Full source</label><label for=\"view-cells\">Code cells</label>" +
                    "<label for=\"view-clean\">Code cells without Markdown and breaks</label>" +
                    "<span class=\"execution-time\">Execution time: <time id=\"execution-time\">0.0 s</time></span></div>" +
                    "<script nonce=\"" + scriptNonce + "\">(function(){var start=" + startedAt.ToUnixTimeMilliseconds() +
                    ";var time=document.getElementById('execution-time');function update(){time.textContent=Math.max(0,(Date.now()-start)/1000).toFixed(1)+' s'}" +
                    "update();window.bosssExecutionTimer=setInterval(update,100)})();</script>" +
                    (cells.HasDefinitionsAfterEnd ? "<p class=\"definitions-notice\">Classes and other definitions follow End() at the bottom of the source.</p>" : "") +
                    "<section class=\"full-source\"><details open><summary>Complete C# source</summary><pre><code>" +
                    cells.FullSource + "</code></pre></details></section>");
                Append("<div class=\"report-output\"><details open><summary class=\"output-heading\">Output</summary>");
            }

            internal void Emit(string html) {
                consoleOpen = false;
                if (cells == null) Append(html);
                else { cells.Add(html); RefreshPreview(); }
            }

            internal void EmitConsole(string html) {
                if (cells != null) {
                    cells.AddConsole(html);
                    RefreshPreview();
                    return;
                }
                byte[] closeConsole = Encoding.UTF8.GetBytes("</div>");
                using var stream = new FileStream(Path, created ? FileMode.Open : FileMode.Create,
                    FileAccess.Write, FileShare.Read);
                if (consoleOpen) {
                    stream.Position = contentEnd - closeConsole.Length;
                    stream.SetLength(stream.Position);
                } else {
                    stream.Position = contentEnd;
                    stream.SetLength(contentEnd);
                    stream.Write(Encoding.UTF8.GetBytes("<div class=\"console-output\">"));
                }
                stream.Write(Encoding.UTF8.GetBytes(html));
                stream.Write(closeConsole);
                contentEnd = stream.Position;
                stream.Write(Footer);
                stream.SetLength(stream.Position);
                stream.Flush();
                created = true;
                consoleOpen = true;
            }

            internal bool HasSourceCells => cells != null;
            internal bool MarkFailure(Exception exception) => cells?.MarkFailure(exception) ?? false;

            internal void Break(string sourcePath, int sourceLine) {
                if (cells != null) Append(cells.Break(sourcePath, sourceLine));
            }
            internal void BreakBeforeMarkdown(string sourcePath, int sourceLine) {
                if (cells == null) return;
                string cell = cells.BreakBeforeMarkdown(sourcePath, sourceLine);
                if (cell.Length > 0) Append(cell);
            }
            internal void BreakAfterMarkdown(string sourcePath, int sourceLine) {
                if (cells == null) return;
                string cell = cells.BreakAfterMarkdown(sourcePath, sourceLine);
                if (cell.Length > 0) Append(cell);
            }

            // Keep a complete report on disk while a long-running cell is active.
            // contentEnd remains at the committed boundary, so Append replaces this preview.
            void RefreshPreview() {
                if (cells == null) return;
                using var stream = new FileStream(Path, FileMode.Open, FileAccess.Write, FileShare.Read);
                stream.Position = contentEnd;
                stream.Write(Encoding.UTF8.GetBytes(cells.CurrentOutputPreview));
                stream.Write(Footer);
                stream.SetLength(stream.Position);
                stream.Flush();
            }

            internal void Append(string html) {
                // Always leave a complete document on disk, even between writes or
                // if a process cannot run its normal exit callbacks. Release the
                // handle between entries so ordinary Windows readers can open it
                // without needing special FileShare.Write flags.
                ObjectDisposedException.ThrowIf(disposed, this);
                using var stream = new FileStream(Path, created ? FileMode.Open : FileMode.Create,
                    FileAccess.Write, FileShare.Read);
                stream.Position = contentEnd;
                stream.Write(Encoding.UTF8.GetBytes(html));
                contentEnd = stream.Position;
                stream.Write(Footer);
                stream.SetLength(stream.Position);
                stream.Flush();
                created = true;
            }

            public void Dispose() {
                if (disposed) return;
                if (cells != null) {
                    Append(cells.Finish());
                    string elapsedText = elapsed.Elapsed.TotalSeconds.ToString("F1", System.Globalization.CultureInfo.InvariantCulture) + " s";
                    Append("<script nonce=\"" + scriptNonce + "\">clearInterval(window.bosssExecutionTimer);" +
                        "document.getElementById('execution-time').textContent='" + elapsedText + "';</script>");
                }
                disposed = true;
            }
        }

        sealed class TeeWriter : TextWriter {
            readonly TextWriter terminal;
            readonly Document document;
            readonly bool error;
            public override Encoding Encoding => terminal.Encoding;

            internal TeeWriter(TextWriter terminal, Document document, bool error) {
                this.terminal = terminal;
                this.document = document;
                this.error = error;
            }

            public override void Write(char value) => Write(value.ToString());
            public override void Write(char[] buffer, int index, int count) => Write(new string(buffer, index, count));
            public override void Write(string? value) {
                if (value == null) return;
                lock (Sync) {
                    terminal.Write(value);
                    if (ReferenceEquals(current, document))
                        WriteText(value, error);
                }
            }

            public override void WriteLine(string? value) => Write(value + NewLine);
            public override void Flush() { lock (Sync) terminal.Flush(); }
            // The report never owns the terminal / notebook's original writer.
        }
    }
}
