#nullable enable

using System;
using System.IO;
using System.Net;
using System.Diagnostics;
using System.Collections.Generic;
using System.Text;
using System.Text.RegularExpressions;

namespace BoSSS.Application.FileBasedApps {
    /// <summary>Buffers one cell until its source range is known.</summary>
    internal sealed class SourceCells {
        readonly string path;
        readonly string[] lines;
        readonly StringBuilder output = new StringBuilder();
        int firstLine;
        int? failureEnd;
        int? lastMarkdownBoundaryLine;
        bool consoleOpen;

        // This deliberately highlights common C# tokens, not a full grammar.
        static readonly Regex Tokens = new Regex(
            @"(?<comment>//[^\r\n]*|/\*[\s\S]*?\*/)|(?<str>""""""[\s\S]*?""""""|@""(?:""""|[^""])*""|""(?:\\.|[^""\\])*""|'(?:\\.|[^'\\])*')|(?<keyword>\b(?:using|static|var|new|class|public|private|internal|return|if|else|for|foreach|while|do|try|catch|finally|throw|true|false|null|void|int|long|double|string|bool|this|await|async|namespace|record|struct|const|readonly)\b)|(?<number>\b\d+(?:\.\d+)?\b)",
            RegexOptions.CultureInvariant, TimeSpan.FromSeconds(2));
        static readonly Regex Boundary = new Regex(@"^\s*(?:BoSSSshell\s*\.\s*)?CellBreak\s*\(\s*\)\s*;\s*(?://.*)?$", RegexOptions.CultureInvariant);
        static readonly Regex MarkdownCall = new Regex(@"(?m)^[ \t]*(?:BoSSSshell\s*\.\s*)?Markdown\s*\(", RegexOptions.CultureInvariant);
        static readonly Regex MarkdownBoundaryCall = new Regex(@"(?:BoSSSshell\s*\.\s*)?Markdown\s*\(", RegexOptions.CultureInvariant);

        internal SourceCells(string sourcePath, int sourceLine) {
            if (string.IsNullOrWhiteSpace(sourcePath))
                throw new ArgumentException("A source file is required for source cells.", nameof(sourcePath));
            path = Path.GetFullPath(sourcePath);
            lines = File.ReadAllLines(path);
            if (sourceLine < 1 || sourceLine > lines.Length)
                throw new ArgumentOutOfRangeException(nameof(sourceLine), "Initialization must identify a line in the source file.");
            firstLine = sourceLine; // Caller line is one-based; begin on the following line.
        }

        internal void Add(string html) {
            CloseConsole();
            output.Append(html);
        }

        internal void AddConsole(string html) {
            if (!consoleOpen) output.Append("<div class=\"console-output\">");
            output.Append(html);
            consoleOpen = true;
        }

        void CloseConsole() {
            if (!consoleOpen) return;
            output.Append("</div>");
            consoleOpen = false;
        }

        internal string FullSource => Highlight(string.Join("\n", lines));

        internal string Break(string sourcePath, int sourceLine) {
            var comparison = OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            if (string.IsNullOrWhiteSpace(sourcePath) || !string.Equals(path, Path.GetFullPath(sourcePath), comparison))
                throw new InvalidOperationException("CellBreak must be called from the file that initialized source cells.");
            if (sourceLine == lastMarkdownBoundaryLine || sourceLine <= firstLine || sourceLine > lines.Length || !Boundary.IsMatch(lines[sourceLine - 1]))
                throw new InvalidOperationException("CellBreak must be a standalone, forward-moving call in the source file.");
            string cell = Complete(sourceLine - 1, lines[sourceLine - 1]);
            firstLine = sourceLine;
            return cell;
        }

        internal string BreakBeforeMarkdown(string sourcePath, int sourceLine) {
            var comparison = OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            if (string.IsNullOrWhiteSpace(sourcePath) || !string.Equals(path, Path.GetFullPath(sourcePath), comparison))
                return ""; // Preserve notebook and helper-file Markdown behavior.
            if (sourceLine == lastMarkdownBoundaryLine || sourceLine <= firstLine || sourceLine > lines.Length ||
                !MarkdownBoundaryCall.IsMatch(lines[sourceLine - 1]))
                return ""; // Repeated calls at one line cannot map to a new source cell.

            string cell = Complete(sourceLine - 1, null);
            firstLine = sourceLine - 1; // Keep the Markdown call in the cell that owns its output.
            lastMarkdownBoundaryLine = sourceLine;
            return cell;
        }

        internal string BreakAfterMarkdown(string sourcePath, int sourceLine) {
            var comparison = OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            if (string.IsNullOrWhiteSpace(sourcePath) || !string.Equals(path, Path.GetFullPath(sourcePath), comparison))
                return ""; // Preserve notebook and helper-file Markdown behavior.
            if (sourceLine != lastMarkdownBoundaryLine || sourceLine < firstLine || sourceLine > lines.Length)
                return "";

            string cell = Complete(sourceLine, null);
            firstLine = sourceLine;
            return cell;
        }
        // A source-mapped stack frame identifies the last line reached in this
        // cell. Do not present later cells as though they ran after a failure.
        internal bool MarkFailure(Exception exception) {
            var comparison = OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            foreach (var frame in new StackTrace(exception, true).GetFrames()) {
                string? file = frame.GetFileName();
                int line = frame.GetFileLineNumber();
                if (file != null) {
                    try {
                        if (string.Equals(path, Path.GetFullPath(file), comparison) &&
                            line > firstLine && line <= lines.Length) {
                            failureEnd = line;
                            return true;
                        }
                    } catch (ArgumentException) {
                        // Ignore malformed source paths in unrelated stack frames.
                    } catch (NotSupportedException) {
                        // Ignore virtual paths that cannot be resolved locally.
                    }
                }
            }
            return false;
        }

        internal string Finish() => Complete(failureEnd ?? lines.Length, null);

        string Complete(int exclusiveEnd, string? boundary) {
            CloseConsole();
            string code = string.Join("\n", lines, firstLine, exclusiveEnd - firstLine).Trim('\r', '\n');
            if (string.IsNullOrWhiteSpace(code) && output.Length == 0) return "";
            string completeCode = boundary == null ? code : (code.Length == 0 ? boundary : code + "\n" + boundary);
            string cleanCode = HideMarkdownCalls(code);
            string sourceClass = string.IsNullOrWhiteSpace(cleanCode) ? "source-code clean-empty" : "source-code";
            int start = firstLine;
            while (start < exclusiveEnd && lines[start].Length == 0) start++;
            int end = exclusiveEnd;
            if (boundary == null) {
                while (end > start && lines[end - 1].Length == 0) end--;
            } else {
                end++; // The full cell view also includes the CellBreak line.
            }
            string lineRange = end <= start ? "" : start + 1 == end
                ? " <span class=\"source-lines\">l. " + end + "</span>"
                : " <span class=\"source-lines\">l. " + (start + 1) + "–" + end + "</span>";
            string rendered = "<section class=\"source-cell\"><details class=\"" + sourceClass + "\" open>" +
                "<summary>C# source" + lineRange + "</summary><pre class=\"cell-code-full\"><code>" + Highlight(completeCode) + "</code></pre>" +
                "<pre class=\"cell-code-clean\"><code>" + Highlight(cleanCode) + "</code></pre></details>" +
                "<div class=\"cell-output\">" + output + "</div></section>";
            output.Clear();
            return rendered;
        }

        // Remove only standalone Markdown statements whose complete extent can
        // be identified without mistaking parentheses in strings/comments for code.
        static string HideMarkdownCalls(string code) {
            try {
                var protectedRanges = new List<(int Start, int End)>();
                foreach (Match token in Tokens.Matches(code))
                    if (token.Groups["str"].Success || token.Groups["comment"].Success)
                        protectedRanges.Add((token.Index, token.Index + token.Length));
                int ProtectedEnd(int position) {
                    foreach (var range in protectedRanges) {
                        if (range.Start > position) break;
                        if (position < range.End) return range.End;
                    }
                    return position;
                }
                var result = new StringBuilder();
                int previous = 0;
                foreach (Match candidate in MarkdownCall.Matches(code)) {
                    if (candidate.Index < previous || ProtectedEnd(candidate.Index) != candidate.Index) continue;
                    int depth = 1, position = candidate.Index + candidate.Length;
                    while (position < code.Length && depth > 0) {
                        int end = ProtectedEnd(position);
                        if (end != position) { position = end; continue; }
                        if (code[position] == '(') depth++;
                        else if (code[position] == ')') depth--;
                        position++;
                    }
                    if (depth != 0) continue;
                    while (position < code.Length && (code[position] == ' ' || code[position] == '\t')) position++;
                    if (position >= code.Length || code[position++] != ';') continue;
                    int endOfLine = code.IndexOf('\n', position);
                    if (endOfLine < 0) endOfLine = code.Length;
                    string trailing = code.Substring(position, endOfLine - position).Trim();
                    if (trailing.Length != 0 && !trailing.StartsWith("//", StringComparison.Ordinal)) continue;
                    result.Append(code, previous, candidate.Index - previous);
                    previous = endOfLine < code.Length ? endOfLine + 1 : endOfLine;
                }
                result.Append(code, previous, code.Length - previous);
                return result.ToString().Trim('\r', '\n');
            } catch (RegexMatchTimeoutException) {
                return code; // Keep uncertain source visible rather than hide executable code.
            }
        }

        static string Highlight(string source) {
            try {
                return HighlightCore(source);
            } catch (RegexMatchTimeoutException) {
                // Source is still useful even when a large token defeats the
                // lightweight highlighter's time limit.
                return WebUtility.HtmlEncode(source);
            }
        }

        static string HighlightCore(string source) {
            var html = new StringBuilder();
            int previous = 0;
            foreach (Match match in Tokens.Matches(source)) {
                html.Append(WebUtility.HtmlEncode(source.Substring(previous, match.Index - previous)));
                string kind = match.Groups["comment"].Success ? "comment" : match.Groups["str"].Success ? "string" :
                    match.Groups["keyword"].Success ? "keyword" : "number";
                html.Append("<span class=\"token-").Append(kind).Append("\">")
                    .Append(WebUtility.HtmlEncode(match.Value)).Append("</span>");
                previous = match.Index + match.Length;
            }
            html.Append(WebUtility.HtmlEncode(source.Substring(previous)));
            return html.ToString();
        }
    }
}
