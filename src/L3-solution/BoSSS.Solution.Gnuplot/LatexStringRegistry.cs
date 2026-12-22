using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace BoSSS.Solution.Gnuplot {

    /// <summary>
    /// Collects the user-defined strings (labels, titles, curve names) of a gnuplot script,
    /// replaces them by unique placeholders, and finally translates them into LaTeX macros.
    /// </summary>
    internal class LatexStringRegistry {

        readonly List<string> m_Strings = new List<string>();
        readonly Dictionary<string, int> m_Index = new Dictionary<string, int>();

        /// <summary>
        /// Prefix of all macro names (without backslash)
        /// </summary>
        public const string MacroPrefix = "bplt";

        const string PlaceholderPrefix = "BPLTPH";
        const string PlaceholderSuffix = "X";

        /// <summary>
        /// The registered strings, in the order of first occurrence.
        /// </summary>
        public IReadOnlyList<string> Strings => m_Strings;

        /// <summary>
        /// Registers <paramref name="s"/> and returns the placeholder; identical strings yield the same placeholder.
        /// </summary>
        public string Register(string s) {
            if(!m_Index.TryGetValue(s, out int i)) {
                i = m_Strings.Count;
                m_Strings.Add(s);
                m_Index.Add(s, i);
            }
            return Placeholder(i);
        }

        /// <summary>
        /// Placeholder text for the <paramref name="i"/>-th string.
        /// </summary>
        public static string Placeholder(int i) {
            return PlaceholderPrefix + i.ToString("0000") + PlaceholderSuffix;
        }

        /// <summary>
        /// Letter suffix: 0 -> a, 1 -> b, ..., 25 -> z, 26 -> aa, ...
        /// </summary>
        static string LetterSuffix(int i) {
            var sb = new StringBuilder();
            i++;
            while(i > 0) {
                i--;
                sb.Insert(0, (char)('a' + (i % 26)));
                i /= 26;
            }
            return sb.ToString();
        }

        /// <summary>
        /// Deterministic assignment of macro names (including the backslash) to the registered strings.
        /// </summary>
        /// <returns>
        /// Macro names, same order as <see cref="Strings"/>
        /// </returns>
        public string[] AssignMacroNames() {
            int N = m_Strings.Count;
            string[] bases = new string[N];
            for(int i = 0; i < N; i++) {
                // all non-letters are omitted; a letter which follows a non-letter is capitalized (e.g. 'Time [s]' -> 'TimeS')
                var lsb = new StringBuilder();
                bool prevIsLetter = true;
                foreach(char c in m_Strings[i]) {
                    bool isLetter = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
                    if(isLetter) {
                        lsb.Append((!prevIsLetter && lsb.Length > 0) ? char.ToUpperInvariant(c) : c);
                    }
                    prevIsLetter = isLetter;
                }
                string letters = lsb.ToString();
                bases[i] = letters.Length > 0 ? letters : null; // null: no letters at all
            }

            var used = new HashSet<string>();
            string[] names = new string[N];

            // unique base names are used as they are
            var groups = Enumerable.Range(0, N).Where(i => bases[i] != null).GroupBy(i => bases[i]).ToDictionary(g => g.Key, g => g.ToList());
            foreach(var kv in groups) {
                if(kv.Value.Count == 1) {
                    names[kv.Value[0]] = MacroPrefix + kv.Key;
                    used.Add(names[kv.Value[0]]);
                }
            }

            // ambiguous names get letter suffixes (order of occurrence), as well as the strings without letters
            var ambiguous = new List<(string b, List<int> idx)>();
            foreach(var kv in groups.Where(kv => kv.Value.Count > 1))
                ambiguous.Add((kv.Key, kv.Value));
            var noLetters = Enumerable.Range(0, N).Where(i => bases[i] == null).ToList();
            if(noLetters.Count > 0)
                ambiguous.Add(("string", noLetters));

            foreach(var (b, idx) in ambiguous) {
                int k = 0;
                foreach(int i in idx) {
                    string cand;
                    do {
                        cand = MacroPrefix + b + LetterSuffix(k);
                        k++;
                    } while(used.Contains(cand));
                    names[i] = cand;
                    used.Add(cand);
                }
            }

            return names.Select(n => "\\" + n).ToArray();
        }

        /// <summary>
        /// Replaces all placeholders in <paramref name="text"/> by the result of <paramref name="replacement"/>.
        /// </summary>
        public string ReplacePlaceholders(string text, Func<int, string> replacement) {
            // iterate backwards, so that no placeholder is a prefix of another one (they are terminated anyway)
            for(int i = m_Strings.Count - 1; i >= 0; i--) {
                text = text.Replace(Placeholder(i), replacement(i));
            }
            return text;
        }

        /// <summary>
        /// Escapes a string such that it compiles in LaTeX text mode.
        /// Strings containing a `$` are considered to be LaTeX/math code and are passed through unchanged.
        /// </summary>
        public static string EscapeForLatex(string s) {
            if(s == null)
                return "";
            if(s.Contains('$'))
                return s;

            var sb = new StringBuilder();
            foreach(char c in s) {
                switch(c) {
                    case '\\': sb.Append("\\textbackslash{}"); break;
                    case '_': sb.Append("\\_"); break;
                    case '#': sb.Append("\\#"); break;
                    case '%': sb.Append("\\%"); break;
                    case '&': sb.Append("\\&"); break;
                    case '^': sb.Append("\\textasciicircum{}"); break;
                    case '~': sb.Append("\\textasciitilde{}"); break;
                    case '{': sb.Append("\\{"); break;
                    case '}': sb.Append("\\}"); break;
                    case '<': sb.Append("\\textless{}"); break;
                    case '>': sb.Append("\\textgreater{}"); break;
                    case '|': sb.Append("\\textbar{}"); break;
                    case '[': sb.Append("{[}"); break;
                    case ']': sb.Append("{]}"); break;
                    case '\r': break;
                    case '\n': sb.Append(' '); break;
                    default: sb.Append(c); break;
                }
            }
            return sb.ToString();
        }
    }
}
