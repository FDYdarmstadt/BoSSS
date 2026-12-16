using System;
using System.Diagnostics;
using System.IO;
using System.Text.RegularExpressions;
using System.Threading;
using NUnit.Framework;

namespace BoSSS.Application.TutorialTests {

    /// <summary>Runs an FBA tutorial in a separate process and retains its report.</summary>
    public static class FileBasedAppRunner {
        /// <summary>
        /// Runs a file-based tutorial and fails the test if it fails, times out, or produces no report.
        /// By default the process has no timeout; provide a finite timeout in seconds to limit it.
        /// </summary>
        public static void Run(string relativePath, double timeoutSeconds = double.PositiveInfinity) {
            if(double.IsNaN(timeoutSeconds) || timeoutSeconds < 0)
                throw new ArgumentOutOfRangeException(nameof(timeoutSeconds), "Timeout must be non-negative or positive infinity.");

            string source = FindSource(relativePath);
            string runDirectory = Path.Combine(Directory.GetCurrentDirectory(), "fba-reports");
            Directory.CreateDirectory(runDirectory);
            // All tests share one header and report directory, including tests in
            // separate runner processes. Keep staging and execution together.
            using var workspaceLock = LockWorkspace(runDirectory);
            string stagedSource = Path.Combine(runDirectory, Path.GetFileName(source));
            string text = File.ReadAllText(source);
            var include = new Regex(@"(?m)^[ \t]*#:include[ \t]+([^\r\n]+getbosspad\.cs)[ \t]*\r?$", RegexOptions.IgnoreCase);
            var matchInclude = include.Match(text);
            if(!matchInclude.Success)
                throw new InvalidOperationException("The FBA must include getbosspad.cs.");
            text = include.Replace(text, "#:include ./getbosspad.cs", 1);
            string relativeProject = Path.GetRelativePath(runDirectory, FindBoSSSpadProject(source));
            if(Path.IsPathRooted(relativeProject))
                throw new InvalidOperationException("The staged FBA and BoSSSpad project must be on the same drive for a relative reference.");
            string header = "#:property TargetFramework=net10.0\n" +
                "#:property PublishAot=false\n" +
                "#:property UseAppHost=false\n" +
                "#:project " + relativeProject.Replace('\\', '/') + "\n\n" +
                "// For precompiled packages, replace the project directive above with:\n" +
                "// #:package Paul.BoSSSpad.Internal@*-*\n\n" +
                "global using BoSSS.Application.BoSSSpad;\n" +
                "global using static BoSSS.Application.BoSSSpad.BoSSSshell;\n";

            string stagedHeader = Path.Combine(runDirectory, "getbosspad.cs");
            if(File.Exists(stagedHeader)) {
                if(!string.Equals(NormalizeLineEndings(File.ReadAllText(stagedHeader)), NormalizeLineEndings(header), StringComparison.Ordinal))
                    throw new InvalidOperationException("The existing fba-reports/getbosspad.cs differs from the test runner's generated header. Remove the old staged header before rerunning.");
            } else {
                File.WriteAllText(stagedHeader, header);
            }
            File.WriteAllText(stagedSource, text);

            var start = new ProcessStartInfo("dotnet") {
                WorkingDirectory = runDirectory,
                UseShellExecute = false,
                RedirectStandardOutput = true,
                RedirectStandardError = true
            };
            start.ArgumentList.Add("run");
            start.ArgumentList.Add("--file");
            start.ArgumentList.Add(stagedSource);
            start.ArgumentList.Add("--configuration");
#if DEBUG
            start.ArgumentList.Add("Debug");
#else
            start.ArgumentList.Add("Release");
#endif
            // The solution was built before the runner started; don't overwrite
            // assemblies already loaded by PublicTestRunner.
            start.ArgumentList.Add("-p:BuildProjectReferences=false");
            string report = Path.ChangeExtension(stagedSource, ".html");
            Console.WriteLine("FBA report: " + report);
            if(File.Exists(report)) File.Delete(report);
            using var process = Process.Start(start) ?? throw new InvalidOperationException("Unable to start dotnet.");
            var stdout = process.StandardOutput.ReadToEndAsync();
            var stderr = process.StandardError.ReadToEndAsync();
            bool timedOut = false;
            if(double.IsPositiveInfinity(timeoutSeconds)) {
                process.WaitForExit();
            } else {
                var stopwatch = Stopwatch.StartNew();
                while(true) {
                    double remainingMilliseconds = (timeoutSeconds - stopwatch.Elapsed.TotalSeconds) * 1000;
                    if(remainingMilliseconds <= 0) {
                        timedOut = true;
                        break;
                    }
                    int waitMilliseconds = (int)Math.Max(1, Math.Min(1000, Math.Ceiling(remainingMilliseconds)));
                    if(process.WaitForExit(waitMilliseconds))
                        break;
                }

                if(timedOut) {
                    try {
                        process.Kill(entireProcessTree: true);
                    } catch(InvalidOperationException) {
                        // The process exited between the timeout check and Kill.
                    }
                    process.WaitForExit();
                }
            }
            Console.Write(stdout.GetAwaiter().GetResult());
            Console.Error.Write(stderr.GetAwaiter().GetResult());
            if(timedOut)
                throw new TimeoutException($"FBA exceeded its {timeoutSeconds} second timeout. Report directory: {runDirectory}");
            Assert.AreEqual(0, process.ExitCode, "FBA failed. Report directory: " + runDirectory);
            Assert.IsTrue(File.Exists(report) && new FileInfo(report).Length > 0, "FBA HTML report missing or empty: " + report);
        }

        static string NormalizeLineEndings(string text) => text.Replace("\r\n", "\n").Replace('\r', '\n');

        static string FindBoSSSpadProject(string source) {
            foreach(string start in new[] { Directory.GetCurrentDirectory(), Path.GetDirectoryName(source) }) {
                for(var dir = new DirectoryInfo(start); dir != null; dir = dir.Parent) {
                    foreach(string prefix in new[] { "public/src/L4-application", "src/L4-application", "" }) {
                        string candidate = Path.Combine(dir.FullName, prefix, "BoSSSpad", "BoSSSpad.csproj");
                        if(File.Exists(candidate)) return Path.GetFullPath(candidate);
                    }
                }
            }
            throw new FileNotFoundException("The FBA test runner requires a BoSSS source checkout containing BoSSSpad.csproj.");
        }

        static FileStream LockWorkspace(string directory) {
            string path = Path.Combine(directory, ".fba-run.lock");
            while(true) {
                try {
                    return new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None);
                } catch(IOException) {
                    Thread.Sleep(250);
                }
            }
        }

        static string FindSource(string relativePath) {
            string fileName = Path.GetFileName(relativePath);
            if(File.Exists(relativePath)) return Path.GetFullPath(relativePath);
            for(var dir = new DirectoryInfo(Directory.GetCurrentDirectory()); dir != null; dir = dir.Parent) {
                string candidate = Path.Combine(dir.FullName, relativePath);
                if(File.Exists(candidate)) return candidate;
                candidate = Path.Combine(dir.FullName, "doc", "handbook", relativePath);
                if(File.Exists(candidate)) return candidate;
            }
            // Deployed test jobs flatten the files listed by NUnitFileToCopyHack.
            if(File.Exists(fileName)) return Path.GetFullPath(fileName);
            throw new FileNotFoundException("Cannot locate FBA tutorial " + relativePath);
        }
    }
}
