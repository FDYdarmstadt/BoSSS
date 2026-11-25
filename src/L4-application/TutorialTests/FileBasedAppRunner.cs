using System;
using System.Diagnostics;
using System.IO;
using System.Text.RegularExpressions;
using NUnit.Framework;

namespace BoSSS.Application.TutorialTests {

    /// <summary>Runs an FBA tutorial in a separate process and retains its report.</summary>
    public static class FileBasedAppRunner {
        static readonly TimeSpan Timeout = TimeSpan.FromMinutes(10);

        /// <summary>Runs a file-based tutorial and fails the test if it fails or produces no report.</summary>
        public static void Run(string relativePath) {
            string source = FindSource(relativePath);
            string runDirectory = Path.Combine(Directory.GetCurrentDirectory(), "fba-reports",
                Path.GetFileNameWithoutExtension(Path.GetFileNameWithoutExtension(source)) + "-" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(runDirectory);
            string stagedSource = Path.Combine(runDirectory, Path.GetFileName(source));
            string text = File.ReadAllText(source);
            var include = new Regex(@"(?m)^[ \t]*#:include[ \t]+([^\r\n]+getbosspad\.cs)[ \t]*\r?$", RegexOptions.IgnoreCase);
            var matchInclude = include.Match(text);
            if(!matchInclude.Success)
                throw new InvalidOperationException("The FBA must include getbosspad.cs.");
            string headerPath = Path.GetFullPath(Path.Combine(Path.GetDirectoryName(source), matchInclude.Groups[1].Value.Trim()));
            if(!File.Exists(headerPath)) {
                string deployedHeader = Path.Combine(Directory.GetCurrentDirectory(), "getbosspad.cs");
                if(!File.Exists(deployedHeader)) throw new FileNotFoundException("Cannot find the FBA's shared header.", headerPath);
                headerPath = deployedHeader;
            }
            string header = File.ReadAllText(headerPath);
            text = include.Replace(text, "#:include ./getbosspad.cs", 1);
            var project = new Regex(@"(?m)^(#:project\s+)([^\r\n]+)$", RegexOptions.IgnoreCase);
            if(project.IsMatch(header)) {
                header = project.Replace(header, match => {
                    string target = Path.GetFullPath(Path.Combine(Path.GetDirectoryName(headerPath), match.Groups[2].Value.Trim()));
                    if(!File.Exists(target))
                        throw new FileNotFoundException("The FBA's project reference requires a BoSSS source checkout.", target);
                    string relative = Path.GetRelativePath(runDirectory, target);
                    if(Path.IsPathRooted(relative))
                        throw new InvalidOperationException("The staged FBA and BoSSSpad project must be on the same drive for a relative reference.");
                    return match.Groups[1].Value + relative.Replace('\\', '/');
                });
            }

            File.WriteAllText(stagedSource, text);
            File.WriteAllText(Path.Combine(runDirectory, "getbosspad.cs"), header);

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
            using var process = Process.Start(start) ?? throw new InvalidOperationException("Unable to start dotnet.");
            var stdout = process.StandardOutput.ReadToEndAsync();
            var stderr = process.StandardError.ReadToEndAsync();
            bool completed = process.WaitForExit((int)Timeout.TotalMilliseconds);
            if(!completed) {
                process.Kill(entireProcessTree: true);
                process.WaitForExit();
            }
            Console.Write(stdout.GetAwaiter().GetResult());
            Console.Error.Write(stderr.GetAwaiter().GetResult());
            Assert.IsTrue(completed, "FBA timed out after " + Timeout + ". Report directory: " + runDirectory);
            Assert.AreEqual(0, process.ExitCode, "FBA failed. Report directory: " + runDirectory);
            Assert.IsTrue(File.Exists(report) && new FileInfo(report).Length > 0, "FBA HTML report missing or empty: " + report);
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
