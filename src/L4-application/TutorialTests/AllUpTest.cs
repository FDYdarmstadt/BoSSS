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

using BoSSS.Application.BoSSSpad;
using ilPSP;
using ilPSP.Connectors.Matlab;
using MPI.Wrappers;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Threading;

namespace BoSSS.Application.TutorialTests {

    /// <summary>
    /// Runs all the worksheets contained in the BoSSS handbook.
    /// </summary>
    [TestFixture]
    [NUnitNumThreads(1)]
    static public class AllUpTest {

        

        internal static string DirectoryOffset = "";

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("InitialValues/InitialValues.ipynb")]
        [Test]
        static public void Run__InitialValues() {
            RunWorksheet("InitialValues/InitialValues.ipynb");
        }

        [NUnitFileToCopyHack("InitialValues/InitialValues.fba.cs")]
        [Test]
        static public void Run__InitialValues_fba() => RunWorksheet("InitialValues.fba.cs");


        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("quickStartCNS/IsentropicVortex.ipynb")]
        [Test]
        static public void Run__IsentropicVortex() {
            RunWorksheet("quickStartCNS/IsentropicVortex.ipynb");
        }

        [NUnitFileToCopyHack("quickStartCNS/IsentropicVortex.fba.cs")]
        [Test]
        static public void Run__IsentropicVortex_fba() => RunWorksheet("IsentropicVortex.fba.cs");
      

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("shortTutorialMatlab/tutorialMatlab.ipynb")]
        [Test]
        static public void Run__tutorialMatlab() {
            RunWorksheet("shortTutorialMatlab/tutorialMatlab.ipynb");
        }

        [NUnitFileToCopyHack("shortTutorialMatlab/tutorialMatlab.fba.cs")]
        [Test]
        static public void Run__tutorialMatlab_fba() => RunWorksheet("tutorialMatlab.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("ue2Basics/ue2Basics.ipynb")]
        [Test]
        static public void Run__ue2Basics() {
            //--test=BoSSS.Application.TutorialTests.AllUpTest.Run__ue2Basics
            RunWorksheet("ue2Basics/ue2Basics.ipynb");
        }

        [NUnitFileToCopyHack("ue2Basics/ue2Basics.fba.cs")]
        [Test]
        static public void Run__ue2Basics_fba() => RunWorksheet("ue2Basics.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("WeakVsSuperweak/WeakVsSuperweak.ipynb")]
        [Test]
        static public void Run__WeakVsSuperweak() {
            //--test=BoSSS.Application.TutorialTests.AllUpTest.WeakVsSuperweak
            RunWorksheet("WeakVsSuperweak/WeakVsSuperweak.ipynb");
        }

        [NUnitFileToCopyHack("WeakVsSuperweak/WeakVsSuperweak.fba.cs")]
        [Test]
        static public void Run__WeakVsSuperweak_fba() => RunWorksheet("WeakVsSuperweak.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("CsharpAndBoSSSpad/CsharpAndBoSSSpad.ipynb")]
        [Test]
        static public void Run__CsharpAndBoSSSpad() {
            // --test=BoSSS.Application.TutorialTests.AllUpTest.Run__CsharpAndBoSSSpad
            RunWorksheet("CsharpAndBoSSSpad/CsharpAndBoSSSpad.ipynb");
        }

        [NUnitFileToCopyHack("CsharpAndBoSSSpad/CsharpAndBoSSSpad.fba.cs")]
        [Test]
        static public void Run__CsharpAndBoSSSpad_fba() => RunWorksheet("CsharpAndBoSSSpad.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("SpatialOperatorNexpTimeInt/SpatialOperatorNexpTimeInt.ipynb")]
        [Test]
        static public void Run__SpatialOperatorNexpTimeInt() {
            RunWorksheet("SpatialOperatorNexpTimeInt/SpatialOperatorNexpTimeInt.ipynb");
        }

        [NUnitFileToCopyHack("SpatialOperatorNexpTimeInt/SpatialOperatorNexpTimeInt.fba.cs")]
        [Test]
        static public void Run__SpatialOperatorNexpTimeInt_fba() => RunWorksheet("SpatialOperatorNexpTimeInt.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("ue5NumFluxConv/ue5NumFluxConv.ipynb")]
        [Test]
        static public void Run__ue5NumFluxConv() {
            RunWorksheet("ue5NumFluxConv/ue5NumFluxConv.ipynb");
        }

        [NUnitFileToCopyHack("ue5NumFluxConv/ue5NumFluxConv.fba.cs")]
        [Test]
        static public void Run__ue5NumFluxConv_fba() => RunWorksheet("ue5NumFluxConv.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("HeatEquationSolver/HeatEquationSolver.ipynb")]
        [Test]
        static public void Run__HeatEquationSolver() {
            RunWorksheet("HeatEquationSolver/HeatEquationSolver.ipynb");
        }

        [NUnitFileToCopyHack("HeatEquationSolver/HeatEquationSolver.fba.cs")]
        [Test]
        static public void Run__HeatEquationSolver_fba() => RunWorksheet("HeatEquationSolver.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("ue6ScalarConvStability/ue6ScalarConvStability.ipynb")]
        [Test]
        static public void Run__ue6ScalarConvStability() {
            RunWorksheet("ue6ScalarConvStability/ue6ScalarConvStability.ipynb");
        }

        [NUnitFileToCopyHack("ue6ScalarConvStability/ue6ScalarConvStability.fba.cs")]
        [Test]
        static public void Run__ue6ScalarConvStability_fba() => RunWorksheet("ue6ScalarConvStability.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("tutorial9-SIP/sip.ipynb")]
        [Test]
        static public void Run__sip() {
            RunWorksheet("tutorial9-SIP/sip.ipynb");
        }

        [NUnitFileToCopyHack("tutorial9-SIP/sip.fba.cs")]
        [Test]
        static public void Run__sip_fba() => RunWorksheet("sip.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("tutorial10-PoissonSystem/Poisson.ipynb")]
        [Test]
        static public void Run__Poisson() {
            // --test=BoSSS.Application.TutorialTests.AllUpTest.Run__Poisson
            RunWorksheet("tutorial10-PoissonSystem/Poisson.ipynb");
        }

        [NUnitFileToCopyHack("tutorial10-PoissonSystem/Poisson.fba.cs")]
        [Test]
        static public void Run__Poisson_fba() => RunWorksheet("Poisson.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("tutorial11-Stokes/StokesEq.ipynb")]
        [Test]
        static public void Run__StokesEq() {
            RunWorksheet("tutorial11-Stokes/StokesEq.ipynb");
        }

        [NUnitFileToCopyHack("tutorial11-Stokes/StokesEq.fba.cs")]
        [Test]
        static public void Run__StokesEq_fba() => RunWorksheet("StokesEq.fba.cs");

         /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("tutorial12-LinearSolvers/LinearSolverTutorial.ipynb")]
        [Test]
        static public void Run__LinearSolverTutorial() {
            WorkflowMgmTestUtils.DeleteDatabase("SipPoissonLinearSolverTutorial2");
            WorkflowMgmTestUtils.DeleteDeployments("SipPoissonLinearSolverTutorial2*");
            RunWorksheet("tutorial12-LinearSolvers/LinearSolverTutorial.ipynb");
        }

        [NUnitFileToCopyHack("tutorial12-LinearSolvers/LinearSolverTutorial.fba.cs")]
        [Test]
        static public void Run__LinearSolverTutorial_fba() => RunWorksheet("LinearSolverTutorial.fba.cs");

        /// <summary> Testing of respective worksheet. </summary>
        [NUnitFileToCopyHack("XDGagglomeration/XDGagglomeration.ipynb")]
        [Test]
        static public void Run__XDGagglomeration() {
            RunWorksheet("XDGagglomeration/XDGagglomeration.ipynb");
        }

        [NUnitFileToCopyHack("XDGagglomeration/XDGagglomeration.fba.cs")]
        [Test]
        static public void Run__XDGagglomeration_fba() => RunWorksheet("XDGagglomeration.fba.cs");

        /// <summary>Runs a file-based app through the tutorial test runner.</summary>
        [NUnitFileToCopyHack("FileBasedApps/hello.fba.cs")]
        [Test]
        static public void Run__FileBasedApp() {
            RunWorksheet("public/doc/handbook/FileBasedApps/hello.fba.cs");
        }

        /// <summary>
        /// Runs some worksheet contained in the BoSSS handbook.
        /// </summary>
        static public void RunWorksheet(string NotebookPartialPath) {
            if(NotebookPartialPath.EndsWith(".fba.cs", StringComparison.OrdinalIgnoreCase))
                FileBasedAppRunner.Run(NotebookPartialPath, timeoutSeconds: double.PositiveInfinity);
            else
                using(new NotebookRunner(NotebookPartialPath, DirectoryOffset, false)) { }
        }

    }

    /// <summary>
    /// Runs some Jupyter Notebook or old BoSSS worksheet (.bws, .tex) as a test.
    /// </summary>
    public class NotebookRunner : IDisposable {

        /// <summary>
        /// 
        /// </summary>
        public NotebookRunner(string __NotebookPartialPath, string __DirectoryOffset, bool __allowErrors) {
            NotebookPartialPath = __NotebookPartialPath;
            DirectoryOffset = __DirectoryOffset;
            RunWorksheet(__allowErrors);
        }

        /// <summary>
        /// %
        /// </summary>
        public void Dispose() {
            OneTimeTearDown();
        }

        /// <summary>
        /// see https://docs.microsoft.com/en-us/dotnet/standard/garbage-collection/implementing-dispose
        /// </summary>
        protected virtual void Dispose(bool disposing) {
            this.Dispose();
        }


        string NotebookPartialPath;
        string DirectoryOffset;

        /// <summary>
        /// Runs some worksheet contained in the BoSSS handbook.
        /// </summary>
        void RunWorksheet(bool allowErrors) {

            // locate script
            string TexFileName = NotebookPartialPath.Split(new[] { '/', '\\' }, StringSplitOptions.RemoveEmptyEntries).Last();
            string WorksheetName;
            if (!File.Exists(TexFileName)) {
                Console.WriteLine($"Must search for file {TexFileName} ({NotebookPartialPath})");
                WorksheetName = LocateFile(NotebookPartialPath).Single();
            } else {
                Console.WriteLine($"Found File {TexFileName} ({NotebookPartialPath}) in current directory.");
                WorksheetName = TexFileName;
            }

            Assert.IsTrue(File.Exists(WorksheetName), "unable to find source: " + WorksheetName);

            if(Directory.GetFiles(Path.GetDirectoryName(Path.GetFullPath(WorksheetName)), Path.GetFileName(typeof(BoSSSpadMain).Assembly.Location)).Length <= 0) {
                typeof(BoSSSpadMain).Assembly.DeployAt(new DirectoryInfo(Path.GetDirectoryName(Path.GetFullPath(WorksheetName))));
            }



            // start the minibatchprocessor which is used internally
            OneTimeSetUp();

            //BoSSSpad.Job.UndocumentedSuperHack = true;
            //BoSSSpad.ReadEvalPrintLoop.WriteFullExceptionInfo = true;
            
            try {
                // run test:
                string mode;
                if(Path.GetExtension(WorksheetName).Equals(".tex", StringComparison.InvariantCultureIgnoreCase))
                    mode = "--texbatch";
                else
                    mode = "--JupyterBatch";

                
                ErrCount = BoSSS.Application.BoSSSpad.BoSSSpadMain.Main(new string[] { mode, WorksheetName });

                Console.WriteLine("TutorialTests.exe: finished '{0}', error count is {1}.", WorksheetName, ErrCount);
                if(!allowErrors)
                    Assert.LessOrEqual(ErrCount, 0, "Found " + ErrCount + " errors in worksheet: " + WorksheetName + " (negative numbers may indicate file-not-found, etc.).");
                Assert.IsTrue(ErrCount >= 0, "Fatal return code: " + ErrCount + " in worksheet: " + WorksheetName + " (negative numbers may indicate file-not-found, etc.)."); // fail only on negative numbers (file-not-found, something completely off)
            } finally {
                // shutting down the local mini batch processor:
                OneTimeTearDown();
            }
        }

        /// <summary>
        /// return value from BoSSSpad 
        /// </summary>
        public int ErrCount {
            get; private set;
        }


        string[] LocateFile(string PartialPath) {
            DirectoryInfo repoRoot;
            if(!DirectoryOffset.IsEmptyOrWhite())
                repoRoot = new DirectoryInfo(DirectoryOffset);
            else
                repoRoot = new DirectoryInfo(Directory.GetCurrentDirectory());

            Console.WriteLine($"Root directory of repository set as: {repoRoot.FullName} (DirectoryOffset = {DirectoryOffset ?? "NULL"})");

            // if we get here, we probably have access to the repository root directory.
            string[] r = LocateFileRecursive("", repoRoot, PartialPath);
            if (r == null || r.Length <= 0) {
                throw new IOException("unable to find file '" + PartialPath + "'");
            }

            return r;
        }


        static string[] LocateFileRecursive(string RelPath, DirectoryInfo absPath, string SomeFileName) {
            List<string> ret = new List<string>();

            string _SomeFileName = "*" + SomeFileName;
            
            foreach (var f in absPath.GetFiles()) {
                string RelName = RelPath + f.Name;

                if (RelName.EndsWith(SomeFileName))
                    ret.Add(f.FullName);
                else if (SomeFileName.WildcardMatch(RelName))
                    ret.Add(f.FullName);
                else if (_SomeFileName.WildcardMatch(RelName))
                    ret.Add(f.FullName);

            }

            foreach (var d in absPath.GetDirectories()) {
                ret.AddRange(LocateFileRecursive(RelPath + d.Name + "/", d, SomeFileName));
            }


            return ret.ToArray();
        }

        bool killBatch;

        /// <summary>
        /// Finalization.
        /// </summary>
        void OneTimeTearDown() {
            
            if (killBatch) {
                Console.WriteLine("Must ... finish ... ...  MiniBatchProcessor ... ");
                Console.Out.Flush();

                // try to terminate batch processor, if still running:
                int timeoucount = 0;
                while (MiniBatchProcessor.Server.GetIsRunning(null)) {
                    Console.WriteLine("Terminating MiniBatchProcessor...");
                    MiniBatchProcessor.Server.SendTerminationSignal(TimeOutInSeconds: -1);
                    if(timeoucount > 0)
                        Thread.Sleep(10000);

                    timeoucount++;
                    if (timeoucount > 100) {
                        Assert.Fail("Unable to kill MiniBatchProcessor - server");
                    }
                }

                Console.WriteLine("MiniBatchProcessor terminated.");
            }
        }

        /// <summary>
        /// Init.
        /// </summary>
        void OneTimeSetUp() {
            /*
            Console.WriteLine("OneTimeSetup: starting 'MiniBatchProcessor'...");
            bool r = MiniBatchProcessor.Server.StartIfNotRunning(RunExternal: false, Reset: true);
            if(r)
                Console.WriteLine("started within this process.");
            else
                Console.WriteLine("already running.");
            
            killBatch = r;
            */
        }

    }

}
