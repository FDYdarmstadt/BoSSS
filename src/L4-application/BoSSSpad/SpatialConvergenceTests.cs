using BoSSS.Application.SipPoisson;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using BoSSS.Solution.Control;
using BoSSS.Solution.Gnuplot;
using BoSSS.Solution.Statistic;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using NUnit.Framework;
using System;
using System.IO;
using System.Linq;

namespace BoSSS.Application.BoSSSpad {

    /// <summary>
    /// Tests for <see cref="SpatialConvergenceExtensions.SpatialConvergence(System.Collections.Generic.IEnumerable{ISessionInfo}, bool, string[], NormType[], bool, bool, Func{ISessionInfo, ITimestepInfo}, string[])"/>
    /// (project `.agent/kummer/spatial-convergence-refact`, Milestone 5), on a small Poisson study (<see cref="SipPoissonMain"/>) in a temporary database.
    /// </summary>
    [TestFixture]
    [NUnitNumThreads(1)]
    static public class SpatialConvergenceTests {

        /// <summary>
        /// Poisson problem on the unit square, exact solution $T = \sin(\pi x) \sin(\pi y)$ (given as serializable formula), homogeneous Dirichlet boundary.
        /// </summary>
        static SipControl Control(int res, int deg, string dbPath) {
            var C = new SipControl();
            C.ProjectName = "SpatialConvergenceTest";
            C.SessionName = $"res{res}-p{deg}";
            C.SetDGdegree(deg);
            // ΔT = RHS (sign convention of SipPoissonMain, cf. SipHardcodedControl.TestCartesian1)
            C.InitialValues.Add("RHS", new Formula("X => -2.0*Math.PI*Math.PI*Math.Sin(Math.PI*X[0])*Math.Sin(Math.PI*X[1])"));
            C.ExactSolutions.Add("T", new Formula("X => Math.Sin(Math.PI*X[0])*Math.Sin(Math.PI*X[1])"));

            C.GridFunc = delegate () {
                double[] nodes = GenericBlas.Linspace(0, 1, res + 1);
                var grd = Grid2D.Cartesian2DGrid(nodes, nodes);
                grd.EdgeTagNames.Add(1, BoundaryType.Dirichlet.ToString());
                grd.DefineEdgeTags((double[] X) => (byte)1);
                return grd;
            };
            C.AddBoundaryValue(BoundaryType.Dirichlet.ToString());
            C.LinearSolver = LinearSolverCode.direct_pardiso.GetConfig();

            C.DbPath = dbPath;
            C.savetodb = true;
            return C;
        }

        static double Slope(Plot2Ddata p, string groupNamePrefix) {
            var g = p.dataGroups.Single(gg => gg.Name.StartsWith(groupNamePrefix));
            return g.Abscissas.LogLogRegression(g.Values).Slope;
        }

        /// <summary>
        /// One-call convergence study: exact-solution and experimental (embedded, automatically selected) mode,
        /// per-field norms, single plot vs. multiplot, argument checks.
        /// </summary>
        [Test]
        static public void SpatialConvergence_SipPoisson() {
            string dbPath = Path.Combine(Directory.GetCurrentDirectory(), "SpatialConvergenceTest_db_" + DateTime.Now.ToString("MMMdd_HHmmss"));
            csMPI.Raw.Comm_Rank(csMPI.Raw._COMM.WORLD, out int rank);
            if(rank == 0) {
                var db0 = DatabaseInfo.CreateOrOpen(dbPath);
                DatabaseInfo.Close(db0);
            }
            csMPI.Raw.Barrier(csMPI.Raw._COMM.WORLD);

            try {
                const int deg = 2;
                foreach(int res in new[] { 4, 8, 16, 32 }) {
                    using(var solver = new SipPoissonMain()) {
                        solver.Init(Control(res, deg, dbPath));
                        solver.RunSolverMode();
                    }
                }

                var db = DatabaseInfo.CreateOrOpen(dbPath);
                var sessions = db.Sessions.ToArray();
                Assert.AreEqual(4, sessions.Length, "number of sessions");

                // (a) default: exact solution from the control object
                var pA = sessions.SpatialConvergence("T");
                Assert.AreEqual(1, pA.Length);
                var groupA = pA[0, 0].dataGroups.Single();
                Console.WriteLine("(a) " + groupA.Name);
                StringAssert.Contains("exact", groupA.Name, "error against exact solution expected");
                Assert.AreEqual(4, groupA.Abscissas.Length, "exact solution: all 4 meshes expected");
                double slopeA = Slope(pA[0, 0], "T, p=2");
                Assert.GreaterOrEqual(slopeA, deg + 0.8, "slope against exact solution");

                // (b) experimental, automatic method -> embedded (nested Cartesian meshes)
                var pB = sessions.SpatialConvergence(fieldNames: new[] { "T" }, norms: new[] { NormType.L2 }, useExactSolution: false);
                var groupB = pB[0, 0].dataGroups.Single();
                Console.WriteLine("(b) " + groupB.Name);
                StringAssert.Contains("L2_embedded", groupB.Name, "automatic norm on nested meshes should select the embedded comparison");
                Assert.AreEqual(3, groupB.Abscissas.Length, "experimental: finest mesh is the reference");
                Assert.GreaterOrEqual(Slope(pB[0, 0], "T, p=2"), deg + 0.8, "experimental slope");

                // (c) explicit approximate norm: for conventional DG, the quadrature is on the coarse mesh, where the fine field is only piecewise polynomial;
                //     therefore, on nested meshes, the values differ slightly from the (exact) embedded ones (a few percent); only the convergence rate is checked
                var pC = sessions.SpatialConvergence(fieldNames: new[] { "T" }, norms: new[] { NormType.L2_approximate }, useExactSolution: false);
                var groupC = pC[0, 0].dataGroups.Single();
                Console.WriteLine("(c) " + groupC.Name + ", embedded/approximate: " + groupB.Values.Select((v, i) => (v / groupC.Values[i]).ToString("0.0000")).ToConcatString("", ", ", ""));
                StringAssert.Contains("L2_approximate", groupC.Name);
                Assert.GreaterOrEqual(Slope(pC[0, 0], "T, p=2"), deg + 0.8, "experimental slope, approximate");

                // (d) several fields, different norms, single plot
                var pD = sessions.SpatialConvergence(useMultiplot: false, fieldNames: new[] { "T", "Error" }, norms: new[] { NormType.H1, NormType.L2 }, useExactSolution: false);
                Assert.AreEqual(1, pD.Length, "single plot expected");
                Console.WriteLine("(d) " + pD[0, 0].dataGroups.Select(g => g.Name).ToConcatString("", "; ", ""));
                Assert.AreEqual(2, pD[0, 0].dataGroups.Length, "two curves expected");
                StringAssert.Contains("H1_embedded", pD[0, 0].dataGroups[0].Name);
                Assert.GreaterOrEqual(Slope(pD[0, 0], "T, p=2"), deg - 0.2, "H1 slope");

                // (e) all common fields, multiplot
                var pE = sessions.SpatialConvergence();
                int nPlots = 0;
                foreach(var p in pE)
                    if(p != null)
                        nPlots++;
                Console.WriteLine($"(e) {pE.GetLength(0)}x{pE.GetLength(1)} plots: " + pE.Cast<Plot2Ddata>().Where(p => p != null).Select(p => p.Title).ToConcatString("", ", ", ""));
                Assert.GreaterOrEqual(nPlots, 2, "several fields expected");

                // (f) argument checks
                Assert.Throws<ArgumentException>(() => sessions.SpatialConvergence(fieldNames: new[] { "T" }, norms: new[] { NormType.L2, NormType.H1 }), "norm array length mismatch");
                Assert.Throws<ArgumentException>(() => sessions.SpatialConvergence("NoSuchField"), "unknown field");

                // (g) too few resolutions for experimental convergence: skipped, empty plot
                var pG = sessions.Take(2).SpatialConvergence(fieldNames: new[] { "T" }, useExactSolution: false);
                Assert.AreEqual(0, pG[0, 0].dataGroups.Length, "group with 2 resolutions must be skipped in experimental mode");

                DatabaseInfo.Close(db);
            } finally {
                csMPI.Raw.Barrier(csMPI.Raw._COMM.WORLD);
                if(rank == 0) {
                    try {
                        Directory.Delete(dbPath, true);
                    } catch(Exception e) {
                        Console.WriteLine($"Unable to delete test database {dbPath}: {e.Message}");
                    }
                }
                csMPI.Raw.Barrier(csMPI.Raw._COMM.WORLD);
            }
        }
    }
}
