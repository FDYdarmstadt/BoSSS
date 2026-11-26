using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;

namespace BoSSS.Application.XDGTest {

    /// <summary>
    /// Tests of the norms used for spatial convergence studies with XDG fields
    /// (<see cref="DGFieldComparison"/>, <see cref="DGField_Norms"/>; project `.agent/kummer/spatial-convergence-refact`, Milestone 1).
    ///
    /// Setup: nested Cartesian meshes on $[-1,1]^2$, two species separated by the straight, tilted interface
    /// $\varphi = x + 0.3 y - 0.2 = 0$ (species A: $ \varphi < 0 $, $|A| = 2.4$, $|B| = 1.6$).
    /// Since the interface is exactly represented by a level-set of degree 1, all meshes share the same interface
    /// and the cut-cell quadrature is exact for polynomials; therefore, the embedded and the approximate comparison
    /// must evaluate the same integrals.
    /// </summary>
    [TestFixture]
    public static class ConvergenceNormTests {

        const double AreaA = 2.4, AreaB = 1.6;

        static double Phi(double[] X) => X[0] + 0.3 * X[1] - 0.2;

        static double uA(double[] X) => Math.Sin(2 * X[0]) * Math.Cos(X[1]) + 1.0;
        static double uB(double[] X) => X[0] * X[0] * X[1] + Math.Exp(0.5 * X[1]) + 2.0;

        /// <summary>
        /// MPI-parallel runs: the comparison of fields on different meshes requires that a fine cell and the coarse cell which contains it
        /// are on the same MPI rank (otherwise, a <see cref="NotSupportedException"/> is thrown on all ranks).
        /// Therefore, the cells are distributed by columns $[x_i, x_{i+1}]$ of a common (coarsest) mesh with nodes <paramref name="columnNodes"/>,
        /// according to the $x$-coordinate of the cell center; this is consistent for all meshes which are nested in that mesh.
        /// </summary>
        static GridCommons DistributeByColumns(GridCommons grd, double[] columnNodes) {
            int size = grd.Size;
            if(size <= 1)
                return grd;
            int nCol = columnNodes.Length - 1;
            int J = grd.NoOfUpdateCells;
            int[] part = new int[J];
            for(int j = 0; j < J; j++) {
                var T = grd.Cells[j].TransformationParams;
                int NN = T.GetLength(0);
                double xc = 0;
                for(int nn = 0; nn < NN; nn++)
                    xc += T[nn, 0];
                xc /= NN;
                int iCol = 0;
                while(iCol < nCol - 1 && xc >= columnNodes[iCol + 1])
                    iCol++;
                part[j] = (iCol * size) / nCol;
            }
            grd.RedistributeGrid(part);
            return grd;
        }

        /// <summary>
        /// Cartesian mesh with <paramref name="res"/> x <paramref name="res"/> cells, level-set tracker (species A, B) and an XDG basis of degree <paramref name="p"/>;
        /// in MPI-parallel runs, the cells are distributed consistently with the coarsest mesh, which has <paramref name="resCoarsest"/> x <paramref name="resCoarsest"/> cells
        /// (<see cref="DistributeByColumns"/>).
        /// </summary>
        static XDGBasis CreateXDGSpace(int res, int p, int resCoarsest) {
            var Nodes = GenericBlas.Linspace(-1, 1, res + 1);
            GridCommons grd = Grid2D.Cartesian2DGrid(Nodes, Nodes);
            DistributeByColumns(grd, GenericBlas.Linspace(-1, 1, resCoarsest + 1));
            var gdat = grd.GridData;
            var phi = new LevelSet(new Basis(gdat, 1), "Phi");
            phi.ProjectField((Func<double[], double>)Phi);
            var trk = new LevelSetTracker(gdat, CutCellQuadratureMethod.Saye, 1, new[] { "A", "B" }, phi);
            trk.UpdateTracker(0.0);
            return new XDGBasis(trk, p);
        }

        static XDGField ProjectTestField(XDGBasis b, string name) {
            var u = new XDGField(b, name);
            u.GetSpeciesShadowField("A").ProjectField((Func<double[], double>)uA);
            u.GetSpeciesShadowField("B").ProjectField((Func<double[], double>)uB);
            return u;
        }

        /// <summary>
        /// Embedded and approximate comparison (<see cref="DGFieldComparison.ComputeErrors(IList{IEnumerable{DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]}, NormType[])"/>)
        /// of XDG fields on three nested meshes must yield the same errors in the L2, L2-without-mean and H1 norm
        /// (one call, with a different norm per field).
        /// </summary>
        [Test]
        public static void XDG_EmbeddedVsApproximate([Values(1, 2)] int p) {
            int[] resS = new[] { 4, 8, 16 };

            // three copies of the same field, one per norm
            string[] names = new[] { "uL2", "uL2noMean", "uH1" };
            var fields = new List<IEnumerable<DGField>>();
            foreach(int res in resS) {
                var b = CreateXDGSpace(res, p, resS[0]);
                fields.Add(names.Select(n => (DGField)ProjectTestField(b, n)).ToArray());
            }

            var normsEmb = new[] { NormType.L2_embedded, NormType.L2noMean_embedded, NormType.H1_embedded };
            var normsApx = new[] { NormType.L2_approximate, NormType.L2noMean_approximate, NormType.H1_approximate };

            DGFieldComparison.ComputeErrors(fields, out var hEmb, out var dofEmb, out var errEmb, normsEmb);
            DGFieldComparison.ComputeErrors(fields, out var hApx, out var dofApx, out var errApx, normsApx);

            for(int iLevel = 0; iLevel < resS.Length - 1; iLevel++) {
                Assert.AreEqual(hEmb[iLevel], hApx[iLevel], 1.0e-14, "mesh size mismatch between embedded and approximate");
            }

            for(int i = 0; i < names.Length; i++) {
                double[] eE = errEmb[names[i]], eA = errApx[names[i]];
                Console.WriteLine($"p = {p}, {names[i]}: embedded ({normsEmb[i]}) = [{eE.ToConcatString("", ", ", "")}], approximate ({normsApx[i]}) = [{eA.ToConcatString("", ", ", "")}]; DOFs = [{dofEmb[names[i]].ToConcatString("", ", ", "")}] / [{dofApx[names[i]].ToConcatString("", ", ", "")}]");

                for(int iLevel = 0; iLevel < eE.Length; iLevel++) {
                    Assert.IsTrue(eE[iLevel] > 0 && eA[iLevel] > 0, $"{names[i]}, level {iLevel}: error must be positive");
                    double relDiff = Math.Abs(eE[iLevel] - eA[iLevel]) / eE[iLevel];
                    Assert.LessOrEqual(relDiff, 1.0e-8, $"{names[i]}, level {iLevel}: embedded ({eE[iLevel]}) and approximate ({eA[iLevel]}) differ (rel. {relDiff}).");
                }
                for(int iLevel = 1; iLevel < eE.Length; iLevel++) {
                    Assert.Less(eE[iLevel], eE[iLevel - 1], $"{names[i]}: error does not decrease with mesh refinement.");
                }
                Assert.AreEqual(dofEmb[names[i]], dofApx[names[i]], "DOF count mismatch between embedded and approximate");
            }

            // the L2noMean error can never be larger than the L2 error
            for(int iLevel = 0; iLevel < resS.Length - 1; iLevel++) {
                Assert.LessOrEqual(errEmb["uL2noMean"][iLevel], errEmb["uL2"][iLevel] * (1 + 1e-12));
                Assert.LessOrEqual(errEmb["uL2"][iLevel], errEmb["uH1"][iLevel] * (1 + 1e-12));
            }
        }

        /// <summary>
        /// Geometric nestedness test <see cref="MeshNesting.AreNested"/>, which selects the embedded or approximate comparison
        /// for the method-automatic norms (<see cref="NormType.L2"/> etc.).
        /// </summary>
        [Test]
        public static void AreNestedTest() {
            var coarseNodes = GenericBlas.Linspace(-1, 1, 5);
            // MPI-parallel runs: all meshes are distributed by the columns of the coarse mesh (`DistributeByColumns`)
            GridData Cart(double[] x, double[] y, CellType type = CellType.Square_Linear, double[] columnNodes = null) {
                var grd = Grid2D.Cartesian2DGrid(x, y, type: type);
                return DistributeByColumns(grd, columnNodes ?? coarseNodes).GridData;
            }
            double[] Refine(double[] nodes) {
                var r = new List<double>();
                for(int i = 0; i < nodes.Length - 1; i++) {
                    r.Add(nodes[i]);
                    r.Add(0.5 * (nodes[i] + nodes[i + 1]));
                }
                r.Add(nodes.Last());
                return r.ToArray();
            }

            var coarse = Cart(coarseNodes, coarseNodes);

            // nested: uniform refinement (factor 2 and 4)
            Assert.IsTrue(MeshNesting.AreNested(Cart(Refine(coarseNodes), Refine(coarseNodes)), coarse), "uniform refinement (x2)");
            Assert.IsTrue(MeshNesting.AreNested(Cart(Refine(Refine(coarseNodes)), Refine(coarseNodes)), coarse), "anisotropic refinement (x4, x2)");

            // nested: non-uniform coarse mesh, refined
            double[] nonUni = new[] { -1.0, -0.3, 0.2, 1.0 };
            Assert.IsTrue(MeshNesting.AreNested(Cart(Refine(nonUni), Refine(nonUni), columnNodes: nonUni), Cart(nonUni, nonUni, columnNodes: nonUni)), "non-uniform mesh, refined");

            // identical meshes are nested
            Assert.IsTrue(MeshNesting.AreNested(Cart(coarseNodes, coarseNodes), coarse), "identical meshes");

            // not nested: 3 vs 4 cells per direction
            var three = GenericBlas.Linspace(-1, 1, 4);
            Assert.IsFalse(MeshNesting.AreNested(Cart(Refine(three), Refine(three)), coarse), "6 vs 4 cells per direction");

            // not nested: shifted nodes
            var shifted = Refine(coarseNodes).Select((x, i) => (i > 0 && i < 2 * (coarseNodes.Length - 1)) ? x + 0.05 : x).ToArray();
            Assert.IsFalse(MeshNesting.AreNested(Cart(shifted, shifted), coarse), "shifted inner nodes");

            // not nested: slightly perturbed node (near-nested; must be detected)
            var perturbed = Refine(coarseNodes).CloneAs();
            perturbed[2] += 1.0e-6; // a node of the coarse mesh
            Assert.IsFalse(MeshNesting.AreNested(Cart(perturbed, Refine(coarseNodes)), coarse), "perturbed coarse node");

            // not nested: different domain
            var larger = GenericBlas.Linspace(-1, 1.5, 11);
            // (fine cells outside of the coarse mesh: in an MPI-parallel run, this cannot be distinguished from a different distribution of the meshes,
            // therefore, an exception is thrown on all ranks)
            if(coarse.MpiSize > 1)
                Assert.Throws<NotSupportedException>(() => MeshNesting.AreNested(Cart(larger, Refine(coarseNodes)), coarse), "larger domain, MPI-parallel");
            else
                Assert.IsFalse(MeshNesting.AreNested(Cart(larger, Refine(coarseNodes)), coarse), "larger domain");
            var smaller = GenericBlas.Linspace(-1, 0.5, 7);
            Assert.IsFalse(MeshNesting.AreNested(Cart(smaller, Refine(coarseNodes)), coarse), "smaller domain");

            // conservative: cells with non-linear geometry representation (curved type) are rejected, even if geometrically straight
            Assert.IsFalse(MeshNesting.AreNested(Cart(Refine(coarseNodes), Refine(coarseNodes), type: CellType.Square_9), Cart(coarseNodes, coarseNodes, type: CellType.Square_9)), "curved cell type");

            // (simplex meshes: not tested yet, no simple generator for nested triangle meshes at hand)
        }

        /// <summary>
        /// Regression test for the approximate comparison of conventional DG fields on **non-nested** meshes
        /// (quadrature on the coarse mesh, see <see cref="DGField_Norms.L2Distance(ConventionalDGField, ConventionalDGField, bool, Foundation.Quadrature.CellQuadratureScheme)"/>);
        /// the reference values were computed with the implementation before the refactoring (commit 5287aeeb97) and must be reproduced up to round-off.
        /// </summary>
        [Test]
        public static void DG_Approximate_NonNested_Regression() {
            int p = 2;
            int[] resS = new[] { 5, 7, 11, 23 };
            string[] names = new[] { "uL2", "uL2noMean", "uH1" };
            var norms = new[] { NormType.L2_approximate, NormType.L2noMean_approximate, NormType.H1_approximate };

            var fields = new List<IEnumerable<DGField>>();
            foreach(int res in resS) {
                var Nodes = GenericBlas.Linspace(-1, 1, res + 1);
                var gdat = Grid2D.Cartesian2DGrid(Nodes, Nodes).GridData;
                var b = new Basis(gdat, p);
                fields.Add(names.Select(delegate (string n) {
                    var u = new SinglePhaseField(b, n);
                    u.ProjectField((Func<double[], double>)uA);
                    if(res == resS.Last())
                        u.AccConstant(0.1); // offset on the reference mesh, removed by the L2noMean norm
                    return (DGField)u;
                }).ToArray());
            }

            // MPI-parallel run: the meshes are not nested, so they cannot be distributed consistently across the MPI ranks;
            // in this case, the comparison must fail with an exception on **all** ranks (not on some of them, which would cause a deadlock)
            int mpiSize = ((GridData)fields[0].First().GridDat).MpiSize;
            double[] hS = null;
            Dictionary<string, long[]> dofS = null;
            Dictionary<string, double[]> errS = null;
            bool caught = false;
            try {
                DGFieldComparison.ComputeErrors(fields, out hS, out dofS, out errS, norms);
            } catch(NotSupportedException e) when(mpiSize > 1) {
                Console.WriteLine("MPI-parallel run, non-nested meshes: " + e.Message);
                caught = true;
            }
            int noOfRanksCaught = (caught ? 1 : 0).MPISum();
            Assert.IsTrue(noOfRanksCaught == 0 || noOfRanksCaught == mpiSize, $"exception thrown on {noOfRanksCaught} of {mpiSize} MPI ranks; must be thrown on all or on none");
            if(caught)
                return; // reference values are only checked if the comparison is possible

            // reference values, computed with commit 5287aeeb97 (before the refactoring)
            var reference = new Dictionary<string, double[]>() {
                { "uL2",       new[] { 0.20002461951697095, 0.20000332571443094, 0.20000022691982833 } },
                { "uL2noMean", new[] { 0.0031382181105106825, 0.0011533849456614636, 0.000301277252555907 } },
                { "uH1",       new[] { 0.21482429497500605, 0.20399483993882567, 0.2007003817750399 } }
            };
            double[] hRef = new[] { 0.3999999999999999, 0.2857142857142856, 0.18181818181818166 };
            long[] dofRef = new long[] { 150, 294, 726 };

            for(int i = 0; i < names.Length; i++) {
                Console.WriteLine($"{names[i]} ({norms[i]}): h = [{hS.Select(x => x.ToString("R")).ToConcatString("", ", ", "")}], DOFs = [{dofS[names[i]].ToConcatString("", ", ", "")}], error = [{errS[names[i]].Select(x => x.ToString("R")).ToConcatString("", ", ", "")}]");
            }
            for(int i = 0; i < names.Length; i++) {
                Assert.AreEqual(dofRef, dofS[names[i]], "DOF mismatch");
                for(int iLevel = 0; iLevel < hRef.Length; iLevel++) {
                    Assert.AreEqual(hRef[iLevel], hS[iLevel], 1.0e-14, "mesh size mismatch");
                    double eRef = reference[names[i]][iLevel];
                    // L2noMean = sqrt(||d||^2 - mean^2 |Omega|) suffers from cancellation; the round-off of the (multithreaded, i.e. not deterministically ordered)
                    // quadrature sums is of order 1e-16 * ||d||^2 in the squared value, therefore the tolerance is scaled by ||d||^2 / e (decided by the user, see FINDINGS F19)
                    double tol = names[i] == "uL2noMean" ? 1.0e-12 * reference["uL2"][iLevel].Pow2() / eRef : 1.0e-12 * eRef;
                    Assert.AreEqual(eRef, errS[names[i]][iLevel], tol, $"{names[i]}, level {iLevel}: error differs from reference");
                }
            }
        }

        /// <summary>
        /// The L2-without-mean norm of XDG fields subtracts **one** mean value over all species:
        /// for a difference $d = c$ on both species, the norm is zero; for $d = c \chi_A$, it is $c \sqrt{|A| |B| / |\Omega|}$.
        /// Checked for the embedded (difference field in the fine XDG space) and the approximate comparison.
        /// </summary>
        [Test]
        public static void XDG_L2noMean_ConstantShift([Values(0, 1, 2)] int p) {
            const double c = 0.7;

            var bC = CreateXDGSpace(5, p, 5);
            var bF = CreateXDGSpace(10, p, 5);
            var gdC = (GridData)bC.GridDat;
            var gdF = (GridData)bF.GridDat;
            DGFieldComparisonEmbedded.ComputeFine2CoarseMap(gdF, gdC, out int[] Fine2Coarse);

            var uC = ProjectTestField(bC, "u");
            var uInj = new XDGField(bF, "uInj");
            DGFieldComparisonEmbedded.InjectXDGField(Fine2Coarse, uInj, uC);

            foreach(bool shiftBothSpecies in new[] { true, false }) {
                // fine field: injected coarse field, plus a constant on both species or on species A only
                var uF = uInj.CloneAs();
                uF.Identification = "u";
                var trkF = bF.Tracker;
                uF.GetSpeciesShadowField("A").AccConstant(c, trkF.Regions.GetSpeciesMask("A"));
                if(shiftBothSpecies)
                    uF.GetSpeciesShadowField("B").AccConstant(c, trkF.Regions.GetSpeciesMask("B"));

                double expL2 = shiftBothSpecies ? c * Math.Sqrt(AreaA + AreaB) : c * Math.Sqrt(AreaA);
                double expL2noMean = shiftBothSpecies ? 0.0 : c * Math.Sqrt(AreaA * AreaB / (AreaA + AreaB));

                // embedded: difference in the fine XDG space
                var diff = uF.CloneAs();
                diff.Acc(-1.0, uInj);
                double embL2 = diff.L2NormAllSpecies();
                double embL2noMean = ((DGField)diff).L2Norm_IgnoreMean();

                // approximate
                double apxL2 = uF.L2Distance(uC);
                double apxL2noMean = uF.L2Distance(uC, null, IgnoreMeanValue: true);
                double apxL2noMean_dispatch = ((DGField)uC).L2Distance(uF, IgnoreMeanValue: true);

                Console.WriteLine($"p = {p}, shift both species = {shiftBothSpecies}: L2: expected {expL2}, embedded {embL2}, approximate {apxL2}; L2noMean: expected {expL2noMean}, embedded {embL2noMean}, approximate {apxL2noMean} / {apxL2noMean_dispatch}");

                double tol = 1.0e-9;
                Assert.AreEqual(expL2, embL2, tol, "embedded L2");
                Assert.AreEqual(expL2, apxL2, tol, "approximate L2");
                Assert.AreEqual(expL2noMean, embL2noMean, Math.Sqrt(tol), "embedded L2noMean"); // sqrt, since the norm is computed as the root of a difference
                Assert.AreEqual(expL2noMean, apxL2noMean, Math.Sqrt(tol), "approximate L2noMean");
                Assert.AreEqual(apxL2noMean, apxL2noMean_dispatch, 1.0e-12, "approximate L2noMean, dispatcher, swapped arguments");
            }
        }
    }
}
