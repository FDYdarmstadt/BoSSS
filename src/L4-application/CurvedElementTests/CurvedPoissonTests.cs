// What is tested: the XDG operator assembly on nonlinear cut cells, with the two-phase Poisson solver (XdgPoisson3), a concentric
// interface and an exact radial solution, on the periodic wedge (2D: Square_16, Square_Polar) and the periodic cylinder wedge
// (3D, Release only: Cube_64, Cube_Polar). 
// Asserted: the L2 error converges with a slope of at least 2.5 (degree 2,
// resolutions 1 to 3); the interface cuts exactly one ring of cells, none of them agglomerated for r = 1.4 and all of them for
// r = 1.255; this also covers the rotation of the gradient across the rotationally periodic edges (without it, the error does
// not converge).
using System;
using System.Linq;
using BoSSS.Application.XdgPoisson3;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Control;
using ilPSP;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Two-phase Poisson problem (<see cref="XdgPoisson3Main"/>) on the nonlinear cells of <see cref="CurvedWedgeHelpers.CreateGrid"/>
    /// and <see cref="CurvedWedgeHelpers.CreateGrid3D"/>,
    /// with an exact solution: tests the XDG operator assembly on nonlinear cut cells, beyond the cut-cell quadrature itself
    /// (see <see cref="CurvedCutCellTests"/>).
    /// </summary>
    [TestFixture]
    public static class CurvedPoissonTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        // annulus of the grids of CurvedWedgeHelpers.CreateGrid and CreateGrid3D
        const double r_i = CurvedWedgeHelpers.InnerRadius, r_o = CurvedWedgeHelpers.OuterRadius;

        // sign convention of XdgPoisson3: MU_s * Laplace(u) = rhs_s in phase s
        const double MU_A = -1.0, MU_B = -10.0;
        const double rhs_A = 1.0, rhs_B = 1.0;

        /// <summary>
        /// exact, radially symmetric solution for the concentric interface r = R (phase A: r &lt; R), with u = 0 at r = r_i and r = r_o
        /// and the interface conditions [u] = 0 and [MU du/dn] = 0:
        /// u_s(r) = rhs_s / (4 MU_s) r^2 + a_s ln(r) + b_s, for s = A, B
        /// </summary>
        static (Func<double[], double> A, Func<double[], double> B) ExactSolution(double R) {
            double cA = rhs_A / (4 * MU_A), cB = rhs_B / (4 * MU_B);

            // flux continuity at r = R, i.e. MU_A u_A'(R) = MU_B u_B'(R), gives a_B = k a_A + m
            double k = MU_A / MU_B;
            double m = (rhs_A - rhs_B) * R * R / (2 * MU_B);

            // value continuity at r = R, with b_A, b_B from the boundary conditions
            double aA = (cB * (R * R - r_o * r_o) + m * Math.Log(R / r_o) - cA * (R * R - r_i * r_i))
                      / (Math.Log(R / r_i) - k * Math.Log(R / r_o));
            double aB = k * aA + m;
            double bA = -cA * r_i * r_i - aA * Math.Log(r_i); // u_A(r_i) = 0
            double bB = -cB * r_o * r_o - aB * Math.Log(r_o); // u_B(r_o) = 0

            static double r2(double[] X) => X[0] * X[0] + X[1] * X[1];
            return (X => cA * r2(X) + 0.5 * aA * Math.Log(r2(X)) + bA,
                    X => cB * r2(X) + 0.5 * aB * Math.Log(r2(X)) + bB);
        }

        /// <summary>
        /// control object: periodic wedge (2D) or cylinder wedge (3D, also periodic in z), concentric interface r = <paramref name="R"/>
        /// (a cylinder in 3D), homogeneous Dirichlet at r = r_i and r = r_o; the exact solution does not depend on z
        /// </summary>
        /// <param name="cellType">cell type of the grid</param>
        static XdgPoisson3Control BuildControl(int degree, int resolution, double R, int D, CellType cellType) {
            var C = new XdgPoisson3Control();
            C.DbPath = null;
            C.savetodb = false;
            C.ProjectName = "CurvedElementTests/Poisson";

            C.SetDGdegree(degree);
            C.GridFunc = () => D == 3 ? CurvedWedgeHelpers.CreateGrid3D(resolution, cellType) : CurvedWedgeHelpers.CreateGrid(resolution, cellType: cellType);

            C.MU_A = MU_A;
            C.MU_B = MU_B;

            var (uA, uB) = ExactSolution(R);
            C.InitialValues_Evaluators.Add("Phi", X => X[0] * X[0] + X[1] * X[1] - R * R);
            C.InitialValues_Evaluators.Add("rhs#A", X => rhs_A);
            C.InitialValues_Evaluators.Add("rhs#B", X => rhs_B);
            C.InitialValues_Evaluators.Add("uEx#A", uA);
            C.InitialValues_Evaluators.Add("uEx#B", uB);
            C.ExcactSolSupported = true;

            // the inner and outer wall are the only boundaries of the periodic (cylinder) wedge
            C.xLaplaceBCs.IsDirichlet = inp => true;
            C.xLaplaceBCs.g_Diri = inp => 0.0;
            C.xLaplaceBCs.g_Neum = inp => 0.0;

            C.LinearSolver = LinearSolverCode.direct_pardiso.GetConfig();

            return C;
        }

        /// <summary>
        /// concentric interface r = 1.4 on the periodic wedge, DG degree 2, resolution 1, 2 and 3: convergence rate of the L2 error
        /// against the exact solution (computed with the cut-cell quadrature in both phases).
        /// Since the operator has only a scalar unknown, this also checks the rotation of its gradient across the rotationally
        /// periodic edges of the wedge (`ApplyPeriodicRotation` in `LECEdgeQuadrature2`); without it, the error does not converge.
        /// The interface cuts no cell close to a grid line, i.e. there is no cell agglomeration: checked, as well as the number of
        /// cut cells (one ring of cells, see <see cref="NoOfCutCellsExact"/>).
        /// On bicubic (<see cref="CellType.Square_16"/>) and on exact polar (<see cref="CellType.Square_Polar"/>) cells.
        /// </summary>
        [Test]
        public static void ConcentricInterfaceConvergence() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in CellTypes2D)
                    ConcentricInterfaceConvergence(D: 2, R: 1.4, agglomeration: false, cellType);
            });
        }

        /// <summary>
        /// cell types of the 2D tests
        /// </summary>
        static readonly CellType[] CellTypes2D = new[] { CellType.Square_16, CellType.Square_Polar };

        /// <summary>
        /// cell types of the 3D tests
        /// </summary>
        static readonly CellType[] CellTypes3D = new[] { CellType.Cube_64, CellType.Cube_Polar };

        /// <summary>
        /// 3D version of <see cref="ConcentricInterfaceConvergence()"/>: concentric cylinder on the cylinder wedge
        /// (rotationally periodic and periodic in z), on tricubic (<see cref="CellType.Cube_64"/>) and on exact polar
        /// (<see cref="CellType.Cube_Polar"/>) cells; only in Release, as the other 3D tests
        /// </summary>
#if !DEBUG
        [Test]
#endif
        public static void ConcentricInterfaceConvergence3D() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in CellTypes3D)
                    ConcentricInterfaceConvergence(D: 3, R: 1.4, agglomeration: false, cellType);
            });
        }

        /// <summary>
        /// as <see cref="ConcentricInterfaceConvergence()"/>, but with the interface r = 1.255 close to the grid line r = 1.25:
        /// for resolution 1, 2 and 3, the cut cells outside of this line have a volume fraction of phase A between 0.02 and 0.06,
        /// i.e. below the agglomeration threshold (0.1), and are agglomerated to their inner neighbors (nonlinear cells).
        /// Checked: the interface cuts exactly one ring of cells (see <see cref="NoOfCutCellsExact"/>; 10, 20, 30 cells in 2D,
        /// 40, 160, 360 in 3D), and all of them are agglomerated.
        /// On bicubic (<see cref="CellType.Square_16"/>) and on exact polar (<see cref="CellType.Square_Polar"/>) cells.
        /// </summary>
        [Test]
        public static void ConcentricInterfaceAgglomeration() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in CellTypes2D)
                    ConcentricInterfaceConvergence(D: 2, R: 1.255, agglomeration: true, cellType);
            });
        }

        /// <summary>
        /// 3D version of <see cref="ConcentricInterfaceAgglomeration()"/>, on tricubic (<see cref="CellType.Cube_64"/>) and on exact polar
        /// (<see cref="CellType.Cube_Polar"/>) cells; only in Release, as the other 3D tests
        /// </summary>
#if !DEBUG
        [Test]
#endif
        public static void ConcentricInterfaceAgglomeration3D() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in CellTypes3D)
                    ConcentricInterfaceConvergence(D: 3, R: 1.255, agglomeration: true, cellType);
            });
        }

        /// <summary>
        /// Number of cells cut by the concentric interface r = <paramref name="R"/> on the grids of <see cref="CurvedWedgeHelpers.CreateGrid"/>
        /// (<paramref name="D"/> = 2) and <see cref="CurvedWedgeHelpers.CreateGrid3D"/> (<paramref name="D"/> = 3): all cells of the rings
        /// between neighboring grid lines r = const which contain R in their interior, i.e. one ring if R is not on a grid line.
        /// </summary>
        static int NoOfCutCellsExact(int D, double R, int resolution) {
            double[] rNodes = CurvedWedgeHelpers.RadialNodes(resolution);
            int NoOfRings = 0;
            for(int k = 0; k < rNodes.Length - 1; k++) {
                if(rNodes[k] < R && R < rNodes[k + 1])
                    NoOfRings++;
            }
            int cellsPerRing = CurvedWedgeHelpers.WedgeCellsPerResolution * resolution;
            if(D == 3)
                cellsPerRing *= CurvedWedgeHelpers.AxialCellsPerResolution * resolution;
            return NoOfRings * cellsPerRing;
        }

        /// <summary>
        /// Common implementation of the convergence tests, in 2D and 3D.
        /// </summary>
        /// <param name="D">spatial dimension</param>
        /// <param name="R">radius of the interface</param>
        /// <param name="agglomeration">
        /// true: all cut cells are expected to be agglomerated (for each resolution); false: none
        /// </param>
        /// <param name="cellType">cell type of the grid</param>
        static void ConcentricInterfaceConvergence(int D, double R, bool agglomeration, CellType cellType) {
            const int degree = 2;
            int[] resolutions = new[] { 1, 2, 3 };

            double[] hS = new double[resolutions.Length];
            double[] errS = new double[resolutions.Length];
            int[] NoOfCutCells = new int[resolutions.Length];
            int[] NoOfAgglom = new int[resolutions.Length];
            double[] runtimeS = new double[resolutions.Length];
            for(int i = 0; i < resolutions.Length; i++) {
                using(var solver = new XdgPoisson3Main()) {
                    var C = BuildControl(degree, resolutions[i], R, D, cellType);
                    var stw = System.Diagnostics.Stopwatch.StartNew();
                    solver.Init(C);
                    solver.RunSolverMode();
                    runtimeS[i] = stw.Elapsed.TotalSeconds;
                    errS[i] = (double)solver.QueryHandler.QueryResults["L2_ERR_HMF"];

                    // number of cut cells, and of agglomerated cut cells, with the settings of the solver (quadrature order of the operator: 2*degree)
                    var LsTrk = solver.LsTrk;
                    NoOfCutCells[i] = LsTrk.Regions.GetCutCellMask().NoOfItemsLocally.MPISum();
                    NoOfAgglom[i] = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), 2 * degree, C.AgglomerationThreshold).TotalNumberOfAgglomerations;
                }
                hS[i] = 1.0 / resolutions[i];
            }

            Console.WriteLine($"{D}D, {cellType}, concentric interface r = {R}, degree {degree}:");
            for(int i = 0; i < resolutions.Length; i++) {
                string rate = i > 0 ? $"{Math.Log(errS[i - 1] / errS[i]) / Math.Log(hS[i - 1] / hS[i]):0.##}" : "-";
                Console.WriteLine($"  resolution {resolutions[i]}: L2 error {errS[i]:0.####e-00}, rate {rate}, cut cells {NoOfCutCells[i]}, agglomerated cells {NoOfAgglom[i]}, runtime {runtimeS[i]:0.##} s");
            }
            double slope = hS.LogLogRegressionSlope(errS);
            Console.WriteLine($"  convergence slope (regression): {slope:0.##}, expected about {degree + 1}");

            for(int i = 0; i < resolutions.Length; i++) {
                int NoOfCutCellsExpected = NoOfCutCellsExact(D, R, resolutions[i]);
                Assert.AreEqual(NoOfCutCellsExpected, NoOfCutCells[i], $"number of cut cells for resolution {resolutions[i]}.");
                if(agglomeration)
                    Assert.AreEqual(NoOfCutCellsExpected, NoOfAgglom[i], $"not all cut cells agglomerated for resolution {resolutions[i]}.");
                else
                    Assert.AreEqual(0, NoOfAgglom[i], $"unexpected cell agglomeration for resolution {resolutions[i]}.");
            }
            Assert.GreaterOrEqual(slope, degree + 0.5, "convergence rate of the L2 error too low.");
        }
    }
}
