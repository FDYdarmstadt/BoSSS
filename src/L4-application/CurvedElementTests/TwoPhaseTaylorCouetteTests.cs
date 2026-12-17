// What is tested: the two-phase XNSE solver (Stokes) with a curved interface which is not aligned with the grid, on exact polar and
// bicubic / tricubic cells, with cell agglomeration (threshold 0.1). Both phases have the same material properties, i.e. the exact
// solution is the single-phase Taylor-Couette flow (2D full ring, 3D cylinder wedge), independent of the interface. Asserted, steady
// (resolutions 1 to 3, for p = 3 only 1 and 2; 3D 1 and 2) and transient (interface moving with the flow, after each of 12 time steps):
// velocity error at most 20 times the best approximation, pressure error below a limit per degree; steady also: agglomeration takes
// place, and the convergence slopes (velocity at least p + 0.5, pressure at least p - 0.5 for p >= 2). All tests only in Release.
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using ilPSP;
using ilPSP.Utils;
using BoSSS.Application.XNSE_Solver;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools;
using BoSSS.Solution.NSECommon;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using BoSSS.Solution.XdgTimestepping;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Two-phase Stokes flow between two concentric walls, steady with a fixed interface and transient with an interface moving with the
    /// flow, on exact polar cells (<see cref="CellType.Square_Polar"/>, <see cref="CellType.Cube_Polar"/>) and bicubic/tricubic cells
    /// (<see cref="CellType.Square_16"/>, <see cref="CellType.Cube_64"/>): in 2D on the full ring of <see cref="CurvedWedgeHelpers.CreateGrid"/>,
    /// in 3D on a cylinder wedge, periodic in phi and z. Both phases have the same material properties, i.e. the exact solution is the
    /// steady single-phase Taylor-Couette flow (single-phase tests: <see cref="TaylorCouetteTests"/>), independent of the interface.
    /// The checks are in <see cref="CheckErrors"/> and <see cref="CheckConvergence"/>; all tests run with cell agglomeration (threshold
    /// <see cref="AgglomerationThreshold"/>). Without agglomeration (threshold 0, still possible with <see cref="TransientControl"/>), the
    /// condition numbers reach 1e12 and the errors depend on round-off (e.g. on the number of threads), therefore no assertions on them.
    /// 3D tests: <see cref="SteadyTwoPhaseStokes3D"/>, <see cref="TransientTwoPhaseStokes3D"/>.
    /// </summary>
    [TestFixture]
    public static partial class TwoPhaseTaylorCouetteTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        // radial extent of the ring resp. the cylinder wedge
        const double r_i = CurvedWedgeHelpers.InnerRadius, r_o = CurvedWedgeHelpers.OuterRadius;

        const double Omega_i = 1.0 / r_i, Omega_o = 0.0;

        /// <summary>
        /// azimuthal wall velocity at r = r_i; the outer wall is at rest
        /// </summary>
        const double uWall = Omega_i * r_i;

        /// <summary>
        /// 3D: azimuthal extent of the cylinder wedge as a fraction of the full circle (72°); periodic, i.e. the wave numbers of the
        /// level set in phi must be multiples of 5
        /// </summary>
        const double WedgeFraction3D = 0.2;

        /// <summary>
        /// 3D: number of cells in azimuthal direction per resolution, about the cell size of the 2D ring
        /// </summary>
        const int WedgeCells3D = 11;

        /// <summary>
        /// 3D: extent in z (periodic): three wavelengths of the term sin(36 z) of the level set
        /// </summary>
        const double Lz3D = 3 * 2 * Math.PI / 36;

        /// <summary>
        /// 3D: number of cells in z-direction per resolution (at least 3, as required by <see cref="Grid3D.CylinderGrid"/> for a periodic direction)
        /// </summary>
        const int AxialCells3D = 3;

        /// <summary>
        /// 3D: maximum of the perturbation f = 0.005 sin(40 phi) + 0.01 sin(35 phi + 2) + 0.007 sin(36 z) of the interface
        /// (numerically, on the cylinder wedge), see <see cref="PerturbedInterface"/>
        /// </summary>
        const double MaxPerturbation3D = 0.0219;

        /// <summary>
        /// 3D: scaling of the perturbation f of the interface, see <see cref="PerturbedInterface"/>
        /// </summary>
        const double PerturbationScale3D = 0.2;

        /// <summary>
        /// 3D: offset of the interface from the grid surface r = 1.5, as a fraction of the maximum of the scaled perturbation,
        /// see <see cref="PerturbedInterface"/>: close to 1, only the tips of the perturbation cross the grid surface, i.e. the cells
        /// on the other side contain tiny cut parts (for 0.97, some of the tips are lost in the discrete level set).
        /// </summary>
        const double OffsetFraction3D = 0.9;

        const double mu = 1.0;
        const double rho = 1.0;

        /// <summary>
        /// agglomeration threshold of all tests (the default)
        /// </summary>
        const double AgglomerationThreshold = 0.1;

        /// <summary>
        /// upper limit of the ratio of the velocity error to the one of the best approximation (as in <see cref="TaylorCouetteTests"/>);
        /// measured (2D steady, resolution 1 to 3): 9.3 to 13.5 for p = 1, 3.0 to 7.3 for p = 2 and 3
        /// </summary>
        const double MaxRatioToBestApprox = 20.0;

        /// <summary>
        /// upper limit of the pressure error (ignoring the mean) for the velocity degree <paramref name="degree"/>; the exact pressure is
        /// constant. For p = 1, the pressure does not converge (piecewise constant pressure, small agglomerated cut cells along the
        /// interface, see the finding on the pressure convergence in nonlinear-cell-agglomeration/FINDINGS.md): 0.41 / 0.24 / 0.23 for
        /// resolution 1 / 2 / 3; p = 2: 3.9e-2 at resolution 1, p = 3: 7.6e-3.
        /// </summary>
        static double PressureLimit(int degree) {
            return degree switch { 1 => 1.0, 2 => 1.0e-1, 3 => 1.0e-1, _ => throw new NotSupportedException() };
        }

        /// <summary>
        /// spatial dimension: 2 for the cell types of the square, 3 for those of the cube
        /// </summary>
        static int Dimension(CellType cellType) {
            return Square.Instance.SupportedCellTypes.Contains(cellType) ? 2 : 3;
        }

        /// <summary>
        /// name of the geometry and of the interface, for the console output
        /// </summary>
        static string GeometryName(CellType cellType) {
            return Dimension(cellType) == 2 ? "perturbed circle, full ring" : "perturbed cylinder, periodic cylinder wedge";
        }

        /// <summary>
        /// distance from the axis
        /// </summary>
        static double Radius(double[] X) {
            return Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
        }

        /// <summary>
        /// coefficients of the Taylor-Couette velocity, u_theta = A r + B / r
        /// </summary>
        static readonly (double A, double B) TC = CurvedWedgeHelpers.TaylorCouetteCoefficients(r_i, r_o, Omega_i, Omega_o);

        /// <summary>
        /// angular velocity of the Taylor-Couette flow at radius <paramref name="r"/>
        /// </summary>
        static double AngularVelocity(double r) {
            return TC.A + TC.B / (r * r);
        }

        /// <summary>
        /// exact velocity component <paramref name="d"/>: Taylor-Couette flow, u = AngularVelocity(r) * (-y, x, 0)
        /// </summary>
        static double ExactVelocity(int d, double[] X) {
            if(d == 2)
                return 0.0;
            double omega = AngularVelocity(Radius(X));
            return d == 0 ? -omega * X[1] : +omega * X[0];
        }

        /// <summary>
        /// level set of the interface, advected with the exact flow up to time <paramref name="t"/>, i.e. a material interface:
        /// a perturbed circle around r = 1.5, with the perturbation 0.005 sin(40 phi) + 0.01 sin(33 phi + 2) in the azimuthal angle phi,
        /// each point moving on its circle with the angular velocity <see cref="AngularVelocity"/>; species A at the moving wall (r &lt; 1.5).
        /// 3D: the perturbation f = 0.005 sin(40 phi) + 0.01 sin(35 phi + 2) + 0.007 sin(36 z), i.e. in addition a term in z, periodic for
        /// <see cref="Lz3D"/>, and the wave number 33 in phi replaced by 35, i.e. both wave numbers are multiples of 5, for the periodicity
        /// of the cylinder wedge (<see cref="WedgeFraction3D"/>); the interface is r = 1.5 + delta - s f, with the scaling
        /// s = <see cref="PerturbationScale3D"/> and the offset delta = <see cref="OffsetFraction3D"/> s <see cref="MaxPerturbation3D"/>,
        /// i.e. it crosses the grid surface r = 1.5 only where f is close to its maximum.
        /// </summary>
        static double PerturbedInterface(CellType cellType, double[] X, double t) {
            double r = Radius(X);
            double phi = Math.Atan2(X[1], X[0]) - AngularVelocity(r) * t;
            if(Dimension(cellType) == 2) {
                return r + 0.005 * Math.Sin(40 * phi) + 0.01 * Math.Sin(33 * phi + 2) - 1.5;
            } else {
                double s = PerturbationScale3D;
                double delta = OffsetFraction3D * s * MaxPerturbation3D;
                double f = 0.005 * Math.Sin(40 * phi) + 0.01 * Math.Sin(35 * phi + 2) + 0.007 * Math.Sin(36 * X[2]);
                return r - (1.5 + delta) + s * f;
            }
        }

        /// <summary>
        /// Grid, 2D: full ring of <see cref="CurvedWedgeHelpers.CreateGrid"/>.
        /// 3D: cylinder wedge r_i &lt;= r &lt;= r_o, 0 &lt;= phi &lt;= 2 pi <see cref="WedgeFraction3D"/>, 0 &lt;= z &lt;= <see cref="Lz3D"/>,
        /// periodic in phi and z; the same radial nodes as in 2D, <see cref="WedgeCells3D"/> and <see cref="AxialCells3D"/> cells per
        /// resolution in phi and z.
        /// The wall at r = r_i gets <paramref name="innerWallTag"/>, the one at r = r_o <paramref name="outerWallTag"/>.
        /// </summary>
        static GridCommons CreateGrid(CellType cellType, int resolution, string innerWallTag, string outerWallTag) {
            GridCommons grd;
            if(Dimension(cellType) == 2) {
                grd = CurvedWedgeHelpers.CreateGrid(resolution, fullRing: true, cellType: cellType);
            } else {
                grd = Grid3D.CylinderGrid(CurvedWedgeHelpers.RadialNodes(resolution),
                    GenericBlas.Linspace(0, WedgeFraction3D, WedgeCells3D * resolution + 1),
                    GenericBlas.Linspace(0, Lz3D, AxialCells3D * resolution + 1),
                    cellType, PeriodicZ: true, PeriodicS: true);
            }

            grd.DefineEdgeTags(delegate (double[] X) {
                double r = Radius(X);
                double tol = 1.0e-3 * (r_o - r_i);
                if(Math.Abs(r - r_i) <= tol)
                    return innerWallTag;
                if(Math.Abs(r - r_o) <= tol)
                    return outerWallTag;
                throw new ArgumentOutOfRangeException($"unexpected boundary point ({string.Join(", ", X)})");
            });
            return grd;
        }

        /// <summary>
        /// Control object: two-phase Stokes flow, both phases with the same material properties;
        /// steady with the fixed interface <see cref="PerturbedInterface"/> at t = 0, or transient with the moving one.
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolution">grid refinement level, see <see cref="CreateGrid"/></param>
        /// <param name="cellType">
        /// cell type, also selects the spatial dimension: <see cref="CellType.Square_Polar"/>, <see cref="CellType.Square_16"/>
        /// (2D ring), <see cref="CellType.Cube_Polar"/>, <see cref="CellType.Cube_64"/> (3D cylinder wedge), see <see cref="CreateGrid"/>
        /// </param>
        /// <param name="agglomerationThreshold">
        /// volume fraction up to which cut cells are agglomerated; 0: only cells in which a species has no volume at all
        /// </param>
        /// <param name="NoOfTimesteps">
        /// 0: steady; otherwise: transient (implicit Euler, Lie splitting for the prescribed level set) with this number of
        /// time steps of size <paramref name="dt"/>, starting from the exact solution
        /// </param>
        /// <param name="dt">time step size, for <paramref name="NoOfTimesteps"/> &gt; 0</param>
        static XNSE_Control BuildControl(int degree, int resolution, CellType cellType, double agglomerationThreshold,
            int NoOfTimesteps = 0, double dt = 0.0) {
            var C = new XNSE_Control();
            C.DbPath = null;
            C.savetodb = false;
            C.ProjectName = "CurvedElementTests/TwoPhaseTaylorCouette";

            C.SetDGdegree(degree);

            string innerWallTag = IncompressibleBcType.Velocity_Inlet.ToString() + "_inner";
            string outerWallTag = IncompressibleBcType.Wall.ToString() + "_outer";
            C.GridFunc = () => CreateGrid(cellType, resolution, innerWallTag, outerWallTag);

            string uWallStr = uWall.ToString("R", CultureInfo.InvariantCulture);
            foreach(string spc in new[] { "A", "B" }) {
                C.AddBoundaryValue(innerWallTag, $"VelocityX#{spc}", $"X => -{uWallStr} * X[1] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                C.AddBoundaryValue(innerWallTag, $"VelocityY#{spc}", $"X => +{uWallStr} * X[0] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                if(Dimension(cellType) == 3)
                    C.AddBoundaryValue(innerWallTag, $"VelocityZ#{spc}", "X => 0.0", false);
                C.AddBoundaryValue(outerWallTag);
            }

            if(NoOfTimesteps <= 0) {
                C.AddInitialValue("Phi", X => PerturbedInterface(cellType, X, 0.0));
                C.Option_LevelSetEvolution = LevelSetEvolution.None;
                C.Timestepper_LevelSetHandling = LevelSetHandling.None;

                C.TimesteppingMode = AppControl._TimesteppingMode.Steady;
            } else {
                // prescribed motion of the interface, with the flow
                C.InitialValues_Evaluators_TimeDep.Add(VariableNames.LevelSetCG, (X, t) => PerturbedInterface(cellType, X, t));
                C.Option_LevelSetEvolution = LevelSetEvolution.Prescribed;
                C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;

                // exact solution as initial value
                foreach(string spc in new[] { "A", "B" }) {
                    for(int d = 0; d < Dimension(cellType); d++) {
                        int dd = d;
                        C.InitialValues_Evaluators.Add($"{VariableNames.Velocity_d(d)}#{spc}", X => ExactVelocity(dd, X));
                    }
                }

                C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
                C.TimeSteppingScheme = TimeSteppingScheme.ImplicitEuler;
                C.dtFixed = dt;
                C.NoOfTimesteps = NoOfTimesteps;
            }

            C.PhysicalParameters.rho_A = rho;
            C.PhysicalParameters.rho_B = rho;
            C.PhysicalParameters.mu_A = mu;
            C.PhysicalParameters.mu_B = mu;
            C.PhysicalParameters.Sigma = 0.0;
            C.PhysicalParameters.IncludeConvection = false;
            C.PhysicalParameters.Material = true;

            C.AgglomerationThreshold = agglomerationThreshold;

            C.LinearSolver = LinearSolverCode.direct_pardiso.GetConfig();
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            // the general default (XNSE_Control: 4): Newton reaches the convergence criterion after two iterations; further iterations at
            // round-off level are expensive, since the dogleg globalization then evaluates the residual many times (3D, tricubic cells: 30 times)
            C.NonLinearSolver.MinSolverIterations = 2;

            return C;
        }

        /// <summary>
        /// Steady two-phase Stokes flow on exact polar and bicubic cells (see <see cref="TwoPhaseTaylorCouetteTests"/>), with cell
        /// agglomeration: errors against the exact solution at each resolution (<see cref="CheckErrors"/>) and the convergence slopes
        /// (<see cref="CheckConvergence"/>). Resolutions 1, 2 and 3 for p &lt;= 2, 1 and 2 for p = 3 (runtime; and at resolution 3, the
        /// bicubic cells with p = 3 run into the non-reproducible round-off of the orthonormalization matrices with more than one thread,
        /// see nonlinear-cell-agglomeration/FINDINGS.md: the check of the CG level set in the solver fails).
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
        /// <param name="degree">DG degree of the velocity</param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyTwoPhaseStokes([Values(CellType.Square_Polar, CellType.Square_16)] CellType cellType, [Values(1, 2, 3)] int degree) {
            SteadyConvergenceStudy(cellType, degree, degree <= 2 ? new[] { 1, 2, 3 } : new[] { 1, 2 });
        }

        /// <summary>
        /// Implementation of <see cref="SteadyTwoPhaseStokes"/> and <see cref="SteadyTwoPhaseStokes3D"/>: steady solutions for the
        /// given resolutions, the errors at each resolution and the convergence slopes
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolutions">grid refinement levels, see <see cref="CreateGrid"/></param>
        static void SteadyConvergenceStudy(CellType cellType, int degree, int[] resolutions) {
            string tag = $"steady two-phase Stokes, {GeometryName(cellType)}, {cellType}, degree {degree}";

            var errors = new TwoPhaseErrors[resolutions.Length];
            for(int i = 0; i < resolutions.Length; i++) {
                var C = BuildControl(degree, resolutions[i], cellType, AgglomerationThreshold);
                using(var solver = new XNSE()) {
                    solver.Init(C);
                    solver.RunSolverMode();
                    errors[i] = ComputeErrors(solver);
                }
            }

            Console.WriteLine($"{tag}: L2 errors against the exact solution:");
            Console.WriteLine("  resolution   cut cells   agglomerated cells   velocity error   best approximation   ratio   pressure error");
            for(int i = 0; i < resolutions.Length; i++)
                Console.WriteLine($"  {resolutions[i],10}   {errors[i].NoOfCutCells,9}   {errors[i].NoOfAgglom,18}   {errors[i].Velocity,14:0.####e-00}   " +
                    $"{errors[i].VelocityBestApprox,18:0.####e-00}   {errors[i].Velocity / errors[i].VelocityBestApprox,5:0.##}   {errors[i].Pressure,14:0.####e-00}");

            Assert.Multiple(delegate () {
                for(int i = 0; i < resolutions.Length; i++) {
                    CheckErrors($"{tag}, resolution {resolutions[i]}", degree, errors[i]);
                    Assert.Greater(errors[i].NoOfAgglom, 0, $"{tag}, resolution {resolutions[i]}: no cell agglomeration.");
                }
                CheckConvergence(tag, degree, resolutions, errors);
            });
        }

        // settings of the transient cases, see TransientTwoPhase
        const int TransientResolution = 1, TransientNoOfTimesteps = 12;
        const double TransientDt = 0.05;

        /// <summary>
        /// DG degree of the velocity of the transient cases: 3 in 2D, 2 in 3D
        /// </summary>
        static int TransientDegree(CellType cellType) {
            return Dimension(cellType) == 2 ? 3 : 2;
        }

        /// <summary>
        /// Control object of a case of <see cref="TransientTwoPhaseStokes"/> (2D cell types) resp. <see cref="TransientTwoPhaseStokes3D"/>
        /// (3D cell types); public, to run and plot a case outside of the test, also without agglomeration,
        /// e.g. in BoSSSpad: set a database and <see cref="AppControl.savetodb"/>, run it, then export the session
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        /// <param name="agglomerationThreshold">0.1: default (the tests); 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
        public static XNSE_Control TransientControl(CellType cellType, double agglomerationThreshold) {
            return BuildControl(TransientDegree(cellType), TransientResolution, cellType, agglomerationThreshold, TransientNoOfTimesteps, TransientDt);
        }

        /// <summary>
        /// Transient two-phase Stokes flow, with the interface moving with the flow (<see cref="PerturbedInterface"/>), on exact polar
        /// and bicubic cells (see <see cref="TwoPhaseTaylorCouetteTests"/>), with cell agglomeration: degree 3, resolution 1, 12 time steps
        /// of 0.05, starting from the exact solution, which is also the solution at all times. The errors are checked after each time step
        /// (<see cref="CheckErrors"/>), i.e. on a different cut-cell configuration each time.
        /// </summary>
        /// <remarks>
        /// Time step: at r = 1.5, the interface rotates with about 0.26; a cell has an azimuthal width of 2 pi / 54 = 0.116
        /// (resolution 1) and sin(40 phi) a wavelength of 2 pi / 40 = 0.157, i.e. with dt = 0.05, the interface moves about
        /// 1/9 of a cell per time step, and 12 time steps (t = 0.6) correspond to about one wavelength.
        /// The same holds for the 3D cases, which have about the same cell size in phi.
        /// </remarks>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void TransientTwoPhaseStokes([Values(CellType.Square_Polar, CellType.Square_16)] CellType cellType) {
            TransientTwoPhase(cellType);
        }

        /// <summary>
        /// Implementation of <see cref="TransientTwoPhaseStokes"/> and <see cref="TransientTwoPhaseStokes3D"/>, with the settings of
        /// <see cref="TransientControl"/> and cell agglomeration
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        static void TransientTwoPhase(CellType cellType) {
            int degree = TransientDegree(cellType);
            var C = TransientControl(cellType, AgglomerationThreshold);
            string tag = $"transient two-phase Stokes, moving {GeometryName(cellType)}, {cellType}, degree {degree}, resolution {TransientResolution}, dt {TransientDt.ToString(CultureInfo.InvariantCulture)}";

            using(var solver = new XNSE_ErrorTracking()) {
                solver.Init(C);
                solver.RunSolverMode();

                Console.WriteLine($"{tag}: L2 errors against the exact solution after each time step:");
                Console.WriteLine("  time step   time   cut cells   agglomerated cells   velocity error   best approximation   ratio   pressure error");
                foreach(var h in solver.History)
                    Console.WriteLine($"  {h.TimestepNo,9}   {h.Time,4:0.00}   {h.Err.NoOfCutCells,9}   {h.Err.NoOfAgglom,18}   {h.Err.Velocity,14:0.####e-00}   " +
                        $"{h.Err.VelocityBestApprox,18:0.####e-00}   {h.Err.Velocity / h.Err.VelocityBestApprox,5:0.##}   {h.Err.Pressure,14:0.####e-00}");

                Assert.AreEqual(TransientNoOfTimesteps, solver.History.Count, "number of time steps");
                Assert.Multiple(delegate () {
                    foreach(var h in solver.History)
                        CheckErrors($"{tag}, time step {h.TimestepNo}", degree, h.Err);
                });
            }
        }

        /// <summary>
        /// <see cref="XNSE"/>, which computes the errors against the exact solution after each time step (<see cref="ComputeErrors"/>)
        /// </summary>
        class XNSE_ErrorTracking : XNSE {

            /// <summary>
            /// per time step: time at its end and the errors
            /// </summary>
            public readonly List<(int TimestepNo, double Time, TwoPhaseErrors Err)> History = new();

            protected override double RunSolverOneStep(int TimestepNo, double phystime, double dt) {
                double dtActual = base.RunSolverOneStep(TimestepNo, phystime, dt);
                History.Add((TimestepNo, phystime + dtActual, ComputeErrors(this)));
                return dtActual;
            }
        }

        /// <summary>
        /// L2 errors of a two-phase solution against the exact solution, see <see cref="ComputeErrors"/>
        /// </summary>
        /// <param name="Velocity">velocity (vector), both phases, each on its sub-domain</param>
        /// <param name="VelocityBestApprox">
        /// velocity (vector) of the best approximation, i.e. the L2 projection of the exact solution onto the DG space without extension
        /// </param>
        /// <param name="Pressure">pressure, ignoring the mean</param>
        /// <param name="NoOfCutCells">number of cut cells</param>
        /// <param name="NoOfAgglom">number of agglomerated cells</param>
        record struct TwoPhaseErrors(double Velocity, double VelocityBestApprox, double Pressure, int NoOfCutCells, int NoOfAgglom);

        /// <summary>
        /// Errors of the current solution of <paramref name="solver"/> against the exact solution, both phases, each on its sub-domain
        /// (<see cref="DGField_Norms.ErrorAgainstExact"/>, with the quadrature order of the solver, i.e. with its cut-cell rules), and of the
        /// best approximation; the numbers of cut and agglomerated cells, with the quadrature order and threshold of the solver.
        /// </summary>
        static TwoPhaseErrors ComputeErrors<T>(XNSE<T> solver) where T : XNSE_Control, new() {
            int D = solver.GridData.SpatialDimension;
            var LsTrk = solver.LsTrk;
            int order = solver.QuadOrder();

            int NoOfCutCells = LsTrk.Regions.GetCutCellMask().NoOfItemsLocally.MPISum();
            int NoOfAgglom = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), order, solver.Control.AgglomerationThreshold).TotalNumberOfAgglomerations;

            double velErrPow2 = 0, projErrPow2 = 0;
            for(int d = 0; d < D; d++) {
                var u = (XDGField)solver.CurrentState.Fields.Single(f => f.Identification == VariableNames.Velocity_d(d));
                int dd = d;
                ScalarFunction exact = ((Func<double[], double>)(X => ExactVelocity(dd, X))).Vectorize();
                velErrPow2 += u.ErrorAgainstExact(spc => exact, NormType.L2, order).Pow2();

                // best approximation in the DG space without extension
                var uProj = new SinglePhaseField(u.Basis.NonX_Basis);
                uProj.ProjectField(exact);
                projErrPow2 += uProj.ErrorAgainstExact(spc => exact, NormType.L2, order).Pow2();
            }

            // pressure: only defined up to a constant (walls everywhere), i.e. the mean is ignored;
            // the exact pressure of the Taylor-Couette flow is constant for Stokes flow
            var p = (XDGField)solver.CurrentState.Fields.Single(f => f.Identification == VariableNames.Pressure);
            ScalarFunction zero = (X, R) => R.Clear();
            double presErr = p.ErrorAgainstExact(spc => zero, NormType.L2noMean, order);

            return new TwoPhaseErrors(Math.Sqrt(velErrPow2), Math.Sqrt(projErrPow2), presErr, NoOfCutCells, NoOfAgglom);
        }

        /// <summary>
        /// Checks of the errors of one solution (one resolution, resp. one time step): velocity error at most
        /// <see cref="MaxRatioToBestApprox"/> times the best approximation, pressure error below <see cref="PressureLimit"/>.
        /// </summary>
        static void CheckErrors(string tag, int degree, TwoPhaseErrors e) {
            Assert.LessOrEqual(e.Velocity / e.VelocityBestApprox, MaxRatioToBestApprox, $"{tag}: velocity error too large compared to the best approximation.");
            Assert.Less(e.Pressure, PressureLimit(degree), $"{tag}: pressure error too large.");
        }

        /// <summary>
        /// Slopes of the errors over the cell size (proportional to 1 / resolution), by regression: velocity at least p + 0.5
        /// (measured, 2D: 1.6 / 3.7 / 4.5 for p = 1 / 2 / 3), pressure at least p - 0.5 for p &gt;= 2 (measured 2.3 / 3.2; for p = 1,
        /// the pressure does not converge, see <see cref="PressureLimit"/>).
        /// </summary>
        static void CheckConvergence(string tag, int degree, int[] resolutions, TwoPhaseErrors[] errors) {
            double[] h = resolutions.Select(r => 1.0 / r).ToArray();
            double slopeVel = h.LogLogRegressionSlope(errors.Select(e => e.Velocity).ToArray());
            double slopePres = h.LogLogRegressionSlope(errors.Select(e => e.Pressure).ToArray());
            Console.WriteLine($"{tag}: convergence slopes (regression): velocity {slopeVel:0.##}, pressure {slopePres:0.##}");

            Assert.GreaterOrEqual(slopeVel, degree + 0.5, $"{tag}: convergence slope of the velocity error too low.");
            if(degree >= 2)
                Assert.GreaterOrEqual(slopePres, degree - 0.5, $"{tag}: convergence slope of the pressure error too low.");
        }
    }
}
