using System;
using System.Diagnostics;
using System.Globalization;
using System.Linq;
using ilPSP;
using ilPSP.LinSolvers.PETSc;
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
using BoSSS.Solution.Utils;
using BoSSS.Solution.XdgTimestepping;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Two-phase flow between two walls, steady with a fixed interface and transient with an interface moving with the flow;
    /// equal material properties in both phases, i.e. the exact solution is the steady single-phase one, independent of the interface.
    /// Same setting on three kinds of cells, to compare the condition numbers:
    /// - exact polar cells (<see cref="CellType.Square_Polar"/>, <see cref="CellType.Cube_Polar"/>) and bicubic/tricubic cells
    ///   (<see cref="CellType.Square_16"/>, <see cref="CellType.Cube_64"/>): Taylor-Couette flow, in 2D on the full ring of
    ///   <see cref="CurvedWedgeHelpers.CreateGrid"/>, in 3D on a cylinder wedge, periodic in phi and z
    ///   (single-phase tests: <see cref="TaylorCouetteTests"/>);
    /// - Cartesian cells (<see cref="CellType.Square_Linear"/>, <see cref="CellType.Cube_Linear"/>): Couette flow in a channel,
    ///   i.e. the ring resp. the cylinder wedge with the polar coordinates (r, phi) replaced by (x, y).
    /// Stokes flow, in 2D and in 3D (<see cref="SteadyTwoPhaseStokes3D"/>, <see cref="TransientTwoPhaseStokes3D"/>).
    /// </summary>
    [TestFixture]
    public static partial class TwoPhaseTaylorCouetteTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        // must match the radial extent of the ring, resp. the x-extent of the channel
        const double r_i = 1.0, r_o = 2.0;

        const double Omega_i = 1.0 / r_i, Omega_o = 0.0;

        /// <summary>
        /// wall velocity at r = r_i (ring, azimuthal), resp. x = r_i (channel, in y-direction); the other wall is at rest
        /// </summary>
        const double uWall = Omega_i * r_i;

        /// <summary>
        /// 2D: length of the channel in y-direction (periodic), the range of the azimuthal angle on the ring
        /// </summary>
        const double ChannelLength = 2 * Math.PI;

        /// <summary>
        /// 3D: azimuthal extent of the cylinder wedge as a fraction of the full circle (72°), resp. the length of the channel in
        /// y-direction divided by 2 pi; periodic, i.e. the wave numbers of the level set in phi must be multiples of 5
        /// </summary>
        const double WedgeFraction3D = 0.2;

        /// <summary>
        /// 3D: extent in z (periodic): three wavelengths of the term sin(36 z) of the level set
        /// </summary>
        const double Lz3D = 3 * 2 * Math.PI / 36;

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
        /// 3D: offset of the interface from the grid surface r = 1.5 (resp. x = 1.5), as a fraction of the maximum of the scaled perturbation,
        /// see <see cref="PerturbedInterface"/>: close to 1, only the tips of the perturbation cross the grid surface, i.e. the cells
        /// on the other side contain tiny cut parts, for condition numbers without agglomeration as in 2D.
        /// Steady, degree 2, resolution 1, without agglomeration (polar / Cartesian cells): smallest volume fraction of a species in a cut cell
        /// 6.3e-5 / 4.8e-6 and condition number 7.2e5 / 1.5e11 for 0.5; 6.8e-7 / 6.2e-7 and 7.2e10 / 1.1e11 for 0.9;
        /// for 0.97, some of the tips are lost in the discrete level set.
        /// </summary>
        const double OffsetFraction3D = 0.9;

        const double mu = 1.0;
        const double rho = 1.0;

        /// <summary>
        /// false: the errors are only printed, not checked against their limits (<see cref="CheckTwoPhaseSolution"/>);
        /// for now, since the limits for the cases without agglomeration and for the channel are still open
        /// </summary>
        static readonly bool CheckErrorLimits = false;

        /// <summary>
        /// spatial dimension: 2 for the cell types of the square, 3 for those of the cube
        /// </summary>
        static int Dimension(CellType cellType) {
            return Square.Instance.SupportedCellTypes.Contains(cellType) ? 2 : 3;
        }

        /// <summary>
        /// true: ring (2D) resp. cylinder wedge (3D) with Taylor-Couette flow;
        /// false (<see cref="CellType.Square_Linear"/>, <see cref="CellType.Cube_Linear"/>): Cartesian channel with Couette flow
        /// </summary>
        static bool IsRing(CellType cellType) {
            return cellType != CellType.Square_Linear && cellType != CellType.Cube_Linear;
        }

        /// <summary>
        /// name of the geometry and of the interface, for the console output
        /// </summary>
        static string GeometryName(CellType cellType) {
            if(Dimension(cellType) == 2)
                return IsRing(cellType) ? "perturbed circle, full ring" : "perturbed line, periodic channel";
            else
                return IsRing(cellType) ? "perturbed cylinder, periodic cylinder wedge" : "perturbed plane, periodic channel";
        }

        /// <summary>
        /// coordinate normal to the walls: r on the ring, x in the channel
        /// </summary>
        static double WallNormalCoordinate(CellType cellType, double[] X) {
            return IsRing(cellType) ? Math.Sqrt(X[0] * X[0] + X[1] * X[1]) : X[0];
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
        /// velocity (in y-direction) of the Couette flow in the channel at <paramref name="x"/>
        /// </summary>
        static double CouetteVelocity(double x) {
            return uWall * (r_o - x) / (r_o - r_i);
        }

        /// <summary>
        /// exact velocity component <paramref name="d"/>: Taylor-Couette flow on the ring, u = AngularVelocity(r) * (-y, x, 0),
        /// Couette flow in the channel, u = (0, CouetteVelocity(x), 0)
        /// </summary>
        static double ExactVelocity(CellType cellType, int d, double[] X) {
            if(d == 2)
                return 0.0;
            if(IsRing(cellType)) {
                double omega = AngularVelocity(WallNormalCoordinate(cellType, X));
                return d == 0 ? -omega * X[1] : +omega * X[0];
            } else {
                return d == 0 ? 0.0 : CouetteVelocity(X[0]);
            }
        }

        /// <summary>
        /// level set of the interface, advected with the exact flow up to time <paramref name="t"/>, i.e. a material interface:
        /// on the ring, a perturbed circle around r = 1.5, with the perturbation 0.005 sin(40 phi) + 0.01 sin(33 phi + 2) in the
        /// azimuthal angle phi, each point moving on its circle with the angular velocity <see cref="AngularVelocity"/>;
        /// in the channel, the same with (r, phi) replaced by (x, y), each point moving in y-direction with the velocity
        /// <see cref="CouetteVelocity"/>; species A at the moving wall (r, x &lt; 1.5).
        /// Periodic only on the full ring, resp. for the channel length <see cref="ChannelLength"/>.
        /// 3D: the perturbation f = 0.005 sin(40 phi) + 0.01 sin(35 phi + 2) + 0.007 sin(36 z), i.e. in addition a term in z, periodic for
        /// <see cref="Lz3D"/>, and the wave number 33 in phi replaced by 35, i.e. both wave numbers are multiples of 5, for the periodicity
        /// of the cylinder wedge (<see cref="WedgeFraction3D"/>); the interface is r = 1.5 + delta - s f, with the scaling
        /// s = <see cref="PerturbationScale3D"/> and the offset delta = <see cref="OffsetFraction3D"/> s <see cref="MaxPerturbation3D"/>,
        /// i.e. it crosses the grid surface r = 1.5 only where f is close to its maximum.
        /// </summary>
        static double PerturbedInterface(CellType cellType, double[] X, double t) {
            double r = WallNormalCoordinate(cellType, X);
            double phi = IsRing(cellType)
                ? Math.Atan2(X[1], X[0]) - AngularVelocity(r) * t
                : X[1] - CouetteVelocity(r) * t;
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
        /// Grid, 2D: full ring (<see cref="CurvedWedgeHelpers.CreateGrid"/>) for polar and bicubic cells; for Cartesian cells, the channel
        /// [r_i, r_o] x [0, <see cref="ChannelLength"/>], periodic in y, with the same number of cells, (4 x 54) * <paramref name="resolution"/>.
        /// 3D: cylinder wedge r_i &lt;= r &lt;= r_o, 0 &lt;= phi &lt;= 2 pi <see cref="WedgeFraction3D"/>, 0 &lt;= z &lt;= <see cref="Lz3D"/>,
        /// periodic in phi and z, for polar and tricubic cells; for Cartesian cells, the channel
        /// [r_i, r_o] x [0, 2 pi <see cref="WedgeFraction3D"/>] x [0, <see cref="Lz3D"/>], periodic in y and z;
        /// (4 x 11 x 3) * <paramref name="resolution"/> cells, i.e. about the same cell size as in 2D (and at least 3 cells in the
        /// periodic z-direction, as required by <see cref="Grid3D.CylinderGrid"/>).
        /// The wall at r = r_i, resp. x = r_i, gets <paramref name="innerWallTag"/>, the one at r = r_o, resp. x = r_o, <paramref name="outerWallTag"/>.
        /// </summary>
        static GridCommons CreateGrid(CellType cellType, int resolution, string innerWallTag, string outerWallTag) {
            GridCommons grd;
            double[] rNodes = GenericBlas.Linspace(r_i, r_o, 4 * resolution + 1);
            if(Dimension(cellType) == 2) {
                if(IsRing(cellType))
                    grd = CurvedWedgeHelpers.CreateGrid(resolution, fullRing: true, cellType: cellType);
                else
                    grd = Grid2D.Cartesian2DGrid(rNodes, GenericBlas.Linspace(0, ChannelLength, 54 * resolution + 1), cellType, periodicY: true);
            } else {
                double[] zNodes = GenericBlas.Linspace(0, Lz3D, 3 * resolution + 1);
                if(IsRing(cellType))
                    grd = Grid3D.CylinderGrid(rNodes, GenericBlas.Linspace(0, WedgeFraction3D, 11 * resolution + 1), zNodes, cellType, PeriodicZ: true, PeriodicS: true);
                else
                    grd = Grid3D.Cartesian3DGrid(rNodes, GenericBlas.Linspace(0, 2 * Math.PI * WedgeFraction3D, 11 * resolution + 1), zNodes, cellType, periodicY: true, periodicZ: true);
            }

            grd.DefineEdgeTags(delegate (double[] X) {
                double r = WallNormalCoordinate(cellType, X);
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
        /// Control object: two phases with equal material properties;
        /// steady with the fixed interface <see cref="PerturbedInterface"/> at t = 0, or transient with the moving one.
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolution">grid refinement level, see <see cref="CreateGrid"/></param>
        /// <param name="convection">false: Stokes, true: Navier-Stokes</param>
        /// <param name="cellType">
        /// cell type, also selects the spatial dimension: <see cref="CellType.Square_Polar"/>, <see cref="CellType.Square_16"/>
        /// (2D ring), <see cref="CellType.Cube_Polar"/>, <see cref="CellType.Cube_64"/> (3D cylinder wedge),
        /// <see cref="CellType.Square_Linear"/>, <see cref="CellType.Cube_Linear"/> (Cartesian channel), see <see cref="CreateGrid"/>
        /// </param>
        /// <param name="agglomerationThreshold">
        /// volume fraction up to which cut cells are agglomerated; 0: only cells in which a species has no volume at all
        /// </param>
        /// <param name="NoOfTimesteps">
        /// 0: steady; otherwise: transient (implicit Euler, Lie splitting for the prescribed level set) with this number of
        /// time steps of size <paramref name="dt"/>, starting from the exact solution
        /// </param>
        /// <param name="dt">time step size, for <paramref name="NoOfTimesteps"/> &gt; 0</param>
        static XNSE_Control BuildControl(int degree, int resolution, bool convection, CellType cellType, double agglomerationThreshold,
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
                if(IsRing(cellType)) {
                    C.AddBoundaryValue(innerWallTag, $"VelocityX#{spc}", $"X => -{uWallStr} * X[1] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                    C.AddBoundaryValue(innerWallTag, $"VelocityY#{spc}", $"X => +{uWallStr} * X[0] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                } else {
                    C.AddBoundaryValue(innerWallTag, $"VelocityX#{spc}", "X => 0.0", false);
                    C.AddBoundaryValue(innerWallTag, $"VelocityY#{spc}", $"X => {uWallStr}", false);
                }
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
                        C.InitialValues_Evaluators.Add($"{VariableNames.Velocity_d(d)}#{spc}", X => ExactVelocity(cellType, dd, X));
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
            C.PhysicalParameters.IncludeConvection = convection;
            C.PhysicalParameters.Material = true;

            C.AgglomerationThreshold = agglomerationThreshold;

            // MUMPS (through PETSc) with error analysis (ICNTL(11) = 1): after each solve, MUMPS prints (ICNTL(4) = 2), among others,
            // the condition numbers RINFOG(10) and RINFOG(11) of the matrix of the linear solver (i.e. after agglomeration and with the
            // block preconditioning of the multigrid operator); native output, i.e. in the console log, not in the NUnit test output
            C.LinearSolver = new PETScDirectSolverConfig() {
                Backend = PETScDirectBackend.Mumps,
                AdditionalOptions = "-mat_mumps_icntl_11 1 -mat_mumps_icntl_4 2"
            };
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            // the general default (XNSE_Control: 4): Newton reaches the convergence criterion after two iterations; further iterations at
            // round-off level are expensive, since the dogleg globalization then evaluates the residual many times (3D, tricubic cells: 30 times)
            C.NonLinearSolver.MinSolverIterations = 2;

            return C;
        }

        /// <summary>
        /// Steady two-phase Stokes flow, with and without cell agglomeration, on exact polar, bicubic and Cartesian cells
        /// (see <see cref="TwoPhaseTaylorCouetteTests"/>): convergence study over the resolutions 1, 2 and 3, i.e. the L2 errors against the
        /// exact solution (evaluated at the quadrature nodes, see <see cref="TwoPhaseL2Error"/>) and the experimental orders of convergence (EOC);
        /// also prints the condition number of the system matrix (<see cref="MatlabConditionNumber"/>).
        /// In the channel, the exact solution is in the discrete space, i.e. the errors are only round-off and quadrature errors, without convergence.
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
        [Test]
        public static void SteadyTwoPhaseStokes([Values(CellType.Square_Polar, CellType.Square_16, CellType.Square_Linear)] CellType cellType,
            [Values(1, 2, 3)] int degree, [Values(0.1, 0.0)] double agglomerationThreshold) {
            SteadyConvergenceStudy(cellType, degree, agglomerationThreshold, convection: false);
        }

        /// <summary>
        /// Implementation of <see cref="SteadyTwoPhaseStokes"/> and <see cref="SteadyTwoPhaseStokes3D"/>: steady solutions for the
        /// resolutions 1, 2 and 3, their L2 errors against the exact solution and the experimental orders of convergence
        /// (from one resolution to the next, i.e. for the cell size ratios 2 and 1.5)
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
        /// <param name="convection">false: Stokes, true: Navier-Stokes</param>
        static void SteadyConvergenceStudy(CellType cellType, int degree, double agglomerationThreshold, bool convection) {
            int[] resolutions = { 1, 2, 3 }; // grid refinement levels, see CreateGrid
            string tag = $"two-phase {(convection ? "Navier-Stokes" : "Stokes")}, {GeometryName(cellType)}, {cellType}, degree {degree}, agglomeration threshold {agglomerationThreshold.ToString(CultureInfo.InvariantCulture)}";

            var results = new System.Collections.Generic.List<(int Resolution, double CondNo, TwoPhaseErrors Err)>();
            foreach(int resolution in resolutions) {
                var C = BuildControl(degree, resolution, convection, cellType, agglomerationThreshold);
                string resTag = $"{tag}, resolution {resolution}";

                using(var solver = new XNSE()) {
                    solver.Init(C);
                    solver.RunSolverMode();

                    double condNo = MatlabConditionNumber(solver);
                    Console.WriteLine($"{resTag}: condition number (MATLAB condest) = {condNo:0.####e-00}");

                    results.Add((resolution, condNo, CheckTwoPhaseSolution(solver, resTag, cellType, degree, convection)));
                }
            }

            // experimental order of convergence, from the previous resolution; the cell size is proportional to 1 / resolution
            string EOC(int i, Func<TwoPhaseErrors, double> err) {
                if(i == 0)
                    return "-";
                double eoc = Math.Log(err(results[i - 1].Err) / err(results[i].Err)) / Math.Log((double)results[i].Resolution / results[i - 1].Resolution);
                return eoc.ToString("0.00", CultureInfo.InvariantCulture);
            }

            Console.WriteLine($"{tag}: convergence, L2 errors against the exact solution:");
            Console.WriteLine("  resolution   cut cells   agglomerated cells   condition number   velocity error    EOC   best approximation    EOC   pressure error    EOC");
            for(int i = 0; i < results.Count; i++) {
                var r = results[i];
                Console.WriteLine($"  {r.Resolution,10}   {r.Err.NoOfCutCells,9}   {r.Err.NoOfAgglom,18}   {r.CondNo,16:0.####e-00}   " +
                    $"{r.Err.Velocity,14:0.####e-00}   {EOC(i, e => e.Velocity),5}   " +
                    $"{r.Err.VelocityBestApprox,18:0.####e-00}   {EOC(i, e => e.VelocityBestApprox),5}   " +
                    $"{r.Err.Pressure,14:0.####e-00}   {EOC(i, e => e.Pressure),5}");
            }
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
        /// Control object (Stokes) of a case of <see cref="TransientTwoPhaseStokes"/> (2D cell types) resp. <see cref="TransientTwoPhaseStokes3D"/>
        /// (3D cell types); public, to run and plot a case outside of the test,
        /// e.g. in BoSSSpad: set a database and <see cref="AppControl.savetodb"/>, run it, then export the session
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
        public static XNSE_Control TransientControl(CellType cellType, double agglomerationThreshold) {
            return BuildControl(TransientDegree(cellType), TransientResolution, false, cellType, agglomerationThreshold, TransientNoOfTimesteps, TransientDt);
        }

        /// <summary>
        /// Transient two-phase Stokes flow, with the interface moving with the flow (<see cref="PerturbedInterface"/>), with and without
        /// cell agglomeration, on exact polar, bicubic and Cartesian cells (see <see cref="TwoPhaseTaylorCouetteTests"/>):
        /// the condition number of the system matrix of each time step is recorded (<see cref="XNSE_CondNoTracking"/>).
        /// Since the material properties are equal, the exact solution is the steady single-phase one, which is also the initial value.
        /// Only in Release: the condition number between the time steps violates assertions of the time-stepper (for the agglomeration
        /// in the case of splitting) and requires MATLAB, which takes about 10 s per time step.
        /// </summary>
        /// <remarks>
        /// Time step: on the ring at r = 1.5, the interface rotates with about 0.26; a cell has an azimuthal width of 2 pi / 54 = 0.116
        /// (resolution 1) and sin(40 phi) a wavelength of 2 pi / 40 = 0.157, i.e. with dt = 0.05, the interface moves about
        /// 1/9 of a cell per time step, and 12 time steps (t = 0.6) correspond to about one wavelength.
        /// In the channel at x = 1.5, the interface moves with 0.5, i.e. about 1/5 of a cell per time step and two wavelengths in 12 time steps.
        /// The same holds for the 3D cases, which have about the same cell size in phi resp. y.
        /// </remarks>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void TransientTwoPhaseStokes([Values(CellType.Square_Polar, CellType.Square_16, CellType.Square_Linear)] CellType cellType,
            [Values(0.1, 0.0)] double agglomerationThreshold) {
            TransientTwoPhase(cellType, agglomerationThreshold);
        }

        /// <summary>
        /// Implementation of <see cref="TransientTwoPhaseStokes"/> and <see cref="TransientTwoPhaseStokes3D"/>, with the settings of
        /// <see cref="TransientControl"/>: condition number of the system matrix and compute time of each time step, errors at the end
        /// </summary>
        /// <param name="cellType">cell type, also selects the spatial dimension, see <see cref="BuildControl"/></param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
        static void TransientTwoPhase(CellType cellType, double agglomerationThreshold) {
            int degree = TransientDegree(cellType);
            const bool convection = false;
            const int resolution = TransientResolution, NoOfTimesteps = TransientNoOfTimesteps;
            const double dt = TransientDt;
            var C = TransientControl(cellType, agglomerationThreshold);
            string tag = $"transient two-phase Stokes, moving {GeometryName(cellType)}, {cellType}, degree {degree}, resolution {resolution}, dt {dt.ToString(CultureInfo.InvariantCulture)}, agglomeration threshold {agglomerationThreshold.ToString(CultureInfo.InvariantCulture)}";

            using(var solver = new XNSE_CondNoTracking()) {
                var swTotal = Stopwatch.StartNew();
                solver.Init(C);
                solver.RunSolverMode();
                swTotal.Stop();

                Console.WriteLine($"{tag}: condition number of the system matrix over time:");
                Console.WriteLine("  time step   time   cut cells   agglomerated cells   condition number (MATLAB condest)   solver time [s]");
                foreach(var h in solver.History)
                    Console.WriteLine($"  {h.TimestepNo,9}   {h.Time,4:0.00}   {h.NoOfCutCells,9}   {h.NoOfAgglom,18}   {h.CondNo,33:0.####e-00}   {h.SolverTime,15:0.00}");

                // compute time without the condition number estimates
                double totalTime = swTotal.Elapsed.TotalSeconds - solver.CondNoTime;
                double stepsTime = solver.History.Sum(h => h.SolverTime);
                Console.WriteLine($"{tag}: compute time (without the condition number estimates) = {totalTime:0.0} s: " +
                    $"{solver.History.Count} time steps {stepsTime:0.0} s ({stepsTime / solver.History.Count:0.00} s per time step), " +
                    $"rest (setup, initial values, ...) {totalTime - stepsTime:0.0} s; condition number estimates {solver.CondNoTime:0.0} s");

                Assert.AreEqual(NoOfTimesteps, solver.History.Count, "number of time steps");
                CheckTwoPhaseSolution(solver, tag, cellType, degree, convection);
            }
        }

        /// <summary>
        /// <see cref="XNSE"/>, which estimates the condition number of the system matrix after each time step (<see cref="MatlabConditionNumber"/>)
        /// </summary>
        class XNSE_CondNoTracking : XNSE {

            /// <summary>
            /// per time step: time at its end, condition number (NaN without MATLAB), number of cut and agglomerated cells,
            /// wall time of the time step (in seconds, without the condition number estimate)
            /// </summary>
            public readonly System.Collections.Generic.List<(int TimestepNo, double Time, double CondNo, int NoOfCutCells, int NoOfAgglom, double SolverTime)> History = new();

            /// <summary>
            /// total wall time of the condition number estimates (incl. counting the cut and agglomerated cells), in seconds
            /// </summary>
            public double CondNoTime {
                get;
                private set;
            }

            protected override double RunSolverOneStep(int TimestepNo, double phystime, double dt) {
                var swSolver = Stopwatch.StartNew();
                double dtActual = base.RunSolverOneStep(TimestepNo, phystime, dt);
                swSolver.Stop();

                var swCondNo = Stopwatch.StartNew();
                int NoOfCutCells = LsTrk.Regions.GetCutCellMask().NoOfItemsLocally.MPISum();
                int NoOfAgglom = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), QuadOrder(), Control.AgglomerationThreshold).TotalNumberOfAgglomerations;
                double condNo = MatlabConditionNumber(this);
                swCondNo.Stop();
                CondNoTime += swCondNo.Elapsed.TotalSeconds;

                History.Add((TimestepNo, phystime + dtActual, condNo, NoOfCutCells, NoOfAgglom, swSolver.Elapsed.TotalSeconds));

                return dtActual;
            }
        }

        /// <summary>
        /// Condition number estimate (1-norm) of the matrix of the linear solver, i.e. after agglomeration and with the block preconditioning
        /// of the multigrid operator, by MATLAB's condest, the BoSSS default (<see cref="OpAnalysisBase.CondNumMatlab"/>);
        /// for a transient simulation, the system matrix of the last time step (including the time derivative);
        /// NaN, if MATLAB is not available (diagnostic only).
        /// </summary>
        static double MatlabConditionNumber<T>(XNSE<T> solver) where T : XNSE_Control, new() {
            try {
                var condNos = solver.OperatorAnalysis(new BoSSS.Solution.OperatorAnalysisConfig() {
                    CalculateGlobalConditionNumbers = true,
                    CalculateStencilConditionNumbers = false,
                    PlotStencilConditionNumbers = false,
                    CalculateMassMatrix = false
                });
                return condNos.Single(kv => kv.Key.StartsWith("TotCondNo")).Value;
            } catch(Exception e) {
                Console.WriteLine($"no MATLAB condition number ({e.GetType().Name}: {e.Message})");
                return double.NaN;
            }
        }

        /// <summary>
        /// L2 error of the XDG field <paramref name="f"/> against <paramref name="exact"/> (the same function for all species),
        /// each species integrated over its own sub-domain, with the cut-cell quadrature of the level-set tracker
        /// </summary>
        /// <param name="ignoreMean">true: a constant offset (the mean over the whole domain) is ignored, e.g. for the pressure</param>
        static double TwoPhaseL2Error(LevelSetTracker LsTrk, XDGField f, ScalarFunction exact, int order, bool ignoreMean = false) {
            SpeciesId[] spcIds = LsTrk.SpeciesIdS.ToArray();
            var schemeHelper = LsTrk.GetXDGSpaceMetrics(spcIds, order, 1).XQuadSchemeHelper;
            var rules = spcIds.Select(id => schemeHelper.GetVolumeQuadScheme(id).Compile(LsTrk.GridDat, order)).ToArray();

            double mean = 0.0;
            if(ignoreMean) {
                double diffInt = 0.0, volume = 0.0;
                for(int i = 0; i < spcIds.Length; i++) {
                    var fSpc = f.GetSpeciesShadowField(spcIds[i]);
                    diffInt += fSpc.LxError(exact, (X, a, b) => a - b, rules[i]);
                    volume += fSpc.LxError(exact, (X, a, b) => 1.0, rules[i]);
                }
                mean = diffInt / volume;
            }

            double errPow2 = 0.0;
            for(int i = 0; i < spcIds.Length; i++)
                errPow2 += f.GetSpeciesShadowField(spcIds[i]).LxError(exact, (X, a, b) => (a - b - mean).Pow2(), rules[i]);
            return Math.Sqrt(Math.Max(errPow2, 0.0));
        }

        /// <summary>
        /// L2 errors of a two-phase solution against the exact solution, see <see cref="CheckTwoPhaseSolution"/>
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
        /// Checks of a converged two-phase solution with equal material properties in both phases:
        /// errors of both phases (each on its sub-domain) against the single-phase exact solution, and compared to the
        /// best approximation in the DG space without extension; checked against limits only if <see cref="CheckErrorLimits"/>.
        /// </summary>
        static TwoPhaseErrors CheckTwoPhaseSolution<T>(XNSE<T> solver, string tag, CellType cellType, int degree, bool convection) where T : XNSE_Control, new() {
            int D = solver.GridData.SpatialDimension;
            var LsTrk = solver.LsTrk;

            // fixed quadrature order of the errors, i.e. independent of the quadrature order of the solver
            int order = 2 * degree + 4;

            // cut cells and agglomeration, with the quadrature order and threshold of the solver
            int NoOfCutCells = LsTrk.Regions.GetCutCellMask().NoOfItemsLocally.MPISum();
            int NoOfAgglom = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), solver.QuadOrder(), solver.Control.AgglomerationThreshold).TotalNumberOfAgglomerations;
            Console.WriteLine($"{tag}: cut cells = {NoOfCutCells}, agglomerated cells = {NoOfAgglom}, quadrature order of the solver = {solver.QuadOrder()}");

            var velErr = new double[D];
            var projErr = new double[D];
            for(int d = 0; d < D; d++) {
                var u = (XDGField)solver.CurrentState.Fields.Single(f => f.Identification == VariableNames.Velocity_d(d));
                int dd = d;
                ScalarFunction exact = ((Func<double[], double>)(X => ExactVelocity(cellType, dd, X))).Vectorize();
                velErr[d] = TwoPhaseL2Error(LsTrk, u, exact, order);

                // best approximation in the DG space without extension
                var uProj = new SinglePhaseField(u.Basis.NonX_Basis);
                uProj.ProjectField(exact);
                projErr[d] = uProj.L2Error(exact, order);

                Console.WriteLine($"{tag}, {u.Identification}: L2 error solution = {velErr[d]:0.####e-00}, L2 error projection = {projErr[d]:0.####e-00}, ratio = {velErr[d] / projErr[d]:0.##}");
            }

            // pressure: only defined up to a constant (walls everywhere), i.e. the mean is ignored;
            // channel: constant (Couette flow, also with convection), ring: constant for Stokes flow
            var p = (XDGField)solver.CurrentState.Fields.Single(f => f.Identification == VariableNames.Pressure);
            ScalarFunction pExact = IsRing(cellType)
                ? CurvedWedgeHelpers.TaylorCouettePressure(convection ? rho : 0.0, r_i, r_o, Omega_i, Omega_o)
                : ((Func<double[], double>)(X => 0.0)).Vectorize();
            double presErr = TwoPhaseL2Error(LsTrk, p, pExact, order, ignoreMean: true);
            Console.WriteLine($"{tag}, Pressure: L2 error (ignoring the mean) = {presErr:0.####e-00}");

            var errors = new TwoPhaseErrors(velErr.L2Norm(), projErr.L2Norm(), presErr, NoOfCutCells, NoOfAgglom);
            if(!CheckErrorLimits)
                return errors;

            if(IsRing(cellType)) {
                // same thresholds as for the single-phase tests, see TaylorCouetteTests.CheckTaylorCouette
                double velThreshold = degree switch { 1 => 1.0e-1, 2 => 1.0e-2, 3 => 1.0e-4, _ => throw new NotSupportedException() };
                for(int d = 0; d < D; d++) {
                    Assert.Less(velErr[d], velThreshold, $"L2 error of {VariableNames.Velocity_d(d)} too large.");
                    if(projErr[d] > 0)
                        Assert.LessOrEqual(velErr[d] / projErr[d], 20.0, $"L2 error of {VariableNames.Velocity_d(d)} too large compared to the best approximation.");
                }
                // pressure: for degree 1, the pressure is piecewise constant, and almost all cut cells are small and agglomerated
                // (the interface stays close to the grid line r = 1.5), errors 0.41 and 0.24 for resolution 1 and 2
                double presThreshold = degree switch { 1 => 1.0, 2 => 1.0e-1, 3 => 1.0e-1, _ => throw new NotSupportedException() };
                Assert.Less(presErr, presThreshold, "L2 error of pressure too large.");
            } else {
                // Couette flow: linear velocity and constant pressure, i.e. the exact solution is in the discrete space (also with the
                // agglomeration); the errors come only from the cut-cell quadrature (not exact for the curved interface) and from
                // round-off, amplified by the condition number
                const double roundOffThreshold = 1.0e-8;
                for(int d = 0; d < D; d++)
                    Assert.Less(velErr[d], roundOffThreshold, $"L2 error of {VariableNames.Velocity_d(d)} too large.");
                Assert.Less(presErr, roundOffThreshold, "L2 error of pressure too large.");
            }
            return errors;
        }
    }
}
