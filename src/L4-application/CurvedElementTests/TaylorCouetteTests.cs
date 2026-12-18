// What is tested: single-phase steady Taylor-Couette flow on curved cells (no interface, the level set is -1 everywhere), with XNSE
// (Stokes, Navier-Stokes) and XNSFE (Navier-Stokes with heat equation), on the rotationally periodic wedge (2D: Square_16,
// Square_Polar) and the cylinder wedge, also periodic in z (3D, Release only: Cube_64, Cube_Polar). Asserted against the exact
// solution: velocity error below a limit per degree and at most 20 times the best approximation, pressure (ignoring the mean) and
// temperature errors; velocity jumps across periodic edges at most 10 times the interior ones; and the linearization consistent
// with the residual evaluation at u and at 2u.
using System;
using System.Linq;
using System.Reflection;
using ilPSP;
using ilPSP.LinSolvers;
using ilPSP.Utils;
using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSFE_Solver;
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
using BoSSS.Solution.XdgTimestepping;
using BoSSS.Solution.XheatCommon;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Steady laminar Taylor-Couette flow on the curved grids of <see cref="CurvedWedgeHelpers.CreateGrid"/> and <see cref="CurvedWedgeHelpers.CreateGrid3D"/>,
    /// each test on polynomial (bicubic <see cref="CellType.Square_16"/>, tricubic <see cref="CellType.Cube_64"/>) and on exact polar
    /// (<see cref="CellType.Square_Polar"/>, <see cref="CellType.Cube_Polar"/>) cells
    /// </summary>
    [TestFixture]
    public static class TaylorCouetteTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        // radial extent of the grids of CurvedWedgeHelpers.CreateGrid and CreateGrid3D
        const double r_i = CurvedWedgeHelpers.InnerRadius, r_o = CurvedWedgeHelpers.OuterRadius;

        const double Omega_i = 1.0 / r_i, Omega_o = 0.0;

        const double mu = 1.0;
        const double rho = 1.0;

        const double T_i = 1.0, T_o = 0.0;

        /// <summary>
        /// Edge tags of the inner and outer wall; with <paramref name="heat"/>, the thermal boundary condition type is included.
        /// </summary>
        static (string inner, string outer) WallTags(bool heat) {
            string thermal = heat ? "_" + ThermalBcType.ConstantTemperature.ToString() : "";
            return (IncompressibleBcType.Velocity_Inlet.ToString() + thermal + "_inner", IncompressibleBcType.Wall.ToString() + thermal + "_outer");
        }

        /// <summary>
        /// Control object: single phase, steady.
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolution">grid refinement level</param>
        /// <param name="convection">false: Stokes, true: Navier-Stokes</param>
        /// <param name="D">spatial dimension: 2 (wedge) or 3 (cylinder wedge, periodic in z)</param>
        /// <param name="cellType">cell type of the grid</param>
        /// <param name="heat">true: edge tags with thermal boundary condition types, see <see cref="BuildHeatControl"/></param>
        static TC BuildControl<TC>(int degree, int resolution, bool convection, int D, CellType cellType, bool heat = false) where TC : XNSE_Control, new() {
            var C = new TC();
            C.DbPath = null;
            C.savetodb = false;
            C.ProjectName = "CurvedElementTests/TaylorCouette";

            C.SetDGdegree(degree);

            var (innerWallTag, outerWallTag) = WallTags(heat);
            C.GridFunc = delegate () {
                var grd = D == 3 ? CurvedWedgeHelpers.CreateGrid3D(resolution, cellType) : CurvedWedgeHelpers.CreateGrid(resolution, cellType: cellType);
                grd.DefineEdgeTags(delegate (double[] X) {
                    double r = Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
                    double tol = 1.0e-3 * (r_o - r_i);
                    if(Math.Abs(r - r_i) <= tol)
                        return innerWallTag;
                    if(Math.Abs(r - r_o) <= tol)
                        return outerWallTag;
                    throw new ArgumentOutOfRangeException($"unexpected boundary point ({X[0]}, {X[1]}), r = {r}");
                });
                return grd;
            };

            double uWall = Omega_i * r_i;
            foreach(string spc in new[] { "A", "B" }) {
                C.AddBoundaryValue(innerWallTag, $"VelocityX#{spc}", $"X => -{uWall} * X[1] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                C.AddBoundaryValue(innerWallTag, $"VelocityY#{spc}", $"X => +{uWall} * X[0] / Math.Sqrt(X[0]*X[0] + X[1]*X[1])", false);
                if(D == 3)
                    C.AddBoundaryValue(innerWallTag, $"VelocityZ#{spc}", "X => 0.0", false);
                C.AddBoundaryValue(outerWallTag);
            }

            C.AddInitialValue("Phi", -1.0);
            C.Option_LevelSetEvolution = LevelSetEvolution.None;
            C.Timestepper_LevelSetHandling = LevelSetHandling.None;

            C.PhysicalParameters.rho_A = rho;
            C.PhysicalParameters.rho_B = rho;
            C.PhysicalParameters.mu_A = mu;
            C.PhysicalParameters.mu_B = mu;
            C.PhysicalParameters.Sigma = 0.0;
            C.PhysicalParameters.IncludeConvection = convection;
            C.PhysicalParameters.Material = true;

            C.TimesteppingMode = AppControl._TimesteppingMode.Steady;

            C.LinearSolver = LinearSolverCode.direct_pardiso.GetConfig();
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;

            return C;
        }

        /// <summary>
        /// Control object for XNSFE: Taylor-Couette flow (see <see cref="BuildControl"/>) and heat equation with convection,
        /// with the temperatures <see cref="T_i"/>, <see cref="T_o"/> at the inner and outer wall.
        /// </summary>
        static XNSFE_Control BuildHeatControl(int degree, int resolution, int D, CellType cellType) {
            var C = BuildControl<XNSFE_Control>(degree, resolution, true, D, cellType, heat: true);

            var (innerWallTag, outerWallTag) = WallTags(true);
            foreach(string spc in new[] { "A", "B" }) {
                C.AddBoundaryValue(innerWallTag, $"Temperature#{spc}", $"X => {T_i}", false);
                C.AddBoundaryValue(outerWallTag, $"Temperature#{spc}", $"X => {T_o}", false);
            }

            C.ThermalParameters.rho_A = rho;
            C.ThermalParameters.rho_B = rho;
            C.ThermalParameters.k_A = 1.0;
            C.ThermalParameters.k_B = 1.0;
            C.ThermalParameters.c_A = 1.0;
            C.ThermalParameters.c_B = 1.0;
            C.ThermalParameters.IncludeConvection = true;
            C.ThermalParameters.hVap = 0.0;
            C.ThermalParameters.T_sat = 0.0;

            return C;
        }

        /// <summary>
        /// XDG field <paramref name="name"/> of the solver
        /// </summary>
        static XDGField GetField<T>(XNSE<T> solver, string name) where T : XNSE_Control, new() {
            return (XDGField)solver.CurrentState.Fields.Single(f => f.Identification == name);
        }

        /// <summary>
        /// Converts the species-A part of an XDG field of the solver into a standard DG field.
        /// </summary>
        static SinglePhaseField SpeciesA<T>(XNSE<T> solver, string name) where T : XNSE_Control, new() {
            var xf = GetField(solver, name);
            var u = new SinglePhaseField(xf.Basis.NonX_Basis, name);
            u.AccLaidBack(1.0, xf.GetSpeciesShadowField("A"));
            return u;
        }

        /// <summary>
        /// Error of the XDG field <paramref name="name"/> of the solver against <paramref name="exact"/> in species A, i.e. in the whole
        /// domain (the level set is negative everywhere), see <see cref="DGField_Norms.ErrorAgainstExact"/>;
        /// <see cref="NormType.L2noMean"/> ignores a constant offset (e.g. of the pressure).
        /// </summary>
        static double ErrorSpeciesA<T>(XNSE<T> solver, string name, ScalarFunction exact, NormType norm, int order) where T : XNSE_Control, new() {
            return GetField(solver, name).ErrorAgainstExact(spc => exact, norm, order, species: new[] { "A" });
        }

        /// <summary>
        /// \f$ \| M(u_0) u_0 + b(u_0) - f(u_0) \| \f$ at \f$ u_0 = \textrm{scale} \cdot u \f$, assembled by the timestepper
        /// (same check as in <see cref="NonlinearSolver"/>, which performs it only for every 10th/1000th evaluation in DEBUG/RELEASE)
        /// </summary>
        static (double Absolute, double Denominator, double NormF) LinearizationMismatch<T>(XNSE<T> solver, double scale) where T : XNSE_Control, new() {
            var tsb = solver.Timestepping.TimesteppingBase;
            var mi = typeof(XdgTimesteppingBase).GetMethod("AssembleMatrixCallback", BindingFlags.Instance | BindingFlags.NonPublic);
            var assemble = (OperatorEvalOrLin)Delegate.CreateDelegate(typeof(OperatorEvalOrLin), tsb, mi);

            DGField[] u0 = solver.CurrentState.Fields.Select(f => {
                var g = f.CloneAs();
                g.Scale(scale);
                return g;
            }).ToArray();

            double[] backup = solver.CurrentStateVector.ToArray();
            BlockMsrMatrix M;
            double[] b, f;
            try {
                assemble(out M, out b, out _, u0, true, out _);
                assemble(out _, out f, out _, u0, false, out _);
            } finally {
                solver.CurrentStateVector.SetV(backup);
            }

            var check = b.CloneAs();
            M.SpMV(1.0, new CoordinateVector(u0), 1.0, check);
            var err = check.CloneAs();
            err.AccV(-1.0, f);

            double normF = f.MPI_L2Norm();
            double comp = Math.Sqrt(Math.Max(normF, check.MPI_L2Norm()) * BLAS.MachineEps + BLAS.MachineEps);
            return (err.MPI_L2Norm(), comp, normF);
        }

        /// <summary>
        /// Steady Stokes flow
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolution">grid refinement level, see <see cref="CurvedWedgeHelpers.CreateGrid"/></param>
        /// <param name="cellType">bicubic or exact polar cells</param>
        [Test]
        public static void SteadyStokesOnPeriodicWedge([Values(1, 2, 3)] int degree, [Values(1, 2)] int resolution,
            [Values(CellType.Square_16, CellType.Square_Polar)] CellType cellType) {
            SteadyTaylorCouette(degree, resolution, convection: false, D: 2, cellType);
        }

        /// <summary>
        /// Steady Navier-Stokes flow
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="resolution">grid refinement level, see <see cref="CurvedWedgeHelpers.CreateGrid"/></param>
        /// <param name="cellType">bicubic or exact polar cells</param>
        [Test]
        public static void SteadyNavierStokesOnPeriodicWedge([Values(1, 2, 3)] int degree, [Values(1, 2)] int resolution,
            [Values(CellType.Square_16, CellType.Square_Polar)] CellType cellType) {
            SteadyTaylorCouette(degree, resolution, convection: true, D: 2, cellType);
        }

        /// <summary>
        /// Steady Stokes flow on the 3D cylinder wedge (periodic in z)
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="cellType">tricubic or exact polar cells</param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyStokesOnPeriodicCylinderWedge([Values(1, 2, 3)] int degree,
            [Values(CellType.Cube_64, CellType.Cube_Polar)] CellType cellType) {
            SteadyTaylorCouette(degree, 1, convection: false, D: 3, cellType);
        }

        /// <summary>
        /// Steady Navier-Stokes flow on the 3D cylinder wedge (periodic in z)
        /// </summary>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="cellType">tricubic or exact polar cells</param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyNavierStokesOnPeriodicCylinderWedge([Values(1, 2, 3)] int degree,
            [Values(CellType.Cube_64, CellType.Cube_Polar)] CellType cellType) {
            SteadyTaylorCouette(degree, 1, convection: true, D: 3, cellType);
        }

        /// <summary>
        /// Steady Navier-Stokes flow with heat equation (XNSFE): in addition to the checks of the flow,
        /// the temperature is compared to the exact solution, and the linearization includes the heat equation
        /// (convection with the velocity as parameter, rotated across periodic edges).
        /// </summary>
        /// <param name="degree">DG degree of velocity and temperature</param>
        /// <param name="cellType">bicubic or exact polar cells</param>
        [Test]
        public static void SteadyHeatOnPeriodicWedge([Values(1, 2)] int degree,
            [Values(CellType.Square_16, CellType.Square_Polar)] CellType cellType) {
            SteadyHeatTaylorCouette(degree, 1, D: 2, cellType);
        }

        /// <summary>
        /// Steady Navier-Stokes flow with heat equation (XNSFE) on the 3D cylinder wedge (periodic in z)
        /// </summary>
        /// <param name="degree">DG degree of velocity and temperature</param>
        /// <param name="cellType">tricubic or exact polar cells</param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyHeatOnPeriodicCylinderWedge([Values(1, 2, 3)] int degree,
            [Values(CellType.Cube_64, CellType.Cube_Polar)] CellType cellType) {
            SteadyHeatTaylorCouette(degree, 1, D: 3, cellType);
        }

        /// <summary>
        /// Common implementation of the tests with heat equation, in 2D and 3D.
        /// </summary>
        static void SteadyHeatTaylorCouette(int degree, int resolution, int D, CellType cellType) {
            var C = BuildHeatControl(degree, resolution, D, cellType);
            string tag = $"Navier-Stokes and heat, {D}D, {cellType}, degree {degree}, resolution {resolution}";

            using(var solver = new XNSFE()) {
                solver.Init(C);
                solver.RunSolverMode();
                CheckTaylorCouette(solver, tag, degree, true);

                // temperature: pure conduction in radial direction, since the velocity is azimuthal (u * grad(T) = 0)
                ScalarFunction TExact = delegate (MultidimensionalArray X, MultidimensionalArray TOut) {
                    int K = X.GetLength(0);
                    for(int k = 0; k < K; k++) {
                        double r = Math.Sqrt(X[k, 0] * X[k, 0] + X[k, 1] * X[k, 1]);
                        TOut[k] = T_o + (T_i - T_o) * Math.Log(r / r_o) / Math.Log(r_i / r_o);
                    }
                };
                double TErr = ErrorSpeciesA(solver, VariableNames.Temperature, TExact, NormType.L2, 2 * degree + 4);

                // best approximation in the same DG space
                var TProj = new SinglePhaseField(GetField(solver, VariableNames.Temperature).Basis.NonX_Basis);
                TProj.ProjectField(TExact);
                double TProjErr = TProj.L2Error(TExact, 2 * degree + 4);
                Console.WriteLine($"{tag}, Temperature: L2 error solution = {TErr:0.####e-00}, L2 error projection = {TProjErr:0.####e-00}, ratio = {TErr / TProjErr:0.##}");

                double TThreshold = degree switch { 1 => 1.0e-1, 2 => 1.0e-2, 3 => 1.0e-4, _ => throw new NotSupportedException() };
                Assert.Less(TErr, TThreshold, "L2 error of temperature too large.");
                Assert.LessOrEqual(TErr / TProjErr, 20.0, "L2 error of temperature too large compared to the best approximation.");
            }
        }

        /// <summary>
        /// Common implementation of the Stokes and Navier-Stokes tests, in 2D and 3D.
        /// </summary>
        static void SteadyTaylorCouette(int degree, int resolution, bool convection, int D, CellType cellType) {
            var C = BuildControl<XNSE_Control>(degree, resolution, convection, D, cellType);
            string tag = $"{(convection ? "Navier-Stokes" : "Stokes")}, {D}D, {cellType}, degree {degree}, resolution {resolution}";

            using(var solver = new XNSE()) {
                solver.Init(C);
                solver.RunSolverMode();
                CheckTaylorCouette(solver, tag, degree, convection);
            }
        }

        /// <summary>
        /// Checks of the converged Taylor-Couette solution: errors against the exact solution and the best approximation,
        /// velocity jumps across periodic edges and consistency of linearization and evaluation.
        /// </summary>
        static void CheckTaylorCouette<T>(XNSE<T> solver, string tag, int degree, bool convection) where T : XNSE_Control, new() {
            int D = solver.GridData.SpatialDimension;

            // number of periodic edges across MPI process boundaries
            {
                var gdat = solver.GridData;
                int Jup = gdat.iGeomCells.NoOfLocalUpdatedCells;
                int periodicEdges = 0, periodicEdgesAcrossProcs = 0;
                for(int e = 0; e < gdat.iGeomEdges.Count; e++) {
                    if(gdat.iGeomEdges.EdgeTags[e] < GridCommons.FIRST_PERIODIC_BC_TAG)
                        continue;
                    periodicEdges++;
                    if(gdat.iGeomEdges.CellIndices[e, 1] >= Jup)
                        periodicEdgesAcrossProcs++;
                }
                Console.WriteLine($"{tag}: {gdat.MpiSize} MPI process(es), periodic edges (local, summed over processes) = {periodicEdges.MPISum()}, of which across process boundaries = {periodicEdgesAcrossProcs.MPISum()}");
            }

            // linearization vs. evaluation, at the solution u and at 2*u
            double mismatchAtU = double.NaN, mismatchAt2u = double.NaN;
            foreach(double scale in new[] { 1.0, 2.0 }) {
                var m = LinearizationMismatch(solver, scale);
                Console.WriteLine($"{tag}, linearization mismatch at {scale}*u: absolute = {m.Absolute:0.####e-00}, relative = {m.Absolute / m.Denominator:0.####e-00} (comparison denominator {m.Denominator:0.####e-00}, |f(u)| = {m.NormF:0.####e-00})");
                if(scale == 1.0)
                    mismatchAtU = m.Absolute / m.Denominator; // |f(u)| ~ 0, therefore the NonlinearSolver's measure
                else
                    mismatchAt2u = m.Absolute / m.NormF;
            }

            var u = new SinglePhaseField[D];
            var velErr = new double[D];
            var projErr = new double[D];
            for(int d = 0; d < D; d++) {
                u[d] = SpeciesA(solver, VariableNames.Velocity_d(d));
                var exact = CurvedWedgeHelpers.TaylorCouetteVelocity(d, r_i, r_o, Omega_i, Omega_o);
                velErr[d] = ErrorSpeciesA(solver, VariableNames.Velocity_d(d), exact, NormType.L2, 2 * degree + 4);

                // best approximation in the same DG space
                var uProj = new SinglePhaseField(u[d].Basis);
                uProj.ProjectField(exact);
                projErr[d] = uProj.L2Error(exact, 2 * degree + 4);

                Console.WriteLine($"{tag}, {u[d].Identification}: L2 error solution = {velErr[d]:0.####e-00}, L2 error projection = {projErr[d]:0.####e-00}, ratio = {velErr[d] / projErr[d]:0.##}");
            }

            // pressure: only defined up to a constant (walls everywhere), i.e. the mean is ignored
            var pExact = CurvedWedgeHelpers.TaylorCouettePressure(convection ? rho : 0.0, r_i, r_o, Omega_i, Omega_o);
            double presErr = ErrorSpeciesA(solver, VariableNames.Pressure, pExact, NormType.L2noMean, 2 * degree + 4);
            Console.WriteLine($"{tag}, Pressure: L2 error (ignoring the mean) = {presErr:0.####e-00}");

            // continuity of the solution across the periodic boundary of the wedge
            var j = CurvedWedgeHelpers.VelocityJumps(u, 2 * degree + 2);
            double rmsPeriodic = j.Periodic / Math.Sqrt(j.LengthPeriodic);
            double rmsInterior = j.Interior / Math.Sqrt(j.LengthInterior);
            Console.WriteLine($"{tag}: RMS velocity jump per edge length: periodic (rotated) = {rmsPeriodic:0.####e-00}, interior = {rmsInterior:0.####e-00}");

            double velThreshold = degree switch { 1 => 1.0e-1, 2 => 1.0e-2, 3 => 1.0e-4, _ => throw new NotSupportedException() };
            for(int d = 0; d < D; d++) {
                Assert.Less(velErr[d], velThreshold, $"L2 error of {u[d].Identification} too large.");

                Assert.Less(projErr[d], 1.0e-2, $"L2 error of the projection of the exact {u[d].Identification} too large.");

                // ratio only for components with a non-trivial exact solution (u_z = 0 is represented exactly)
                if(projErr[d] > 0)
                    Assert.LessOrEqual(velErr[d] / projErr[d], 20.0, $"L2 error of {u[d].Identification} too large compared to the best approximation.");
            }
            Assert.Less(presErr, 1.0e-1, "L2 error of pressure too large.");

            // linearization at the solution: NonlinearSolver's warning threshold
            Assert.Less(mismatchAtU, 1.0, "linearization M(u0)*u0 + b(u0) is inconsistent with the evaluation f(u0) at the solution.");
            Assert.Greater(j.LengthPeriodic, 0.0, "no periodic edges found.");
            Assert.LessOrEqual(rmsPeriodic, 10 * rmsInterior, "velocity jump across periodic edges is too large compared to interior edges.");

            // linearization at 2*u, relative to |f|
            Assert.Less(mismatchAt2u, 1.0e-13, "linearization M(u0)*u0 + b(u0) is inconsistent with the evaluation f(u0) at 2*u.");
        }
    }
}
