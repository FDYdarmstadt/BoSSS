using BoSSS.Foundation.XDG;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.XNSECommon;
using NUnit.Framework;
using System;
using System.Linq;
using System.Runtime.ExceptionServices;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Single-run tests for <see cref="PlanarCouetteNavierSlipTilted"/>: same exact
    /// (affine) solution as <see cref="PlanarCouetteNavierSlipTests"/>, but with the interface
    /// normal off-axis instead of (0,1). Distinguishes whether an error is caused by the
    /// projection algebra's handling of a non-axis-aligned normal, or is genuinely tied to interface curvature.
    ///
    /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone, to verify the (unchanged) Navier-slip
    /// formulation of this repository; see <c>.agent/miao/navier-slip-planar-oldform/</c>.
    /// Note that the tilted interface also cuts the left/right Dirichlet walls, i.e. there are cut boundary cells.
    /// </summary>
    [TestFixture]
    static public class PlanarCouetteNavierSlipTiltedTests {

        //[Test] // known to fail: inconsistent boundary data on cut boundary cells (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_10Steps_P2() {
            var (names, errors) = RunOnce(2, 3, 10, 0.1, 1.0);

            // Should be near machine/Newton precision for this exactly-representable affine
            // solution, same expectation as the untilted PlanarCouetteNavierSlip test.
            for(int i = 0; i < errors.Length; i++) {
                Assert.Less(errors[i], 1e-3, $"L2 error of '{names[i]}' is much larger than expected for an exactly-representable affine solution.");
            }
        }

        /// <summary>
        /// h=3 vs h=4, no pass/fail gate.
        /// </summary>
        //[Test] // known to fail: inconsistent boundary data on cut boundary cells (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_ConvergenceCheck_P2() {
            var (namesCoarse, errorsCoarse) = RunOnce(2, 3, 10, 0.1, 1.0);
            var (namesFine, errorsFine) = RunOnce(2, 4, 10, 0.1, 1.0);

            Console.WriteLine("--- h=3 vs h=4 comparison ---");
            for(int i = 0; i < errorsCoarse.Length; i++) {
                int j = Array.IndexOf(namesFine, namesCoarse[i]);
                Console.WriteLine($"{namesCoarse[i],-14} h=3: {errorsCoarse[i]:E6}\th=4: {errorsFine[j]:E6}\tratio: {errorsCoarse[i] / errorsFine[j]:F3}");
            }
        }

        /// <summary>
        /// Control test for <see cref="PlanarCouetteNavierSlipTilted_ConvergenceCheck_P2"/> -- same tilted
        /// geometry, grid and BC machinery, but with slipLength=0 (exact no-slip limit; the
        /// control file computes betaS_A=mu_A/slipLength=Infinity, so ZLS.cs's
        /// sliplength=mu_A/betaS_A evaluates to exactly 0.0, hitting NavierCauchyBoundary's
        /// no-slip branch, i.e. <c>NoSlipVelocityPenaltyFormTangential</c> + <c>NoSlipVelocityPenaltyFormNormal</c>).
        /// </summary>
        //[Test] // known to fail: inconsistent boundary data on cut boundary cells (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_NoSlip_ConvergenceCheck_P2() {
            var (namesCoarse, errorsCoarse) = RunOnce(2, 3, 10, 0.1, 1.0, slipLength: 0.0);
            var (namesFine, errorsFine) = RunOnce(2, 4, 10, 0.1, 1.0, slipLength: 0.0);

            Console.WriteLine("--- no-slip control: h=3 vs h=4 comparison ---");
            for(int i = 0; i < errorsCoarse.Length; i++) {
                int j = Array.IndexOf(namesFine, namesCoarse[i]);
                Console.WriteLine($"{namesCoarse[i],-14} h=3: {errorsCoarse[i]:E6}\th=4: {errorsFine[j]:E6}\tratio: {errorsCoarse[i] / errorsFine[j]:F3}");
            }
        }

        /// <summary>
        /// theta chosen such that tan(theta)=0.6: at h=3 (6 nodes, node spacing 0.8), the interface's
        /// crossing point on the left/right walls (y=+-2*tan(theta)=+-1.2) lands exactly on a
        /// grid node, so no boundary cell is cut by the interface.
        /// (Only valid at h=3.)
        /// The exact (affine) solution is in the discrete space, so the errors are at round-off level (1e-16 to 1e-13, 2026-11);
        /// gate as in <see cref="PlanarCouetteNavierSlipTests.PlanarCouetteNavierSlip_P2"/>.
        /// </summary>
        [Test]
        public static void PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_P2() {
            var (names, errors) = RunOnce(2, 3, 10, 0.1, 1.0, theta: Math.Atan(0.6));
            for(int i = 0; i < errors.Length; i++) {
                Console.WriteLine($"{names[i],-14}: {errors[i]:E6}");
            }
            for(int i = 0; i < errors.Length; i++) {
                Assert.Less(errors[i], 1e-3, $"L2 error of '{names[i]}' is much larger than expected for an exactly-representable affine solution.");
            }
        }

        /// <summary>
        /// New (2026-11-09): grid-aligned variants of <see cref="PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_P2"/>,
        /// for several meshes and slip lengths; no pass/fail gate, results are reported (line 'PLANAR-RESULT').
        /// The tilt angle is chosen such that the interface meets the left/right walls exactly at grid nodes
        /// (y = -+2 tan(theta)), i.e. no boundary cell is cut:
        /// tan(theta) = 0.6 for h = 3 (nodes -2 + k*0.8) and h = 8 (nodes -2 + k*4/15),
        /// tan(theta) = 3/7 for h = 4 (nodes -2 + k*4/7).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_Sweep_P2([Values(3, 4, 8)] int h, [Values(0.05, 0.5, 50.0)] double slipLength) {
            double tanTheta = h == 4 ? 3.0 / 7.0 : 0.6;
            RunOnceFull(2, h, 10, 0.1, 1.0, slipLength: slipLength, theta: Math.Atan(tanTheta));
        }

        /// <summary>
        /// <see cref="PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_Sweep_P2"/> with the Nitsche-type discretization of the Navier-slip condition,
        /// <see cref="NavierSlipFormulation.NitscheRobin"/> (the default of ZLS_Control since 2026-11-14; the other variants of this test set ResidualPenalty explicitly).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_Sweep_NitscheRobin_P2([Values(3, 4, 8)] int h, [Values(0.05, 0.5, 50.0)] double slipLength) {
            double tanTheta = h == 4 ? 3.0 / 7.0 : 0.6;
            RunOnceFull(2, h, 10, 0.1, 1.0, slipLength: slipLength, theta: Math.Atan(tanTheta), formulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// Finer mesh (h=6), at the original theta=20deg.
        /// </summary>
        //[Test] // known to fail: inconsistent boundary data on cut boundary cells (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_FinerMesh_P2() {
            var (names, errors) = RunOnce(2, 6, 10, 0.1, 1.0);
            for(int i = 0; i < errors.Length; i++) {
                Console.WriteLine($"{names[i],-14}: {errors[i]:E6}");
            }
        }

        /// <summary>
        /// Small tilt angle (2deg) at h=3.
        /// </summary>
        //[Test] // known to fail: inconsistent boundary data on cut boundary cells (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_SmallAngle_P2() {
            var (names, errors) = RunOnce(2, 3, 10, 0.1, 1.0, theta: 2.0 * Math.PI / 180.0);
            for(int i = 0; i < errors.Length; i++) {
                Console.WriteLine($"{names[i],-14}: {errors[i]:E6}");
            }
        }

        /// <summary>
        /// theta=0 exactly, but with the non-periodic, 4-tag box of the tilted test (instead of the
        /// periodic 2-tag box of <see cref="PlanarCouetteNavierSlipTests"/>): separates effects of the
        /// tilt from effects of the side walls.
        /// </summary>
        //[Test] // diagnostic, no gate; not exact because of inconsistent boundary data on the side walls (test setup); see .agent/miao/navier-slip-planar-oldform/FINDINGS.md
        public static void PlanarCouetteNavierSlipTilted_ZeroAngle_P2() {
            var (names, errors) = RunOnce(2, 3, 10, 0.1, 1.0, theta: 0.0);
            for(int i = 0; i < errors.Length; i++) {
                Console.WriteLine($"{names[i],-14}: {errors[i]:E6}");
            }
        }

        public static (string[] names, double[] errors) RunOnce(int p, int h, int NoOfTimesteps, double BeamDensity, double dt, double? slipLength = null, double? theta = null) {
            var R = RunOnceFull(p, h, NoOfTimesteps, BeamDensity, dt, slipLength, theta);
            return (PlanarCouetteRunResult.L2ErrorNames.ToArray(), R.L2Errors);
        }

        /// <summary>
        /// Tilted counterpart of <see cref="PlanarCouetteNavierSlipTests.PlanarCouetteFreeSlip_BodyForce_P2"/>: free slip with body forces in the tangential
        /// direction, steady from zero, tan(theta) = 0.6 as in <see cref="PlanarCouetteNavierSlipTilted_NoCutBoundaryCell_P2"/>; the exact solution is quadratic in eta,
        /// i.e. in the discrete space for p = 2; normal and tangential directions are not aligned with the mesh.
        /// See .agent/miao/free-slip-interface.
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void PlanarCouetteFreeSlipTilted_BodyForce_NoCutBoundaryCell_P2() {
            var R = RunOnceFull(2, 3, 1, 0.1, 1.0, slipLength: double.PositiveInfinity, theta: Math.Atan(0.6), formulation: NavierSlipFormulation.NitscheRobin,
                fA: PlanarCouetteNavierSlipTests.FreeSlipBodyForceFluid, fC: PlanarCouetteNavierSlipTests.FreeSlipBodyForceSolid, steadyFromZero: true);
            for(int i = 0; i < R.L2Errors.Length; i++) {
                Assert.Less(R.L2Errors[i], 1e-10, $"L2 error of '{PlanarCouetteRunResult.L2ErrorNames[i]}' is much larger than expected for an exactly-representable solution.");
            }
        }

        /// <param name="fA">body force density in the tangential direction in the fluid, see <see cref="PlanarCouetteNavierSlipTilted.fA"/></param>
        /// <param name="fC">body force density in the tangential direction in the solid, see <see cref="PlanarCouetteNavierSlipTilted.fC"/></param>
        /// <param name="steadyFromZero">
        /// steady state in a single step, starting from zero (<see cref="FSTC.SteadyFromZero"/>); <paramref name="NoOfTimesteps"/> and <paramref name="dt"/> are ignored
        /// </param>
        public static PlanarCouetteRunResult RunOnceFull(int p, int h, int NoOfTimesteps, double BeamDensity, double dt, double? slipLength = null, double? theta = null,
            NavierSlipFormulation formulation = NavierSlipFormulation.ResidualPenalty,
            double fA = 0.0, double fC = 0.0, bool steadyFromZero = false) {
            BoSSS.Solution.Application.DeleteOldPlotFiles();

            var tst = new PlanarCouetteNavierSlipTilted();
            if(slipLength.HasValue)
                tst.slipLength = slipLength.Value;
            if(theta.HasValue)
                tst.theta = theta.Value;
            tst.fA = fA;
            tst.fC = fC;
            var C = ZwoLevelSetSolver.Tests.FSTC.PlanarCouetteNavierSlipTilted(tst, p, h, BeamDensity, NoOfTimesteps, dt);
            C.NavierSlipFormulation = formulation;
            if(double.IsPositiveInfinity(tst.slipLength)) {
                // free slip: the tangential condition is the natural condition of the viscous terms, physical only with the fully symmetric form
                C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.FullySymmetric;
            }
            if(steadyFromZero) {
                ZwoLevelSetSolver.Tests.FSTC.SteadyFromZero(C, tst.SpatialDimension);
                NoOfTimesteps = C.NoOfTimesteps;
                dt = double.PositiveInfinity;
            }
            var newton = new NewtonIterationMonitor();
            C.NonLinearSolver.CustomIterationCallback += newton.Callback;

            double thetaDeg = tst.theta * 180.0 / Math.PI;
            string name = $"PlanarCouetteNavierSlipTilted(p={p},h={h},steps={NoOfTimesteps},rhoC={BeamDensity},dt={dt},l={tst.slipLength},theta={thetaDeg:0.####}deg"
                + (formulation != NavierSlipFormulation.ResidualPenalty ? $",form={formulation}" : "")
                + (fA != 0.0 || fC != 0.0 ? $",fA={fA},fC={fC}" : "") + (steadyFromZero ? ",steadyFromZero" : "") + ")";
            Console.WriteLine($"{name}: exact solution a = {tst.a:R}, b = {tst.b:R}, c = {tst.c:R}, d = {tst.d:R}");

            using(var solver = new ZLS()) {
                solver.Init(C);
                Exception solverFailure = null;
                try {
                    solver.RunSolverMode();
                } catch(Exception e) {
                    // evaluate and report anyway, re-throw below
                    solverFailure = e;
                    Console.WriteLine($"{name}: solver failed: {e.GetType().Name}: {e.Message}");
                }

                // probe points on the interface: X = s*t
                double[] t = new[] { tst.tx, tst.ty };
                double[] n = new[] { -tst.nx, -tst.ny }; // fluid -> solid
                double[] sProbe = new[] { -1.7, -0.9, 0.1, 0.65, 1.3 };
                double[][] interfacePoints = sProbe.Select(s => new[] { s * t[0], s * t[1] }).ToArray();

                var R = PlanarCouetteDiagnostics.Evaluate(solver, C, newton, name, p, h, tst.slipLength, thetaDeg, dt, NoOfTimesteps, BeamDensity,
                    exactSlip: tst.b, exactShearRate: tst.a, tangent: t, normalFluidToSolid: n,
                    interfacePoints: interfacePoints, exactPressure: tst.GetPress);
                if(solverFailure != null)
                    R.SolverSuccess = false;
                PlanarCouetteDiagnostics.Print(R);

                // probe the solid's own Pressure field well away from any boundary/interface
                // (X=(0,-1), deep inside species C for theta up to ~40deg)
                var pressureField = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == "Pressure");
                var pressureSolid = pressureField.GetSpeciesShadowField("C");
                double probedPressure = pressureSolid.ProbeAt(0.0, -1.0);
                Console.WriteLine($"h={h} Solid Pressure at (0,-1) (exact=0): {probedPressure}");

                if(solverFailure != null)
                    ExceptionDispatchInfo.Capture(solverFailure).Throw();

                return R;
            }
        }
    }
}
