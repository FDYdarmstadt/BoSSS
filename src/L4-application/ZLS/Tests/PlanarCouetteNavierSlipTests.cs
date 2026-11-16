using BoSSS.Foundation.XDG;
using BoSSS.Solution.Statistic;
using NUnit.Framework;
using System;
using System.Linq;
using System.Runtime.ExceptionServices;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Single-run tests for <see cref="PlanarCouetteNavierSlip"/>: the exact solution
    /// is exactly linear in y, so a P&gt;=1 DG basis can represent it exactly -- the L2 error
    /// should be near machine/Newton precision, with no need for a multi-mesh convergence-slope check.
    /// A large error here isolates a defect in the flat-interface Navier-slip weak form itself, independent of
    /// curvature, cut-cell geometry near a curved interface, or the elastic-solid coupling.
    ///
    /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone, to verify the (unchanged) Navier-slip
    /// formulation of this repository (residual penalty, <c>NavierSlipVelocityPenaltyForm</c>);
    /// the slip-length sweep (<see cref="PlanarCouetteNavierSlip_SlipLengthSweep_P2"/>) is new.
    /// See <c>.agent/miao/navier-slip-planar-oldform/</c>.
    /// </summary>
    [TestFixture]
    static public class PlanarCouetteNavierSlipTests {

        [Test]
        public static void PlanarCouetteNavierSlip_P2() {
            RunOnce(2, 3, 20, 0.1, 1.0);
        }

        /// <summary>
        /// Diagnostic: initial condition is already set to the exact solution (see control file).
        /// Running just 1-2 timesteps isolates the *one-step* drift away from that state, without
        /// 20 steps of accumulated error muddying the picture.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_P2() {
            RunOnce(2, 3, 1, 0.1, 1.0);
        }

        /// <summary>
        /// Same one-step diagnostic, but with the solid's density made negligible to remove
        /// elastodynamic inertia entirely.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_MasslessSolid_P2() {
            RunOnce(2, 3, 1, 1e-6, 1.0);
        }

        /// <summary>
        /// Diagnostic: with dt -> very large, BDF's time-derivative term (~1/dt) becomes
        /// negligible relative to the static/spatial terms, so a single Newton solve effectively
        /// solves the *steady* residual directly, bypassing time-integration almost entirely.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_HugeDt_P2() {
            RunOnce(2, 3, 1, 0.1, 1e8);
        }

        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_Dt10_P2() {
            RunOnce(2, 3, 1, 0.1, 10.0);
        }

        /// <summary>
        /// Diagnostic: remove the solid entirely (interface pushed far below the domain), so
        /// species A fills the whole [-Dp,H] range with plain Dirichlet velocity BCs top and
        /// bottom, matching the same linear profile. No interface/Navier-slip term is active
        /// (species C has zero measure) -- isolates the bulk fluid equations and boundary conditions.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_NoSolid_P2() {
            RunOnce(2, 3, 1, 0.1, 1.0, noSolid: true);
        }

        /// <summary>
        /// Mirror image of the noSolid diagnostic: remove the fluid entirely (interface pushed
        /// far above the domain), so species C fills the whole [-Dp,H] range with plain
        /// Dirichlet displacement BCs top and bottom, matching the same linear profile w(y).
        /// Tests the solid's own bulk equations in isolation.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_OneStep_NoFluid_P2() {
            RunOnce(2, 3, 1, 0.1, 1.0, noFluid: true);
        }

        /// <summary>
        /// 10 timesteps, initial value = exact solution.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_10Steps_P2() {
            RunOnce(2, 3, 10, 0.1, 1.0);
        }

        /// <summary>
        /// Slip length versus mesh size (new, 2026-11-09): one step, initial value = exact solution,
        /// with dt = 1e8 (effectively steady) and dt = 1,
        /// for slip lengths much smaller to much larger than the cell size.
        /// No pass/fail gate on the errors -- the results are reported (console output, line 'PLANAR-RESULT').
        /// If the formulation tended to no-slip under refinement, the computed slip velocity would tend to 0.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_SlipLengthSweep_P2([Values(0.05, 0.5, 5.0, 50.0)] double slipLength, [Values(2, 3, 4, 8)] int h, [Values(1e8, 1.0)] double dt) {
            RunOnce(2, h, 1, 0.1, dt, slipLength: slipLength, assertErrors: false);
        }

        /// <summary>
        /// p = 3 case of <see cref="PlanarCouetteNavierSlip_SlipLengthSweep_P2"/>.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_SlipLengthSweep_P3() {
            RunOnce(3, 3, 1, 0.1, 1e8, slipLength: 0.5, assertErrors: false);
        }

        /// <summary>
        /// Like <see cref="PlanarCouetteNavierSlip_SlipLengthSweep_P2"/>, but with velocity and displacement initialized to zero,
        /// so that the steady solution is not just "kept" from an exact initial value.
        /// After one step, the solution still differs from the steady one by the time-derivative term, O(1/dt);
        /// this remainder is reduced by further steps.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_ZeroInitial_HugeDt_P2([Values(0.5, 50.0)] double slipLength, [Values(3, 8)] int h, [Values(1, 3)] int NoOfTimesteps) {
            RunOnce(2, h, NoOfTimesteps, 0.1, 1e8, slipLength: slipLength, assertErrors: false, zeroInitial: true);
        }

        /// <summary>
        /// <see cref="PlanarCouetteNavierSlip_P2"/> with the Nitsche-type discretization of the Navier-slip condition,
        /// <see cref="NavierSlipFormulation.NitscheRobin"/> (the default of ZLS_Control since 2026-11-14; the other variants of this test set ResidualPenalty explicitly).
        /// </summary>
        [Test]
        public static void PlanarCouetteNavierSlip_NitscheRobin_P2() {
            RunOnce(2, 3, 20, 0.1, 1.0, formulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// <see cref="PlanarCouetteNavierSlip_SlipLengthSweep_P2"/> with <see cref="NavierSlipFormulation.NitscheRobin"/> (the default of ZLS_Control since 2026-11-14; the other variants of this test set ResidualPenalty explicitly).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_SlipLengthSweep_NitscheRobin_P2([Values(0.05, 0.5, 5.0, 50.0)] double slipLength, [Values(2, 3, 4, 8)] int h, [Values(1e8, 1.0)] double dt) {
            RunOnce(2, h, 1, 0.1, dt, slipLength: slipLength, assertErrors: false, formulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// <see cref="PlanarCouetteNavierSlip_ZeroInitial_HugeDt_P2"/> with <see cref="NavierSlipFormulation.NitscheRobin"/> (the default of ZLS_Control since 2026-11-14; the other variants of this test set ResidualPenalty explicitly).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); see .agent/miao/navier-slip-planar-oldform
        public static void PlanarCouetteNavierSlip_ZeroInitial_HugeDt_NitscheRobin_P2([Values(0.5, 50.0)] double slipLength, [Values(3, 8)] int h, [Values(1, 3)] int NoOfTimesteps) {
            RunOnce(2, h, NoOfTimesteps, 0.1, 1e8, slipLength: slipLength, assertErrors: false, zeroInitial: true, formulation: NavierSlipFormulation.NitscheRobin);
        }

        public static PlanarCouetteRunResult RunOnce(int p, int h, int NoOfTimesteps, double BeamDensity, double dt,
            bool noSolid = false, bool noFluid = false, double? slipLength = null, bool assertErrors = true, bool zeroInitial = false,
            NavierSlipFormulation formulation = NavierSlipFormulation.ResidualPenalty) {
            BoSSS.Solution.Application.DeleteOldPlotFiles();

            var tst = new PlanarCouetteNavierSlip();
            tst.noSolid = noSolid;
            tst.noFluid = noFluid;
            if(slipLength.HasValue)
                tst.slipLength = slipLength.Value;
            var C = ZwoLevelSetSolver.Tests.FSTC.PlanarCouetteNavierSlip(tst, p, h, BeamDensity, NoOfTimesteps, dt);
            C.NavierSlipFormulation = formulation;
            if(zeroInitial) {
                foreach(var spc in new[] { "A", "B", "C" }) {
                    for(int dd = 0; dd < tst.SpatialDimension; dd++) {
                        C.InitialValues_Evaluators[BoSSS.Solution.NSECommon.VariableNames.Velocity_d(dd) + "#" + spc] = X => 0.0;
                        C.InitialValues_Evaluators[ZwoLevelSetSolver.VariableNames.DisplacementComponent(dd) + "#" + spc] = X => 0.0;
                    }
                }
            }
            var newton = new NewtonIterationMonitor();
            C.NonLinearSolver.CustomIterationCallback += newton.Callback;

            string name = $"PlanarCouetteNavierSlip(p={p},h={h},steps={NoOfTimesteps},rhoC={BeamDensity},dt={dt},l={tst.slipLength}"
                + (noSolid ? ",noSolid" : "") + (noFluid ? ",noFluid" : "") + (zeroInitial ? ",zeroInitial" : "")
                + (formulation != NavierSlipFormulation.ResidualPenalty ? $",form={formulation}" : "") + ")";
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

                double[] xProbe = new[] { -1.7, -0.9, 0.1, 0.65, 1.3 };
                double[][] interfacePoints = (noSolid || noFluid) ? new double[0][] : xProbe.Select(x => new[] { x, 0.0 }).ToArray();
                var R = PlanarCouetteDiagnostics.Evaluate(solver, C, newton, name, p, h, tst.slipLength, 0.0, dt, NoOfTimesteps, BeamDensity,
                    exactSlip: tst.b, exactShearRate: tst.a, tangent: new[] { 1.0, 0.0 }, normalFluidToSolid: new[] { 0.0, -1.0 },
                    interfacePoints: interfacePoints, exactPressure: tst.GetPress);
                if(solverFailure != null)
                    R.SolverSuccess = false;
                PlanarCouetteDiagnostics.Print(R);

                if(!noSolid && !noFluid) {
                    // Probe the actual computed fields near the interface (y=0), fluid side (species A)
                    // just above and solid side (species C) just below, and compare against the
                    // hand-derived exact values at that point.
                    var velXField = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == "VelocityX");
                    var velXFluid = velXField.GetSpeciesShadowField("A");
                    var disXField = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == "DisplacementX");
                    var disXSolid = disXField.GetSpeciesShadowField("C");

                    double probeY = 0.05; // small offset from y=0 to stay clearly inside one species
                    double fluidVelAtInterface = velXFluid.ProbeAt(0.0, probeY);
                    double solidDisAtInterface = disXSolid.ProbeAt(0.0, -probeY);

                    double exactFluidVelAtInterface = tst.uA(probeY);
                    double exactSolidDisAtInterface = tst.uC(-probeY);

                    Console.WriteLine($"Fluid VelocityX near interface (y={probeY}): simulated = {fluidVelAtInterface}, exact = {exactFluidVelAtInterface}");
                    Console.WriteLine($"Solid DisplacementX near interface (y={-probeY}): simulated = {solidDisAtInterface}, exact = {exactSolidDisAtInterface}");
                }

                if(solverFailure != null)
                    ExceptionDispatchInfo.Capture(solverFailure).Throw();

                // Should be near machine/Newton precision for this exactly-linear solution;
                // anything above this indicates a real defect in the flat-interface Navier-slip weak form.
                if(assertErrors) {
                    for(int i = 0; i < R.L2Errors.Length; i++) {
                        Assert.Less(R.L2Errors[i], 1e-3, $"L2 error of '{PlanarCouetteRunResult.L2ErrorNames[i]}' is much larger than expected for an exactly-representable linear solution.");
                    }
                }

                return R;
            }
        }
    }
}
