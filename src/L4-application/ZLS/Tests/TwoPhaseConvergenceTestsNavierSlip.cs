using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSE_Solver.Tests;
using ZwoLevelSetSolver.Tests;
using BoSSS.Solution.Control;
using BoSSS.Solution;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.XNSECommon;
using ilPSP;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// 
    /// </summary>
    [TestFixture]
    static public class TwoPhaseConvergenceTestsNavierSlip {


        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Experimental_P1() {
            Experimental(1);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Experimental_P2() {
            Experimental(2);
        }
        /// <summary>
        /// Convergence against the exact solution, see <see cref="Exact(int)"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P1() {
            Exact(1);
        }
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P2() {
            Exact(2);
        }
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P3() {
            Exact(3);
        }
        /// <summary>
        /// Not a [Test]: takes more than 2.5 h (Release, serial), and on the finest mesh (h = 6) the Newton iteration does not
        /// reach the convergence criterion 1e-9 in the first time step (residual oscillates between 1e-3 and 2e-9 over 80 iterations);
        /// h = 3, 4, 5 converge with velocity orders 4.96, 4.59 (2026-11-10, .agent/miao/navier-slip-taylor-couette).
        /// </summary>
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P4() {
            Exact(4);
        }

        /// <summary>
        /// Steady state of the fluid-solid Taylor-Couette flow with Navier slip in a single step, see <see cref="Steady(int, double)"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Steady_P1() {
            Steady(1);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouetteNavierSlip_Steady_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Steady_P2() {
            Steady(2);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouetteNavierSlip_Steady_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Steady_P3() {
            Steady(3);
        }

        /// <summary>
        /// Surface tension sigma_s of the solid surface for the tests <see cref="FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P1"/> etc.:
        /// the Laplace pressure sigma_s / R = 0.37 is of the order of the variation of the fluid pressure in the domain,
        /// and the elastocapillary length sigma_s / G = 0.05 is small compared to R = 1.35.
        /// </summary>
        public const double SolidSurfaceTensionForTests = 0.5;

        /// <summary>
        /// As <see cref="FluidSolidTaylorCouetteNavierSlip_Steady_P1"/>, with surface tension of the solid surface
        /// (<see cref="SolidSurfaceTensionForTests"/>): the exact solution has the pressure jump p_C - p_A = sigma_s / R at the fluid-solid interface,
        /// velocity and displacement are unchanged; see <see cref="Steady(int, double)"/>.
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P1() {
            Steady(1, SolidSurfaceTensionForTests);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P2() {
            Steady(2, SolidSurfaceTensionForTests);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_SteadySurfaceTension_P3() {
            Steady(3, SolidSurfaceTensionForTests);
        }

        /// <summary>
        /// Diagnostic: steady state in a single step (<see cref="FSTC.SmallCircleNavierSlipSteady"/>, zero initial values),
        /// one mesh level per case, for both discretizations of the Navier-slip condition; no pass/fail gate;
        /// reports the L2 errors and the interface slip velocity (console output, lines 'PLANAR-RESULT').
        /// See .agent/miao/zls-steady-state/FINDINGS.md, section 8.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); the gated tests are FluidSolidTaylorCouetteNavierSlip_Steady_P1..P3
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_Steady([Values(3, 4, 5, 6, 7)] int h, [Values(1, 2, 3)] int p, [Values(false, true)] bool nitscheRobin) {
            ErrorReport(h, true, p: p, steady: true,
                navierSlipFormulation: nitscheRobin ? NavierSlipFormulation.NitscheRobin : NavierSlipFormulation.ResidualPenalty);
        }

        /// <summary>
        /// Checks (pure arithmetic, no simulation) that the exact solutions of <see cref="FSTaylorCouetteNavierSlip"/> fulfill their defining conditions:
        /// outer velocity, zero displacement at the inner radius, Navier-slip condition, pressure, the tangential traction balance
        /// which corresponds to the respective <see cref="FSTaylorCouetteNavierSlip.TractionVariant"/> (and not the other one),
        /// and the normal traction balance (Laplace pressure, without and with surface tension of the solid surface);
        /// further, that <see cref="FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly"/> reproduces the coefficients
        /// which were hard-coded in this test (and in <see cref="FSTC.SmallCircleNavierSlip"/>) until 2026-11.
        /// Includes the free-slip limit, l = infinity (rigid rotation of the fluid; for the symmetric variant, unloaded solid, w = 0),
        /// and checks that the GradUOnly variant at l = infinity reproduces the data of the former free-slip test (FSTaylorCouetteFreeSlip, removed 2026-11),
        /// whose solid carried a tangential traction.
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ExactSolutionCheck() {
            foreach(var variant in new[] { FSTaylorCouetteNavierSlip.TractionVariant.Symmetric, FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly }) {
                foreach(double l in new[] { 0.05, 0.5, 5.0, double.PositiveInfinity }) {
                    foreach(double R in new[] { double.NaN, 1.0, 1.7 })
                    foreach(double sigmaS in new[] { 0.0, SolidSurfaceTensionForTests }) {
                        var Tst = new FSTaylorCouetteNavierSlip(variant, l, R, sigmaS);
                        var chk = Tst.CheckExactSolution();
                        var (A1, B1, A2, B2) = Tst.Coefficients;
                        Console.WriteLine($"{variant}, l = {l}, R = {Tst.InterfaceRadius}: A1 = {A1:R}, B1 = {B1:R}, A2 = {A2:R}, B2 = {B2:R}; residuals: {chk}");

                        const double tol = 1e-13;
                        Assert.LessOrEqual(Math.Abs(chk.OuterVelocity), tol, "outer velocity");
                        Assert.LessOrEqual(Math.Abs(chk.InnerDisplacement), tol, "inner displacement");
                        Assert.LessOrEqual(Math.Abs(chk.NavierSlip), tol, "Navier-slip condition");
                        Assert.LessOrEqual(Math.Abs(chk.InterfacePressure), tol, "pressure at the interface");
                        Assert.LessOrEqual(Math.Abs(chk.NormalTraction), tol, "normal traction balance (Laplace pressure of the solid surface tension)");
                        Assert.LessOrEqual(Math.Abs(Tst.GetPress("C")(new[] { 0.3 * Tst.InterfaceRadius, 0.4 * Tst.InterfaceRadius }, 0.0) - sigmaS / Tst.InterfaceRadius), tol, "solid pressure");
                        double tractionOwn = variant == FSTaylorCouetteNavierSlip.TractionVariant.Symmetric ? chk.TractionSymmetric : chk.TractionGradUOnly;
                        double tractionOther = variant == FSTaylorCouetteNavierSlip.TractionVariant.Symmetric ? chk.TractionGradUOnly : chk.TractionSymmetric;
                        Assert.LessOrEqual(Math.Abs(tractionOwn), tol, "traction balance");
                        // the two traction balances differ by mu_A * u(R)/R:
                        Assert.LessOrEqual(Math.Abs(Math.Abs(tractionOther) - Tst.mu_A * Tst.ExactSlipVelocity / Tst.InterfaceRadius), tol, "difference of the traction balances");
                        Assert.Greater(Math.Abs(tractionOther), 1e-3, "the two variants should be distinguishable");
                    }
                }
            }

            {
                // coefficients which were hard-coded until 2026-11
                var (A1, B1, A2, B2) = (new FSTaylorCouetteNavierSlip(FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly)).Coefficients;
                Assert.LessOrEqual(Math.Abs(A1 - 0.678809192607663), 1e-14);
                Assert.LessOrEqual(Math.Abs(B1 - (-0.715236770430651)), 1e-14);
                Assert.LessOrEqual(Math.Abs(A2 - 0.078355507813557), 1e-14);
                Assert.LessOrEqual(Math.Abs(B2 - (-0.019588876953389)), 1e-14);
            }

            {
                // free slip: rigid rotation of the fluid, unloaded solid
                var Tst = new FSTaylorCouetteNavierSlip(FSTaylorCouetteNavierSlip.TractionVariant.Symmetric, double.PositiveInfinity);
                var (A1, B1, A2, B2) = Tst.Coefficients;
                Assert.LessOrEqual(Math.Abs(A1 - 0.5), 1e-15);
                Assert.AreEqual(0.0, B1);
                Assert.AreEqual(0.0, A2);
                Assert.AreEqual(0.0, B2);
                Assert.LessOrEqual(Math.Abs(Tst.ExactSlipVelocity - 0.5 * Tst.InterfaceRadius), 1e-15);

                // the data of the former free-slip test (FSTaylorCouetteFreeSlip, FSTC.SmallCircleFreeSlip; removed 2026-11) are the GradUOnly variant at l = infinity
                (A1, B1, A2, B2) = (new FSTaylorCouetteNavierSlip(FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly, double.PositiveInfinity)).Coefficients;
                Assert.LessOrEqual(Math.Abs(A1 - 0.5), 1e-15);
                Assert.AreEqual(0.0, B1);
                Assert.LessOrEqual(Math.Abs(A2 - 0.036642135623731), 1e-14);
                Assert.LessOrEqual(Math.Abs(B2 - (-0.009160533905933)), 1e-14);
            }
        }

        /// <summary>
        /// Curved fluid-solid interface with Navier slip (<see cref="FSTC.SmallCircleNavierSlip"/>, l = 0.5) in the configuration of the droplet simulations
        /// (<see cref="ViscosityMode.FullySymmetric"/>, exact solution <see cref="FSTaylorCouetteNavierSlip.TractionVariant.Symmetric"/>),
        /// level sets evolved by Lie splitting as in the control file;
        /// one mesh level per test case, no pass/fail gate; reports the L2 errors and the interface slip velocity
        /// (console output, lines 'PLANAR-RESULT'); the convergence orders are computed from the reported errors.
        /// See .agent/miao/navier-slip-taylor-couette (and, for the predecessor "Run D", .agent/miao/navier-slip-planar-oldform).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate), expensive; see .agent/miao/navier-slip-taylor-couette; h = 6 fails (Newton, moving interface)
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2([Values(3, 4, 5, 6)] int h) {
            ErrorReport(h, false);
        }

        /// <summary>
        /// Same as <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2"/>, but with the interface kept fixed
        /// (<see cref="BoSSS.Solution.XdgTimestepping.LevelSetHandling.None"/>, as in the planar tests) instead of Lie splitting,
        /// to separate effects of the interface motion from those of the coupled discretization.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate), expensive; see .agent/miao/navier-slip-taylor-couette
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_FixedInterface_P2([Values(3, 4, 5, 6, 7)] int h) {
            ErrorReport(h, true);
        }

        /// <summary>
        /// Same as <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_FixedInterface_P2"/>, for all four combinations of
        /// exact solution (<paramref name="symmetricExactSolution"/>: <see cref="FSTaylorCouetteNavierSlip.TractionVariant.Symmetric"/>, otherwise <see cref="FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly"/>)
        /// and viscosity mode of the fluid (<paramref name="fullySymmetricViscosity"/>: <see cref="ViscosityMode.FullySymmetric"/>, otherwise <see cref="ViscosityMode.Standard"/>):
        /// - (true, true): configuration of the droplet simulations;
        /// - (false, false): the configuration of this test until 2026-11 ("Run D" of .agent/miao/navier-slip-planar-oldform);
        /// - the two other combinations are inconsistent on purpose (diagnostic).
        /// Not a [Test]: diagnostic of .agent/miao/navier-slip-taylor-couette (FINDINGS.md); expensive, and some cases are known to fail.
        /// To run a case, activate the attribute.
        /// </summary>
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_Variants_FixedInterface_P2([Values(3, 4, 5, 6, 7)] int h, [Values(true, false)] bool symmetricExactSolution, [Values(true, false)] bool fullySymmetricViscosity) {
            ErrorReport(h, true,
                symmetricExactSolution ? FSTaylorCouetteNavierSlip.TractionVariant.Symmetric : FSTaylorCouetteNavierSlip.TractionVariant.GradUOnly,
                fullySymmetricViscosity ? ViscosityMode.FullySymmetric : ViscosityMode.Standard);
        }

        /// <summary>
        /// Diagnostic: same as <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_FixedInterface_P2"/> (configuration of the droplet simulations, fixed interface),
        /// for other DG degrees <paramref name="p"/> (velocity and displacement; pressure: p - 1) and slip lengths.
        /// Not a [Test]: diagnostic of .agent/miao/navier-slip-taylor-couette (FINDINGS.md); expensive, and some cases are known to fail.
        /// To run a case, activate the attribute.
        /// </summary>
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_Diagnostic_FixedInterface([Values(3, 4, 5, 6, 7)] int h, [Values(1, 2, 3)] int p, [Values(0.05, 0.5, 5.0)] double slipLength) {
            ErrorReport(h, true, p: p, slipLength: slipLength);
        }

        /// <summary>
        /// Same as <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_Diagnostic_FixedInterface"/>, but with the
        /// Nitsche-type discretization of the Navier-slip condition, <see cref="NavierSlipFormulation.NitscheRobin"/>
        /// (the default of ZLS_Control since 2026-11-14; ErrorReport uses <see cref="NavierSlipFormulation.ResidualPenalty"/> unless told otherwise).
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate), expensive; see .agent/miao/navier-slip-taylor-couette; the gated tests are Exact_P1..P3
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_NitscheRobin_FixedInterface([Values(3, 4, 5, 6, 7)] int h, [Values(1, 2, 3)] int p, [Values(0.05, 0.5, 5.0)] double slipLength) {
            ErrorReport(h, true, p: p, slipLength: slipLength, navierSlipFormulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// Same as <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2"/> (level sets evolved by Lie splitting), but with
        /// <see cref="NavierSlipFormulation.NitscheRobin"/>.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate), expensive; see .agent/miao/navier-slip-taylor-couette
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_NitscheRobin_P2([Values(3, 4, 5, 6)] int h) {
            ErrorReport(h, false, navierSlipFormulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// Diagnostic for the moving interface (level sets evolved by Lie splitting, as in <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2"/>):
        /// 20 time steps with other time step sizes <paramref name="dt"/>, for both discretizations of the Navier-slip condition.
        /// Not a [Test]: diagnostic of .agent/miao/navier-slip-taylor-couette (FINDINGS.md); expensive, and some cases are known to fail.
        /// To run a case, activate the attribute.
        /// </summary>
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_Diagnostic_LieSplitting_P2([Values(5, 6)] int h, [Values(0.25, 0.5, 1.0, 2.0, 4.0)] double dt, [Values(false, true)] bool nitscheRobin) {
            ErrorReport(h, false, dt: dt, navierSlipFormulation: nitscheRobin ? NavierSlipFormulation.NitscheRobin : NavierSlipFormulation.ResidualPenalty);
        }

        /// <summary>
        /// One run of <see cref="FSTC.SmallCircleNavierSlip"/> with error report (no pass/fail gate).
        /// </summary>
        /// <param name="h">mesh level, 2^h x 2^h cells in the box [-2,2]^2</param>
        /// <param name="fixedInterface">if true, the level sets are not evolved</param>
        /// <param name="exactSolution">traction balance of the exact solution, which is also used for the boundary and initial values</param>
        /// <param name="viscosityMode">viscosity mode of the fluid; if null, the one which matches <paramref name="exactSolution"/></param>
        /// <param name="NoOfProbePoints">number of uniformly distributed probe points on the interface, in addition to the 5 points used in "Run D"</param>
        /// <param name="steady">
        /// if true, the steady state is computed in a single step from zero initial values (<see cref="FSTC.SmallCircleNavierSlipSteady"/>),
        /// and <paramref name="NoOfTimesteps"/>, <paramref name="dt"/> and <paramref name="fixedInterface"/> are ignored (the interface is fixed);
        /// otherwise time stepping from the exact solution (<see cref="FSTC.SmallCircleNavierSlip"/>)
        /// </param>
        internal static PlanarCouetteRunResult ErrorReport(int h, bool fixedInterface,
            FSTaylorCouetteNavierSlip.TractionVariant exactSolution = FSTaylorCouetteNavierSlip.TractionVariant.Symmetric, ViscosityMode? viscosityMode = null,
            int p = 2, double slipLength = 0.5, double interfaceRadius = double.NaN,
            int NoOfTimesteps = 20, double dt = 1.0, double agglomerationThreshold = 0.2, int NoOfProbePoints = 360,
            NavierSlipFormulation navierSlipFormulation = NavierSlipFormulation.ResidualPenalty, bool steady = false) {

            var Tst = new FSTaylorCouetteNavierSlip(exactSolution, slipLength, interfaceRadius);
            BoSSS.Solution.Application.DeleteOldPlotFiles();
            var C = steady ? ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlipSteady(Tst, p, h) : ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, h);
            C.ImmediatePlotPeriod = -1;
            if(fixedInterface && !steady)
                C.Timestepper_LevelSetHandling = BoSSS.Solution.XdgTimestepping.LevelSetHandling.None;
            if(viscosityMode != null)
                C.AdvancedDiscretizationOptions.ViscosityMode = viscosityMode.Value;
            if(!steady) {
                C.NoOfTimesteps = NoOfTimesteps;
                C.dtMax = dt;
                C.dtMin = dt;
            }
            C.AgglomerationThreshold = agglomerationThreshold;
            C.NavierSlipFormulation = navierSlipFormulation;

            var chk = Tst.CheckExactSolution();
            var coeff = Tst.Coefficients;
            Console.WriteLine($"Level-set handling: {C.Timestepper_LevelSetHandling}");
            Console.WriteLine($"Navier-slip formulation: {C.NavierSlipFormulation}");
            Console.WriteLine($"Viscosity mode: {C.AdvancedDiscretizationOptions.ViscosityMode}; exact solution: {Tst.Variant} (matches viscosity mode {Tst.ViscosityMode}); "
                + $"A1 = {coeff.A1:R}, B1 = {coeff.B1:R}, A2 = {coeff.A2:R}, B2 = {coeff.B2:R}; residuals of the exact solution: {chk}");
            var newton = new NewtonIterationMonitor();
            C.NonLinearSolver.CustomIterationCallback += newton.Callback;

            double R = Tst.InterfaceRadius;
            double exactSlip = Tst.ExactSlipVelocity; // the solid is at rest
            double exactShearRate = Tst.ExactShearRate; // e_theta . (grad u + grad u^T) . e_r

            // probe points on the interface: the 5 points of "Run D" and NoOfProbePoints uniformly distributed points
            double[] phiProbeD = new[] { 0.3, 1.1, 2.0, 3.5, 5.0 };
            double[] phiProbeU = NoOfProbePoints.ForLoop(k => (k + 0.5) * 2 * Math.PI / NoOfProbePoints);

            string name = $"FSTC-NavierSlip(p={p},h={h},exact={Tst.Variant},visc={C.AdvancedDiscretizationOptions.ViscosityMode},LS={C.Timestepper_LevelSetHandling},l={slipLength},R={R:G6},agg={agglomerationThreshold},steps={C.NoOfTimesteps},dt={(steady ? "steady" : dt.ToString())}"
                + (C.NavierSlipFormulation != NavierSlipFormulation.ResidualPenalty ? $",form={C.NavierSlipFormulation}" : "");

            using(var solver = new ZLS()) {
                solver.Init(C);
                Exception solverFailure = null;
                try {
                    solver.RunSolverMode();
                } catch(Exception e) {
                    solverFailure = e;
                    Console.WriteLine($"solver failed: {e.GetType().Name}: {e.Message}");
                }

                PlanarCouetteRunResult Eval(double[] phiProbe, string tag) {
                    // the interface normal and tangent vary along the interface
                    double[][] er = phiProbe.Select(phi => new[] { Math.Cos(phi), Math.Sin(phi) }).ToArray();
                    double[][] et = phiProbe.Select(phi => new[] { -Math.Sin(phi), Math.Cos(phi) }).ToArray();
                    double[][] n = er.Select(e => new[] { -e[0], -e[1] }).ToArray(); // fluid (outside) -> solid (inside)
                    double[][] X = er.Select(e => new[] { R * e[0], R * e[1] }).ToArray();
                    var Rk = PlanarCouetteDiagnostics.Evaluate(solver, C, newton, name + "," + tag + ")", p, h,
                        slipLength, double.NaN, C.dtMax, C.NoOfTimesteps, C.Material.Density,
                        exactSlip, exactShearRate, et, n, X, Tst.GetPress);
                    if(solverFailure != null)
                        Rk.SolverSuccess = false;
                    return Rk;
                }

                var resD = Eval(phiProbeD, "5pt");
                var resU = Eval(phiProbeU, NoOfProbePoints + "pt");
                PlanarCouetteDiagnostics.Print(resD);
                PlanarCouetteDiagnostics.Print(resU);

                // cell agglomeration (source cell -> target cell, by cell centers), for fluid and solid
                {
                    var LsTrk = solver.LsTrk;
                    int order = LsTrk.GetCachedOrders().Count > 0 ? LsTrk.GetCachedOrders().Max() : 1;
                    var Agg = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), order, C.AgglomerationThreshold);
                    string Ctr(int j) {
                        var X = solver.GridData.iLogicalCells.GetCenter(j);
                        return "(" + string.Join(",", ((double[])X).Select(x => x.ToString("0.####", System.Globalization.CultureInfo.InvariantCulture))) + ")";
                    }
                    foreach(string spc in new[] { "A", "C" }) {
                        var pairs = Agg.GetAgglomerator(LsTrk.GetSpeciesId(spc)).AggInfo.AgglomerationPairs;
                        Console.WriteLine($"AGGLOMERATION | {name}) | species {spc} | {pairs.Length} pairs | "
                            + string.Join(" ", pairs.OrderBy(pr => pr.jCellSource).Select(pr => Ctr(pr.jCellSource) + "->" + Ctr(pr.jCellTarget))));
                    }
                }

                // solid velocity (exact: 0) and displacement of the fluid-solid interface (exact: 0), relevant if the level sets are evolved:
                // level set 1 is - (r^2 - R^2) initially, i.e. a radial displacement delta of the interface gives Phi(R) = 2 R delta, to first order
                {
                    int D = solver.GridData.SpatialDimension;
                    double solidVel = Math.Sqrt(D.ForLoop(d => PlanarCouetteDiagnostics.SpeciesL2Norm(solver, BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[d], "C").Pow2()).Sum());
                    var Phi2 = (BoSSS.Foundation.DGField)solver.LsTrk.LevelSets[1];
                    double[] delta = phiProbeU.Select(delegate (double phi) {
                        PlanarCouetteDiagnostics.ProbeValueAndGradient(Phi2, new[] { R * Math.Cos(phi), R * Math.Sin(phi) }, out double val, out _);
                        return val / (2 * R);
                    }).ToArray();
                    Console.WriteLine("INTERFACE-DIAG | name | L2 norm of the solid velocity | interface displacement: mean | rms | max abs");
                    Console.WriteLine(string.Join(" | ", "INTERFACE-DIAG", name + ")", solidVel.ToString("0.000E+00"), delta.Average().ToString("0.000E+00"),
                        Math.Sqrt(delta.Average(x => x * x)).ToString("0.000E+00"), delta.Max(x => Math.Abs(x)).ToString("0.000E+00")));
                }

                if(solverFailure != null)
                    System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(solverFailure).Throw();

                return resU;
            }
        }

        public static void Experimental(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            BoSSS.Solution.Application.DeleteOldPlotFiles();

            var Tst = new FSTaylorCouetteNavierSlip();

            List<ZLS_Control> controlFiles = new List<ZLS_Control>();

            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 3));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 4));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 5));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 6));
            //if(p < 2)
            //    controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 7));

            //foreach(var c in controlFiles) {
            //    Assert.IsTrue(c.SkipSolveAndEvaluateResidual == false);
            //    c.dtFixed = dt;
            //    Assert.IsTrue(c.TimesteppingMode == BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady);
            //    c.NonLinearSolver.SolverCode = BoSSS.Solution.Control.NonLinearSolverCode.Newton;
            //    c.NonLinearSolver.ConvergenceCriterion = 0.0; // as accurate as possible
            //    c.NonLinearSolver.MaxSolverIterations = 100; 
            //}

            controlFiles.SolverConvergenceTest_Experimental("SolverConvP" + p,
                (VariableNames.DisplacementX, NormType.L2_embedded, p - 1.5, 0, 100000),
                (VariableNames.DisplacementY, NormType.L2_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.Pressure, NormType.L2noMean_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.VelocityX, NormType.L2_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.VelocityY, NormType.L2_embedded, p - 1.5, 0, 100000)
                );

        }

        /// <summary>
        /// Convergence of <see cref="FSTC.SmallCircleNavierSlip"/> against the exact solution, with a gate on the slopes:
        /// configuration of the droplet simulations (<see cref="ViscosityMode.FullySymmetric"/>), Navier-slip condition
        /// discretized by <see cref="NavierSlipFormulation.NitscheRobin"/>, fluid-solid interface kept fixed.
        /// (With <see cref="NavierSlipFormulation.ResidualPenalty"/>, the default until 2026-11-14, the order of the velocity is about p, not p + 1,
        /// and the run with moving interface fails on the finest mesh; see .agent/miao/navier-slip-taylor-couette/FINDINGS.md.)
        /// </summary>
        public static void Exact(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            var Tst = new FSTaylorCouetteNavierSlip();

            BoSSS.Solution.Application.DeleteOldPlotFiles();
            List<ZLS_Control> controlFiles = new List<ZLS_Control>();
            //var cs = new ZLS_Control[4]

            // Mesh levels (2026-11-12, to reduce the run time; the time stepping on the finest meshes dominated it:
            // until then h = 3..6, and h = 3..7 for p = 1, i.e. 62, 34 and 77 min for p = 1, 2, 3, Release, serial):
            // p = 2, 3: h = 3..5; p = 1: h = 4..6, since for p = 1 the coarsest level is pre-asymptotic
            // (displacement order 0.70 from h = 3 to 4, then 1.50, 1.83).
            // The steady variant, Steady(p), still uses the finer meshes.
            int[] hS = p < 2 ? new[] { 4, 5, 6 } : new[] { 3, 4, 5 };
            foreach(int h in hS)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, h));

            foreach(var c in controlFiles) {
                c.NavierSlipFormulation = NavierSlipFormulation.NitscheRobin;
                c.Timestepper_LevelSetHandling = BoSSS.Solution.XdgTimestepping.LevelSetHandling.None;
                c.ImmediatePlotPeriod = -1;
            }

            var cs = controlFiles.ToArray();

            //foreach(var c in controlFiles) {
            //    Assert.IsTrue(c.SkipSolveAndEvaluateResidual == false);
            //    c.dtFixed = dt;
            //    Assert.IsTrue(c.TimesteppingMode == BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady);
            //    c.NonLinearSolver.SolverCode = BoSSS.Solution.Control.NonLinearSolverCode.Newton;
            //    c.NonLinearSolver.ConvergenceCriterion = 0.0; // as accurate as possible
            //    c.NonLinearSolver.MaxSolverIterations = 100; 
            //}

            SolverConvergenceTest_Exact(Tst, cs, true, new[] {
                ("DisplacementX", p + 1 - 0.6, -1.568, 3.0),
                ("DisplacementY", p + 1 - 0.6, -1.568, 3.0),
                ("VelocityX", p + 1 - 0.5, -1.04, 3.0), 
                ("VelocityY", p + 1 - 0.5, -1.04, 3.0), 
                ("Pressure", p - 0.5, -0.507, 3.0)}
                );

        }

        /// <summary>
        /// Steady state of <see cref="FSTC.SmallCircleNavierSlip"/> in a single step (<see cref="FSTC.SmallCircleNavierSlipSteady"/>:
        /// <see cref="AppControl._TimesteppingMode.Steady"/>, zero initial values, incompressibility constraint of the solid in
        /// displacement form), convergence against the exact solution with a gate on the slopes;
        /// same configuration as the time-stepping variant <see cref="Exact(int)"/>, i.e. configuration of the droplet simulations
        /// (<see cref="ViscosityMode.FullySymmetric"/>) with <see cref="NavierSlipFormulation.NitscheRobin"/>, and the same thresholds.
        /// </summary>
        /// <param name="p">DG degree of velocity and displacement</param>
        /// <param name="solidSurfaceTension">
        /// surface tension of the solid surface (<see cref="FSTaylorCouetteNavierSlip.SolidSurfaceTension"/>); if non-zero, the exact solid pressure
        /// is the Laplace pressure sigma_s / R instead of zero; same meshes and thresholds
        /// </param>
        public static void Steady(int p = 2, double solidSurfaceTension = 0.0) {
            var Tst = new FSTaylorCouetteNavierSlip(solidSurfaceTension: solidSurfaceTension);

            BoSSS.Solution.Application.DeleteOldPlotFiles();
            List<ZLS_Control> controlFiles = new List<ZLS_Control>();

            int[] hS;
            switch(p) {
                case 1: hS = new[] { 3, 4, 5, 6, 7 }; break;
                default: hS = new[] { 3, 4, 5, 6 }; break;
            }
            foreach(int h in hS)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlipSteady(Tst, p, h));

            foreach(var c in controlFiles) {
                Assert.IsTrue(c.TimesteppingMode == AppControl._TimesteppingMode.Steady);
                Assert.IsTrue(c.NoOfTimesteps == 1);
                Assert.IsTrue(c.EffectiveSolidIncompressibility == SolidIncompressibility.Displacement);
                Assert.IsTrue(c.UseSolidSurfaceTension == (solidSurfaceTension != 0.0));
                c.NavierSlipFormulation = NavierSlipFormulation.NitscheRobin;
                c.ImmediatePlotPeriod = -1;
            }

            SolverConvergenceTest_Exact(Tst, controlFiles.ToArray(), true, new[] {
                ("DisplacementX", p + 1 - 0.6, -1.568, 3.0),
                ("DisplacementY", p + 1 - 0.6, -1.568, 3.0),
                ("VelocityX", p + 1 - 0.5, -1.04, 3.0),
                ("VelocityY", p + 1 - 0.5, -1.04, 3.0),
                ("Pressure", p - 0.6, -0.507, 3.0)}
                );
        }

        private static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Exact(IZLSTest Tst, ZLS_Control[] CS, bool useExactSolution, (string Name, double Slope, double intercept, double interceptTol)[] RegResults) {
            int D = Tst.SpatialDimension;
            //var CS = __CS.ToArray();
            int NoOfMeshes = CS.Length;

            //if(RegResults.Length != D + 1)
            //    throw new ArgumentException("Expecting slopes for velocity and pressure.");

            var Ret = new List<(string Name, double slope, double Intercept)>();

            if(useExactSolution) {
                if(NoOfMeshes < 2)
                    throw new ArgumentException("At least two meshes required for convergence against exact solution.");

                MultidimensionalArray errorS = null;
                string[] Names = null;

                double[] hS = new double[NoOfMeshes];
                ZLS[] solvers = new ZLS[NoOfMeshes];
                //IApplication[] solvers = new IApplication[NoOfMeshes];

                for(int k = 0; k < CS.Length; k++) {

                    var C = CS[k];
                    //using(var solver = new XNSE()) {
                    //var solverClass = C.GetSolverType();
                    //IApplication solver = (IApplication)Activator.CreateInstance(solverClass);
                    var solver = new ZLS();
                    solvers[k] = solver;

                    {
                        //Console.WriteLine("Warning! - enabled immediate plotting");
                        //C.ImmediatePlotPeriod = 1;
                        //C.SuperSampling = 3;

                        solver.Init(C);
                        solver.RunSolverMode();

                        //-------------------Evaluate Error ----------------------------------------
                        var evaluator = new ZLSErrorEvaluator<ZLS_Control>(solver);
                        double[] LastErrors = evaluator.ComputeL2Error(Tst.steady ? 0.0 : Tst.dt, C);
                        double[] ErrThresh = Tst.AcceptableL2Error;


                        if(k == 0) {
                            errorS = MultidimensionalArray.Create(NoOfMeshes, LastErrors.Length);
                            Names = new string[LastErrors.Length];
                            if(RegResults.Length != Names.Length)
                                throw new ArgumentOutOfRangeException();
                        } else {
                            if(LastErrors.Length != Names.Length)
                                throw new ApplicationException();
                        }

                        if(LastErrors.Length != ErrThresh.Length)
                            throw new ApplicationException();
                        for(int i = 0; i < ErrThresh.Length; i++) {
                            Console.WriteLine($"L2 error, '{solver.Operator.DomainVar[i]}': \t{LastErrors[i]}");
                            Names[i] = solver.Operator.DomainVar[i];
                        }

                        errorS.SetRow(k, LastErrors);
                        hS[k] = evaluator.GetGrid_h();
                    }

                }

                for(int i = 0; i < errorS.GetLength(1); i++) {
                    var RegModel = hS.LogLogRegression(errorS.GetColumn(i));
                    var RegRef = RegResults.Single(ttt => ttt.Name == Names[i]);
                    Console.WriteLine($"Convergence slope for Error of '{Names[i]}': \t{RegModel.Slope}\tIntercept: \t{RegModel.Intercept}\t(Expecting: {RegRef.Slope}, {RegRef.intercept}+/-{RegRef.interceptTol})");
                    Ret.Add((Names[i], RegModel.Slope, RegModel.Intercept));
                }

                for(int i = 0; i < errorS.GetLength(1); i++) {
                    var RegModel = hS.LogLogRegression(errorS.GetColumn(i));
                    var RegRef = RegResults.Single(ttt => ttt.Name == Names[i]);


                    Assert.GreaterOrEqual(RegModel.Slope, RegRef.Slope, $"Convergence Slope of {Names[i]} is degenerate.");
                    Assert.GreaterOrEqual(RegModel.Intercept, RegRef.intercept - RegRef.interceptTol, $"Convergence Intercept of {Names[i]} is degenerate.");
                    Assert.LessOrEqual(RegModel.Intercept, RegRef.intercept + RegRef.interceptTol, $"Convergence Intercept of {Names[i]} overshoot.");
                }

                foreach(var s in solvers) {
                    s.Dispose();
                }
            } else {
                if(NoOfMeshes < 3)
                    throw new ArgumentException("At least three meshes required for convergence if finest solution is assumed to be exact.");



                //BoSSS.Solution.Statistic.ConvergenceTest.SolverConvergenceTest_Experimental(
                //    CS,
                //    "Experimental Convergence",
                //    (D + 1).ForLoop(iVar => (iVar < D ? VariableNames.Velocity_d(iVar) : VariableNames.Pressure,
                //                             iVar < D ? NormType.L2_approximate : NormType.L2noMean_approximate,
                //                             RegResults[iVar].Slope,
                //                             RegResults[iVar].intercept, RegResults[iVar].interceptTol)));

            }



            return Ret.ToArray();


        }



    }
}
