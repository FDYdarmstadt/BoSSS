using BoSSS.Solution.Control;
using BoSSS.Solution.XNSECommon;
using ilPSP;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Free slip (slip length infinity, betaS = 0) at the curved fluid-solid interface of the fluid-solid Taylor-Couette flow
    /// (<see cref="FSTaylorCouetteNavierSlip"/> with l = infinity, control <see cref="FSTC.SmallCircleNavierSlipSteady"/>):
    /// the fluid rotates rigidly, u = 0.5 (-y, x) (slip velocity u(R) = 0.677), the solid is at rest and unloaded (w = 0),
    /// the fluid pressure is p_A = 0.1625 r^2 + const (quadratic), the solid pressure is constant (sigma_s / R with surface tension of the solid surface).
    /// Velocity and displacement are in the discrete space for every p, the pressure only for p &gt;= 3 (pressure degree p - 1):
    /// for p = 1, 2 the errors are limited by the pressure (slope gates), for p = 3 they are at the level of the cut-cell quadrature and
    /// the Newton tolerance (absolute gates); the displacement error is an absolute measure of a spurious tangential traction on the solid.
    /// Steady state in a single step from zero (displacement form of the incompressibility of the solid), as the steady Navier-slip tests
    /// (<see cref="TwoPhaseConvergenceTestsNavierSlip.Steady"/>).
    /// See .agent/miao/free-slip-interface. Replaces the former free-slip tests of this fixture (2025-09, never active), whose exact solution
    /// (FSTaylorCouetteFreeSlip) loaded the solid with a tangential traction.
    /// </summary>
    [TestFixture]
    static public class TwoPhaseConvergenceTestsFreeSlip {

        /// <summary>
        /// see <see cref="TwoPhaseConvergenceTestsFreeSlip"/>
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void FluidSolidTaylorCouetteFreeSlip_Steady_P1() {
            Steady(1, 0.0, Gates(1));
        }

        /// <summary>
        /// see <see cref="TwoPhaseConvergenceTestsFreeSlip"/>
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void FluidSolidTaylorCouetteFreeSlip_Steady_P2() {
            Steady(2, 0.0, Gates(2));
        }

        /// <summary>
        /// see <see cref="TwoPhaseConvergenceTestsFreeSlip"/>
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void FluidSolidTaylorCouetteFreeSlip_Steady_P3() {
            Steady(3, 0.0, Gates(3));
        }

        /// <summary>
        /// As <see cref="FluidSolidTaylorCouetteFreeSlip_Steady_P2"/>, with surface tension of the solid surface
        /// (<see cref="TwoPhaseConvergenceTestsNavierSlip.SolidSurfaceTensionForTests"/>): the pressure jump p_C - p_A = sigma_s / R;
        /// this is the only case of this fixture in which the normal part of the coupling (- n . {sigma n}, the curvature term) is not zero at the exact solution.
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void FluidSolidTaylorCouetteFreeSlip_SteadySurfaceTension_P2() {
            Steady(2, TwoPhaseConvergenceTestsNavierSlip.SolidSurfaceTensionForTests, Gates(2));
        }

        /// <summary>
        /// Diagnostic, reporting only (no gate): the convergence study of <see cref="Steady"/> for the calibration of the gates.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate); the gated tests are FluidSolidTaylorCouetteFreeSlip_Steady_P1..P3
        public static void FluidSolidTaylorCouetteFreeSlip_Steady_Report([Values(1, 2, 3)] int p, [Values(0.0, 0.5)] double solidSurfaceTension) {
            Steady(p, solidSurfaceTension, null);
        }

        /// <summary>
        /// Diagnostic, reporting only (no gate): one mesh, with the slip velocity and the residual of the free-slip condition on the interface
        /// (lines 'PLANAR-RESULT', see <see cref="TwoPhaseConvergenceTestsNavierSlip.ErrorReport"/>); with a finite slip length <paramref name="slipLength"/>,
        /// the Navier-slip solution (Nitsche-Robin), which approaches the free-slip solution for l -&gt; infinity.
        /// </summary>
        //[Test] // diagnostic, reporting only (no gate)
        public static void FluidSolidTaylorCouetteFreeSlip_ErrorReport_Steady([Values(3, 4, 5)] int h, [Values(2)] int p, [Values(double.PositiveInfinity, 1e4, 1e6)] double slipLength) {
            TwoPhaseConvergenceTestsNavierSlip.ErrorReport(h, true, p: p, slipLength: slipLength, steady: true, navierSlipFormulation: NavierSlipFormulation.NitscheRobin);
        }

        /// <summary>
        /// Gates for <see cref="Steady"/>: minimal convergence slope and maximal L2 error over all meshes, per field; NaN: not checked.
        /// Calibration (Release, serial, 2026-11-18; .agent/miao/free-slip-interface/FINDINGS.md):
        /// - p = 1 (h = 3..7): slopes velocity 2.08, pressure 0.99, displacement 2.12; max displacement error 1.3e-4;
        /// - p = 2 (h = 3..6): slopes velocity 2.89, pressure 1.99, displacement 3.59; max displacement error 4.9e-6 (same with solid surface tension);
        /// - p = 3 (h = 3..5): all errors at round-off level, at most 4.1e-14 (pressure), velocity 1.3e-15, displacement 8.4e-17.
        /// The displacement (exact: zero) is driven by the pressure error for p = 1, 2.
        /// </summary>
        static (string Name, double MinSlope, double MaxError)[] Gates(int p) {
            switch(p) {
                case 1:
                case 2:
                // pressure-limited; velocity and pressure: same slopes as the steady Navier-slip tests
                double maxDisplacementError = p == 1 ? 1e-3 : 5e-5;
                return new[] {
                    ("VelocityX", p + 0.5, double.NaN),
                    ("VelocityY", p + 0.5, double.NaN),
                    ("Pressure", p - 0.6, double.NaN),
                    ("DisplacementX", p + 0.5, maxDisplacementError),
                    ("DisplacementY", p + 0.5, maxDisplacementError)
                };

                case 3:
                // all fields in the discrete space: round-off level
                return new[] {
                    ("VelocityX", double.NaN, 1e-10),
                    ("VelocityY", double.NaN, 1e-10),
                    ("Pressure", double.NaN, 1e-10),
                    ("DisplacementX", double.NaN, 1e-10),
                    ("DisplacementY", double.NaN, 1e-10)
                };

                default: throw new ArgumentOutOfRangeException();
            }
        }

        /// <summary>
        /// Steady state of the fluid-solid Taylor-Couette flow with free slip on a sequence of meshes; L2 errors against the exact solution,
        /// convergence slopes; checks the <paramref name="gates"/> (null: report only).
        /// </summary>
        /// <param name="p">DG degree of velocity and displacement</param>
        /// <param name="solidSurfaceTension">surface tension of the solid surface, see <see cref="FSTaylorCouetteNavierSlip.SolidSurfaceTension"/></param>
        /// <param name="gates">per field: minimal slope of the log-log regression of the error over the mesh size, maximal error on all meshes; NaN: not checked</param>
        public static void Steady(int p, double solidSurfaceTension, (string Name, double MinSlope, double MaxError)[] gates) {
            var Tst = new FSTaylorCouetteNavierSlip(slipLength: double.PositiveInfinity, solidSurfaceTension: solidSurfaceTension);
            BoSSS.Solution.Application.DeleteOldPlotFiles();

            int[] hS;
            switch(p) {
                case 1: hS = new[] { 3, 4, 5, 6, 7 }; break;
                case 2: hS = new[] { 3, 4, 5, 6 }; break;
                default: hS = new[] { 3, 4, 5 }; break;
            }

            string[] names = null;
            var errors = new List<double[]>();
            var hList = new List<double>();
            foreach(int h in hS) {
                var C = ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlipSteady(Tst, p, h);
                Assert.IsTrue(C.TimesteppingMode == AppControl._TimesteppingMode.Steady);
                Assert.IsTrue(C.EffectiveSolidIncompressibility == SolidIncompressibility.Displacement);
                Assert.IsTrue(C.PhysicalParameters.betaS_A == 0.0, "expecting free slip (betaS = 0)");
                Assert.IsTrue(C.AdvancedDiscretizationOptions.ViscosityMode == ViscosityMode.FullySymmetric);
                Assert.IsTrue(C.UseSolidSurfaceTension == (solidSurfaceTension != 0.0));
                C.ImmediatePlotPeriod = -1;

                using(var solver = new ZLS()) {
                    solver.Init(C);
                    solver.RunSolverMode();

                    var evaluator = new ZLSErrorEvaluator<ZLS_Control>(solver);
                    double[] err = evaluator.ComputeL2Error(Tst.steady ? 0.0 : Tst.dt, C);
                    if(names == null)
                        names = err.Length.ForLoop(i => solver.Operator.DomainVar[i]);
                    for(int i = 0; i < err.Length; i++)
                        Console.WriteLine($"FREESLIP-TC p={p} h={h} sigma_s={solidSurfaceTension}: L2 error '{names[i]}': \t{err[i]:E6}");
                    errors.Add(err);
                    hList.Add(evaluator.GetGrid_h());
                }
            }

            double[] hArr = hList.ToArray();
            var results = new List<(string Name, double Slope, double MaxError)>();
            for(int i = 0; i < names.Length; i++) {
                double[] e = errors.Select(row => row[i]).ToArray();
                var reg = hArr.LogLogRegression(e);
                results.Add((names[i], reg.Slope, e.Max()));
                Console.WriteLine($"FREESLIP-TC p={p} sigma_s={solidSurfaceTension}: '{names[i]}': slope {reg.Slope:F3}, intercept {reg.Intercept:F3}, max error {e.Max():E3}, errors {string.Join(" ", e.Select(x => x.ToString("E3")))}");
                // (Enumerable.Max ignores NaN unless all values are NaN, so check every mesh)
                Assert.IsTrue(e.All(x => !double.IsNaN(x) && !double.IsInfinity(x)), $"error of {names[i]} is NaN or infinite on at least one mesh");
            }

            if(gates == null)
                return;
            foreach(var r in results) {
                var g = gates.Single(gg => gg.Name == r.Name);
                if(!double.IsNaN(g.MinSlope))
                    Assert.GreaterOrEqual(r.Slope, g.MinSlope, $"convergence slope of {r.Name} is degenerate");
                if(!double.IsNaN(g.MaxError))
                    Assert.LessOrEqual(r.MaxError, g.MaxError, $"error of {r.Name} is too large");
            }
        }
    }
}
