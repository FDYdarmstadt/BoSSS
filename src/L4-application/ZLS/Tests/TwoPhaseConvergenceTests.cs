using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSE_Solver.Tests;
using ZwoLevelSetSolver.Tests;
using BoSSS.Solution.Control;
using BoSSS.Solution;
using BoSSS.Solution.Statistic;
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
    static public class TwoPhaseConvergenceTests {


        //[Test]
        public static void FluidSolidTaylorCouette_Experimental_P1() {
            Experimental(1);
        }
        //[Test]
        public static void FluidSolidTaylorCouette_Experimental_P2() {
            Experimental(2);
        }
        [Test]
        public static void FluidSolidTaylorCouette_Exact_P1() {
            Exact(1);
        }
        [Test]
        public static void FluidSolidTaylorCouette_Exact_P2() {
            Exact(2);
        }
        [Test]
        public static void FluidSolidTaylorCouette_Exact_P3() {
            Exact(3);
        }
        
        // [Test] // fk, deactivated, because job takes sometimes more than 3h
        public static void FluidSolidTaylorCouette_Exact_P4() {
            Exact(4);
        }

        /// <summary>
        /// Steady state of the fluid-solid Taylor-Couette flow (no slip) in a single step (<see cref="FSTC.SmallCircleSteady"/>):
        /// <see cref="AppControl._TimesteppingMode.Steady"/>, zero initial values, incompressibility constraint of the solid
        /// in displacement form (<see cref="SolidIncompressibility.Displacement"/>, selected automatically in steady mode);
        /// convergence against the exact solution.
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouette_Steady_P1() {
            Steady(1);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouette_Steady_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouette_Steady_P2() {
            Steady(2);
        }

        /// <summary>
        /// see <see cref="FluidSolidTaylorCouette_Steady_P1"/>
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouette_Steady_P3() {
            Steady(3);
        }

        public static void Steady(int p = 2) {
            var Tst = new FSTaylorCouette();

            BoSSS.Solution.Application.DeleteOldPlotFiles();
            List<ZLS_Control> controlFiles = new List<ZLS_Control>();

            // Mesh levels: since each mesh requires only one nonlinear solve, finer meshes than in 'Exact' are affordable;
            // for p = 1 and 2 the coarsest level, h = 3 (8x8 cells), is left out, since it is pre-asymptotic
            // (p = 2: the order of the pressure error from h = 3 to 4 is 0.2, from h = 4 to 6 it is 2.1 and 2.7).
            int[] hS;
            switch(p) {
                case 1: hS = new[] { 4, 5, 6, 7 }; break;
                case 2: hS = new[] { 4, 5, 6 }; break;
                default: hS = new[] { 3, 4, 5 }; break;
            }
            foreach(int h in hS)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleSteady(Tst, p, h));

            foreach(var c in controlFiles) {
                Assert.IsTrue(c.TimesteppingMode == AppControl._TimesteppingMode.Steady);
                Assert.IsTrue(c.NoOfTimesteps == 1);
                // the default (Auto) must select the displacement form in steady mode
                Assert.IsTrue(c.SolidIncompressibility == SolidIncompressibility.Auto);
                Assert.IsTrue(c.EffectiveSolidIncompressibility == SolidIncompressibility.Displacement);
                c.ImmediatePlotPeriod = -1;
            }

            // same thresholds as for the time-stepping variant, 'Exact'
            SolverConvergenceTest_Exact(Tst, controlFiles.ToArray(), true, new[] {
                ("DisplacementX", p + 1 - 0.75, -1.568, 3.0),
                ("DisplacementY", p + 1 - 0.75, -1.568, 3.0),
                ("VelocityX", p + 1 - 0.5, -1.04, 3.0),
                ("VelocityY", p + 1 - 0.5, -1.04, 3.0),
                ("Pressure", p - 0.5, -0.507, 3.0)}
                );
        }

        /// <summary>
        /// Diagnostic (reporting only, no gate): one run of <see cref="FSTC.SmallCircle"/> (no slip) with
        /// time step size 10^<paramref name="log10dt"/> (100 or larger: <see cref="AppControl._TimesteppingMode.Steady"/>),
        /// to investigate whether the steady state can be computed with a single large time step.
        /// </summary>
        /// <param name="exactInitial">initial value: exact solution (as in the control file) or zero velocity, pressure and displacement</param>
        /// <param name="fixedInterface">if true, the level sets are not evolved (<see cref="BoSSS.Solution.XdgTimestepping.LevelSetHandling.None"/>), otherwise Lie splitting as in the control file</param>
        /// <param name="displacementForm">incompressibility constraint of the solid: <see cref="SolidIncompressibility.Displacement"/> or <see cref="SolidIncompressibility.Velocity"/> (default of the solver)</param>
        /// <remarks>
        /// Not a [Test]: diagnostic of .agent/miao/zls-steady-state (FINDINGS.md), reporting only; some cases are known to fail
        /// (displacement form with small time steps), and with the rate form in steady mode the results are arbitrary.
        /// To run a case, activate the attribute.
        /// </remarks>
        //[Test]
        public static void FluidSolidTaylorCouette_LargeDt_Diagnostic([Values(1, 2, 3)] int p, [Values(3, 4, 5, 6, 7)] int h, [Values(-1, 0, 1, 2, 4, 8, 100)] int log10dt, [Values(1, 3, 20, 60, 200)] int NoOfTimesteps,
            [Values(true, false)] bool exactInitial, [Values(true, false)] bool fixedInterface, [Values(false, true)] bool displacementForm) {
            LargeDtRun(p, h, log10dt, NoOfTimesteps, exactInitial, fixedInterface, displacementForm ? SolidIncompressibility.Displacement : SolidIncompressibility.Velocity);
        }

        static void LargeDtRun(int p, int h, int log10dt, int NoOfTimesteps, bool exactInitial, bool fixedInterface, SolidIncompressibility incompressibility) {
            BoSSS.Solution.Application.DeleteOldPlotFiles();
            var Tst = new FSTaylorCouette();
            var C = ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, h);
            int D = Tst.SpatialDimension;
            C.ImmediatePlotPeriod = -1;
            C.SolidIncompressibility = incompressibility;
            if(fixedInterface)
                C.Timestepper_LevelSetHandling = BoSSS.Solution.XdgTimestepping.LevelSetHandling.None;
            if(log10dt >= 100) {
                C.TimesteppingMode = AppControl._TimesteppingMode.Steady;
                C.NonLinearSolver.ConvergenceCriterion = 1e-13; // as in FSTC.SmallCircleSteady
            } else {
                double dt = Math.Pow(10, log10dt);
                C.dtMax = dt;
                C.dtMin = dt;
            }
            C.NoOfTimesteps = NoOfTimesteps;
            if(!exactInitial) {
                foreach(var spc in new[] { "A", "B", "C" }) {
                    for(int d = 0; d < D; d++) {
                        C.InitialValues_Evaluators[BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d) + "#" + spc] = X => 0.0;
                        C.InitialValues_Evaluators[VariableNames.DisplacementComponent(d) + "#" + spc] = X => 0.0;
                    }
                    C.InitialValues_Evaluators[BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc] = X => 0.0;
                }
            }
            var newton = new NewtonIterationMonitor();
            C.NonLinearSolver.CustomIterationCallback += newton.Callback;

            string name = $"FSTC-NoSlip(p={p},h={h},dt={(log10dt >= 100 ? "steady" : "1e" + log10dt)},steps={NoOfTimesteps},init={(exactInitial ? "exact" : "zero")},LS={C.Timestepper_LevelSetHandling},scheme={C.TimeSteppingScheme},incompr={C.SolidIncompressibility})";
            string E(double v) => v.ToString("0.000E+00", System.Globalization.CultureInfo.InvariantCulture);

            using(var solver = new ZLS()) {
                solver.Init(C);
                string failure = "";
                try {
                    solver.RunSolverMode();
                } catch(Exception e) {
                    failure = $"{e.GetType().Name}: {e.Message}";
                    Console.WriteLine($"{name}: solver failed: {failure}");
                }

                double[] err;
                try {
                    err = new ZLSErrorEvaluator<ZLS_Control>(solver).ComputeL2Error(0.0, C); // VelocityX, VelocityY, Pressure (mean-free), DisplacementX, DisplacementY
                } catch(Exception e) {
                    Console.WriteLine($"{name}: error evaluation failed: {e.GetType().Name}: {e.Message}");
                    err = (2 * D + 1).ForLoop(i => double.NaN);
                }

                // solid: velocity (exact: 0), divergence of the displacement (exact: 0)
                double solidVel = double.NaN, divDispl = double.NaN, ifaceMax = double.NaN;
                try {
                    var LsTrk = solver.LsTrk;
                    solidVel = Math.Sqrt(D.ForLoop(d => PlanarCouetteDiagnostics.SpeciesL2Norm(solver, BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[d], "C").Pow2()).Sum());

                    int order = LsTrk.GetCachedOrders().Count > 0 ? LsTrk.GetCachedOrders().Max() : 1;
                    var rule = LsTrk.GetXDGSpaceMetrics(LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper.GetVolumeQuadScheme(LsTrk.GetSpeciesId("C")).Compile(solver.GridData, order);
                    BoSSS.Foundation.SinglePhaseField div = null;
                    for(int d = 0; d < D; d++) {
                        var w_d = ((BoSSS.Foundation.XDG.XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == VariableNames.DisplacementVector(D)[d])).GetSpeciesShadowField("C");
                        if(div == null)
                            div = new BoSSS.Foundation.SinglePhaseField(w_d.Basis, "divDisplacement");
                        div.Derivative(1.0, w_d, d);
                    }
                    Func<double[], double, double> zero = (X, t) => 0.0;
                    divDispl = Math.Sqrt(Math.Max(0.0, div.LxError(BoSSS.Solution.Utils.NonVectorizedScalarFunction.Vectorize(zero, 0.0), (X, a, b) => (a - b).Pow2(), rule)));

                    // radial displacement of the fluid-solid interface: level set 1 is -(r^2 - R^2) initially
                    double R = 1 + 0.25 * Math.Sqrt(2);
                    var Phi2 = (BoSSS.Foundation.DGField)LsTrk.LevelSets[1];
                    ifaceMax = 360.ForLoop(delegate (int k) {
                        double phi = (k + 0.5) * 2 * Math.PI / 360;
                        PlanarCouetteDiagnostics.ProbeValueAndGradient(Phi2, new[] { R * Math.Cos(phi), R * Math.Sin(phi) }, out double val, out _);
                        return Math.Abs(val / (2 * R));
                    }).Max();
                } catch(Exception e) {
                    Console.WriteLine($"{name}: solid diagnostics failed: {e.GetType().Name}: {e.Message}");
                }

                Console.WriteLine($"{name}: Newton iterations per time step: {string.Join(",", newton.Iterations)}");
                Console.WriteLine($"{name}: residual at the start of each time step: {string.Join(",", newton.InitialResidual.Select(E))}");
                Console.WriteLine($"{name}: residual at the end of each time step:   {string.Join(",", newton.FinalResidual.Select(E))}");
                Console.WriteLine("LARGEDT-RESULT | name | L2 VelX | L2 VelY | L2 P (mean-free) | L2 DisX | L2 DisY | L2 solid velocity | L2 div(displacement), solid | max interface displacement | Newton its (per step) | last final res. | success | failure");
                Console.WriteLine(string.Join(" | ", "LARGEDT-RESULT", name, E(err[0]), E(err[1]), E(err[2]), E(err[3]), E(err[4]), E(solidVel), E(divDispl), E(ifaceMax),
                    string.Join(",", newton.Iterations), E(newton.FinalResidual.Count > 0 ? newton.FinalResidual.Last() : double.NaN),
                    (failure.Length == 0 && solver.LastSolverSuccess).ToString(), failure.Replace('\n', ' ').Replace('\r', ' ')));
            }
        }

        public static void Experimental(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            BoSSS.Solution.Application.DeleteOldPlotFiles();

            var Tst = new FSTaylorCouette();

            List<ZLS_Control> controlFiles = new List<ZLS_Control>();

            // NOTE: only a few controlFiles are added here to speed up testing.
            // To reproduce the results in the paper, add more controlFiles.
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 3));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 4));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 5));
            if(p < 2)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 6));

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

        public static void Exact(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            var Tst = new FSTaylorCouette();

            BoSSS.Solution.Application.DeleteOldPlotFiles();
            List<ZLS_Control> controlFiles = new List<ZLS_Control>();
            //var cs = new ZLS_Control[4];

            // NOTE: only a few controlFiles are added here to speed up testing.
            // To reproduce the results in the paper, add more controlFiles.
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 3));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 4));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 5));
            if(p < 2)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircle(Tst, p, 6));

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
                ("DisplacementX", p + 1 - 0.75, -1.568, 3.0),
                ("DisplacementY", p + 1 - 0.75, -1.568, 3.0),
                ("VelocityX", p + 1 - 0.5, -1.04, 3.0), 
                ("VelocityY", p + 1 - 0.5, -1.04, 3.0), 
                ("Pressure", p - 0.5, -0.507, 3.0)}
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
