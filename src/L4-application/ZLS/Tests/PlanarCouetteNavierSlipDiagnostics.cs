using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Utils;
using ilPSP;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Records the Newton iterations of each nonlinear solve (i.e. each time step),
    /// via <see cref="BoSSS.Solution.Control.NonLinearSolverConfig.CustomIterationCallback"/>.
    /// Residual norms are rank-local (the planar tests are run serially).
    /// </summary>
    public class NewtonIterationMonitor {

        /// <summary> number of Newton iterations, per solve </summary>
        public List<int> Iterations = new List<int>();

        /// <summary> residual norm before the first Newton iteration, per solve </summary>
        public List<double> InitialResidual = new List<double>();

        /// <summary> residual norm after the last Newton iteration, per solve </summary>
        public List<double> FinalResidual = new List<double>();

        public void Callback(int iterIndex, double[] currentSol, double[] currentRes, MultigridOperator Mgop) {
            double norm = currentRes.L2Norm();
            if(iterIndex == 0 || Iterations.Count == 0) {
                Iterations.Add(iterIndex);
                InitialResidual.Add(norm);
                FinalResidual.Add(norm);
            } else {
                Iterations[Iterations.Count - 1] = iterIndex;
                FinalResidual[FinalResidual.Count - 1] = norm;
            }
        }
    }

    /// <summary>
    /// All quantities reported for one run of the planar Navier-slip Couette tests
    /// (<see cref="PlanarCouetteNavierSlip"/>, <see cref="PlanarCouetteNavierSlipTilted"/>).
    /// </summary>
    public class PlanarCouetteRunResult {
        public string Name;
        public int p;
        public int h;
        public long NoOfCells;
        /// <summary> edge length of the (square, uniform) background cells </summary>
        public double hCell;
        /// <summary> min. and max. agglomerated length scale |K_C|/|dK_C| of the solid species over the cut cells, i.e. h_C in the penalty eta = max(mu_F,mu_C)*(k+1)^2/h_C </summary>
        public double hC_min, hC_max;
        public double SlipLength;
        public double ThetaDeg;
        public double Dt;
        public int NoOfTimesteps;
        public double BeamDensity;

        /// <summary> L2 errors from <see cref="ZLSErrorEvaluator{T}"/>: VelocityX, VelocityY, Pressure (mean-free over all species), DisplacementX, DisplacementY </summary>
        public double[] L2Errors;
        public static readonly string[] L2ErrorNames = new[] { "VelocityX", "VelocityY", "Pressure", "DisplacementX", "DisplacementY" };

        /// <summary> pressure L2 error without subtracting any mean value </summary>
        public double PressureRaw;
        /// <summary> pressure L2 error, the mean of (p_h - p_ex) subtracted per species </summary>
        public double PressureMeanFreePerSpecies;
        /// <summary> mean of (p_h - p_ex) over the fluid (A) and the solid (C) domain </summary>
        public double PressureMeanA, PressureMeanC;

        /// <summary> exact slip velocity b = l*a (solid velocity is 0) </summary>
        public double SlipExact;
        /// <summary> computed slip velocity t.(u_A - u_C) at the interface, mean over the probe points </summary>
        public double SlipComputed;
        /// <summary> max. deviation of t.(u_A - u_C) from <see cref="SlipExact"/> over the probe points </summary>
        public double SlipMaxDev;
        /// <summary> exact fluid shear rate a </summary>
        public double ShearRateExact;
        /// <summary> computed fluid shear rate -t.(grad u_A + grad u_A^T) n at the interface, mean over the probe points </summary>
        public double ShearRateComputed;
        /// <summary> max. abs. Navier-slip residual t.(u_A + l (grad u_A + grad u_A^T) n - u_C) over the probe points </summary>
        public double NavierResidualMax;
        /// <summary> root mean square, over the probe points, of the deviation of t.(u_A - u_C) from <see cref="SlipExact"/> </summary>
        public double SlipRmsDev;
        /// <summary> root mean square of the Navier-slip residual over the probe points </summary>
        public double NavierResidualRms;
        /// <summary> mean of the Navier-slip residual (with sign) over the probe points </summary>
        public double NavierResidualMean;
        /// <summary> number of probe points on the interface </summary>
        public int NoOfProbePoints;
        /// <summary> mean, over the probe points, of the length scale h_C (see <see cref="hC_min"/>) of the cell which contains the probe point </summary>
        public double hC_MeanAtProbePoints;
        /// <summary> residual norm before the first Newton iteration, per time step </summary>
        public double[] NewtonInitialResidual;

        public int[] NewtonIterations;
        public double[] NewtonFinalResidual;
        public bool SolverSuccess;

        public double L2(string name) => L2Errors[Array.IndexOf(L2ErrorNames, name)];

        static string E(double v) => v.ToString("0.000E+00", CultureInfo.InvariantCulture);
        static string F(double v) => v.ToString("0.#####", CultureInfo.InvariantCulture);

        /// <summary> header for <see cref="ToRow"/> </summary>
        public static string Header =>
            "PLANAR-RESULT | name | p | h | #cells | h_cell | hC_min..hC_max | l | l/h_cell | theta[deg] | dt | #steps | "
            + "L2 VelX | L2 VelY | L2 P raw | L2 P mean-free(global) | L2 P mean-free(per species) | mean(p_h-p) A | mean(p_h-p) C | L2 DisX | L2 DisY | "
            + "slip computed | slip exact | max|slip dev| | shear rate computed | shear rate exact | max|Navier residual| | Newton its (max/last) | final res. (max) | success | "
            + "#probe points | rms slip dev | rms Navier residual | mean Navier residual | initial res. of last step | mean h_C at probe points";

        /// <summary> one line, '|'-separated, for grepping from the console output </summary>
        public string ToRow() {
            return string.Join(" | ", new string[] {
                "PLANAR-RESULT", Name, p.ToString(), h.ToString(), NoOfCells.ToString(), F(hCell), F(hC_min) + ".." + F(hC_max),
                F(SlipLength), F(SlipLength / hCell), F(ThetaDeg), E(Dt), NoOfTimesteps.ToString(),
                E(L2("VelocityX")), E(L2("VelocityY")), E(PressureRaw), E(L2("Pressure")), E(PressureMeanFreePerSpecies), E(PressureMeanA), E(PressureMeanC),
                E(L2("DisplacementX")), E(L2("DisplacementY")),
                E(SlipComputed), E(SlipExact), E(SlipMaxDev), E(ShearRateComputed), E(ShearRateExact), E(NavierResidualMax),
                (NewtonIterations.Length > 0 ? NewtonIterations.Max() : -1) + "/" + (NewtonIterations.Length > 0 ? NewtonIterations.Last() : -1),
                E(NewtonFinalResidual.Length > 0 ? NewtonFinalResidual.Max() : double.NaN),
                SolverSuccess.ToString(),
                NoOfProbePoints.ToString(), E(SlipRmsDev), E(NavierResidualRms), E(NavierResidualMean),
                E(NewtonInitialResidual != null && NewtonInitialResidual.Length > 0 ? NewtonInitialResidual.Last() : double.NaN),
                F(hC_MeanAtProbePoints)
            });
        }
    }

    /// <summary>
    /// Post-processing for the planar Navier-slip Couette tests.
    /// </summary>
    public static class PlanarCouetteDiagnostics {

        /// <summary>
        /// Evaluates a DG field and its gradient at a single point (global coordinates); serial runs only.
        /// </summary>
        public static void ProbeValueAndGradient(DGField f, double[] X, out double val, out double[] grad) {
            var gd = f.GridDat;
            int D = X.Length;
            gd.LocatePoint(X, out long GlobalID, out long globalIndex, out bool inside, out bool onThisProcess);
            if(!inside)
                throw new ArgumentException("probe point outside of grid");
            if(gd.CellPartitioning.MpiSize != 1)
                throw new NotSupportedException("probing only implemented for serial runs");
            int j = (int)(globalIndex - gd.CellPartitioning.i0);

            MultidimensionalArray inp = MultidimensionalArray.Create(1, D);
            for(int i = 0; i < D; i++)
                inp[0, i] = X[i];
            MultidimensionalArray outp = MultidimensionalArray.Create(1, 1, D);
            gd.TransformGlobal2Local(inp, outp, j, 1, 0);
            NodeSet ns = new NodeSet(gd.iGeomCells.GetRefElement(j), outp.ExtractSubArrayShallow(0, -1, -1), false);

            MultidimensionalArray res = MultidimensionalArray.Create(1, 1);
            f.Evaluate(j, 1, ns, res);
            val = res[0, 0];

            MultidimensionalArray gres = MultidimensionalArray.Create(1, 1, D);
            f.EvaluateGradient(j, 1, ns, gres);
            grad = new double[D];
            for(int d = 0; d < D; d++)
                grad[d] = gres[0, 0, d];
        }

        /// <summary>
        /// L2 norm of the part of the XDG field <paramref name="fieldName"/> (a field of the solution vector) which belongs to species <paramref name="species"/>.
        /// </summary>
        public static double SpeciesL2Norm(ZLS solver, string fieldName, string species) {
            var LsTrk = solver.LsTrk;
            int order = LsTrk.GetCachedOrders().Count > 0 ? LsTrk.GetCachedOrders().Max() : 1;
            var SchemeHelper = LsTrk.GetXDGSpaceMetrics(LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper;
            var rule = SchemeHelper.GetVolumeQuadScheme(LsTrk.GetSpeciesId(species)).Compile(solver.GridData, order);

            XDGField field = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == fieldName);
            Func<double[], double, double> zero = (X, t) => 0.0;
            double sq = field.GetSpeciesShadowField(species).LxError(zero.Vectorize(0.0), (X, a, b) => (a - b).Pow2(), rule);
            return Math.Sqrt(Math.Max(sq, 0.0));
        }

        /// <summary>
        /// Computes all quantities of <see cref="PlanarCouetteRunResult"/> for a finished run.
        /// </summary>
        /// <param name="tangent">interface tangent t</param>
        /// <param name="normalFluidToSolid">interface normal n, pointing from the fluid (A) into the solid (C)</param>
        /// <param name="interfacePoints">probe points on the interface</param>
        /// <param name="exactPressure">exact pressure, per species</param>
        public static PlanarCouetteRunResult Evaluate(ZLS solver, ZLS_Control C, NewtonIterationMonitor newton,
            string name, int p, int h, double slipLength, double thetaDeg, double dt, int NoOfTimesteps, double BeamDensity,
            double exactSlip, double exactShearRate, double[] tangent, double[] normalFluidToSolid, double[][] interfacePoints,
            Func<string, Func<double[], double, double>> exactPressure) {
            return Evaluate(solver, C, newton, name, p, h, slipLength, thetaDeg, dt, NoOfTimesteps, BeamDensity,
                exactSlip, exactShearRate, interfacePoints.Select(X => tangent).ToArray(), interfacePoints.Select(X => normalFluidToSolid).ToArray(), interfacePoints,
                exactPressure);
        }

        /// <summary>
        /// Computes all quantities of <see cref="PlanarCouetteRunResult"/> for a finished run; variant for curved interfaces,
        /// where tangent and normal are given per probe point.
        /// </summary>
        /// <param name="tangents">interface tangent t, for each probe point</param>
        /// <param name="normalsFluidToSolid">interface normal n, pointing from the fluid (A) into the solid (C), for each probe point</param>
        /// <param name="interfacePoints">probe points on the interface</param>
        /// <param name="exactPressure">exact pressure, per species</param>
        public static PlanarCouetteRunResult Evaluate(ZLS solver, ZLS_Control C, NewtonIterationMonitor newton,
            string name, int p, int h, double slipLength, double thetaDeg, double dt, int NoOfTimesteps, double BeamDensity,
            double exactSlip, double exactShearRate, double[][] tangents, double[][] normalsFluidToSolid, double[][] interfacePoints,
            Func<string, Func<double[], double, double>> exactPressure) {
            if(tangents.Length != interfacePoints.Length || normalsFluidToSolid.Length != interfacePoints.Length)
                throw new ArgumentException("expecting one tangent and one normal per probe point");

            int D = solver.GridData.SpatialDimension;
            var R = new PlanarCouetteRunResult() {
                Name = name, p = p, h = h, SlipLength = slipLength, ThetaDeg = thetaDeg, Dt = dt, NoOfTimesteps = NoOfTimesteps, BeamDensity = BeamDensity,
                SlipExact = exactSlip, ShearRateExact = exactShearRate,
                NewtonIterations = newton.Iterations.ToArray(), NewtonFinalResidual = newton.FinalResidual.ToArray(),
                NewtonInitialResidual = newton.InitialResidual.ToArray(),
                NoOfProbePoints = interfacePoints.Length,
                SolverSuccess = solver.LastSolverSuccess
            };

            // grid
            // ====
            R.NoOfCells = solver.GridData.CellPartitioning.TotalLength;
            {
                double maxVol = 0;
                int J = solver.GridData.iLogicalCells.NoOfLocalUpdatedCells;
                for(int j = 0; j < J; j++)
                    maxVol = Math.Max(maxVol, solver.GridData.iGeomCells.GetCellVolume(j));
                R.hCell = Math.Pow(maxVol, 1.0 / D); // uniform square cells
            }

            var LsTrk = solver.LsTrk;
            int order = LsTrk.GetCachedOrders().Count > 0 ? LsTrk.GetCachedOrders().Max() : 1;

            // length scale of the solid in the cut cells (as used in the interface penalty)
            // ==============================================================================
            {
                var Agg = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), order, C.AgglomerationThreshold);
                var clsC = Agg.CellLengthScales[LsTrk.GetSpeciesId("C")];
                double hmin = double.NaN, hmax = double.NaN;
                foreach(int j in LsTrk.Regions.GetCutCellMask4LevSet(1).ItemEnum) {
                    hmin = double.IsNaN(hmin) ? clsC[j] : Math.Min(hmin, clsC[j]);
                    hmax = double.IsNaN(hmax) ? clsC[j] : Math.Max(hmax, clsC[j]);
                }
                R.hC_min = hmin;
                R.hC_max = hmax;

                // interface-weighted mean (for uniformly distributed probe points)
                double hSum = 0;
                foreach(double[] X in interfacePoints) {
                    solver.GridData.LocatePoint(X, out long GlobalID, out long globalIndex, out bool inside, out bool onThisProcess);
                    if(!inside)
                        throw new ArgumentException("probe point outside of grid");
                    hSum += clsC[(int)(globalIndex - solver.GridData.CellPartitioning.i0)];
                }
                R.hC_MeanAtProbePoints = interfacePoints.Length > 0 ? hSum / interfacePoints.Length : double.NaN;
            }

            // L2 errors
            // =========
            var evaluator = new ZLSErrorEvaluator<ZLS_Control>(solver);
            R.L2Errors = evaluator.ComputeL2Error(0.0, C);

            // pressure: raw and per-species mean-free
            // =======================================
            {
                XDGField pressure = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == BoSSS.Solution.NSECommon.VariableNames.Pressure);
                var SchemeHelper = LsTrk.GetXDGSpaceMetrics(LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper;

                double rawSq = 0, mfSq = 0;
                foreach(string spc in new[] { "A", "C" }) {
                    var exactP = exactPressure(spc).Vectorize(0.0);
                    var rule = SchemeHelper.GetVolumeQuadScheme(LsTrk.GetSpeciesId(spc)).Compile(solver.GridData, order);
                    var pSpc = pressure.GetSpeciesShadowField(spc);

                    double diffInt = pSpc.LxError(exactP, (X, a, b) => (a - b), rule);
                    double vol = pSpc.LxError(exactP, (X, a, b) => 1.0, rule);
                    double mean = vol > 0 ? diffInt / vol : 0.0;
                    rawSq += pSpc.LxError(exactP, (X, a, b) => (a - b).Pow2(), rule);
                    mfSq += pSpc.LxError(exactP, (X, a, b) => (a - b - mean).Pow2(), rule);

                    if(spc == "A")
                        R.PressureMeanA = mean;
                    else
                        R.PressureMeanC = mean;
                }
                R.PressureRaw = Math.Sqrt(Math.Max(rawSq, 0.0));
                R.PressureMeanFreePerSpecies = Math.Sqrt(Math.Max(mfSq, 0.0));
            }

            // interface: slip velocity, shear rate, Navier-slip residual
            // ==========================================================
            if(interfacePoints.Length <= 0) {
                R.SlipComputed = double.NaN;
                R.SlipMaxDev = double.NaN;
                R.ShearRateComputed = double.NaN;
                R.NavierResidualMax = double.NaN;
                R.SlipRmsDev = double.NaN;
                R.NavierResidualRms = double.NaN;
                R.NavierResidualMean = double.NaN;
            } else {
                var velA = new DGField[D];
                var velC = new DGField[D];
                for(int d = 0; d < D; d++) {
                    var Vel_d = (XDGField)solver.CurrentStateVector.Mapping.Single(f => f.Identification == BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[d]);
                    velA[d] = Vel_d.GetSpeciesShadowField("A");
                    velC[d] = Vel_d.GetSpeciesShadowField("C");
                }

                var slips = new List<double>();
                var shearRates = new List<double>();
                var residuals = new List<double>();
                for(int iPt = 0; iPt < interfacePoints.Length; iPt++) {
                    double[] X = interfacePoints[iPt];
                    double[] tangent = tangents[iPt];
                    double[] normalFluidToSolid = normalsFluidToSolid[iPt];
                    double[] uA = new double[D], uC = new double[D];
                    double[,] gradUA = new double[D, D]; // gradUA[i,j] = d u_i / d x_j
                    for(int i = 0; i < D; i++) {
                        ProbeValueAndGradient(velA[i], X, out uA[i], out double[] g);
                        for(int j = 0; j < D; j++)
                            gradUA[i, j] = g[j];
                        ProbeValueAndGradient(velC[i], X, out uC[i], out _);
                    }

                    // t.(grad u + grad u^T) n
                    double tSn = 0;
                    for(int i = 0; i < D; i++)
                        for(int j = 0; j < D; j++)
                            tSn += tangent[i] * (gradUA[i, j] + gradUA[j, i]) * normalFluidToSolid[j];

                    double slip = 0;
                    for(int i = 0; i < D; i++)
                        slip += tangent[i] * (uA[i] - uC[i]);

                    slips.Add(slip);
                    shearRates.Add(-tSn);
                    // Navier-slip residual; for free slip (l = infinity), the residual of the condition t.(grad u + grad u^T) n = 0
                    residuals.Add(double.IsPositiveInfinity(slipLength) ? tSn : slip + slipLength * tSn);
                }

                R.SlipComputed = slips.Average();
                R.SlipMaxDev = slips.Max(s => Math.Abs(s - exactSlip));
                R.ShearRateComputed = shearRates.Average();
                R.NavierResidualMax = residuals.Max(r => Math.Abs(r));
                R.SlipRmsDev = Math.Sqrt(slips.Average(s => (s - exactSlip).Pow2()));
                R.NavierResidualRms = Math.Sqrt(residuals.Average(r => r.Pow2()));
                R.NavierResidualMean = residuals.Average();
            }

            return R;
        }

        /// <summary>
        /// Prints the result (header and one row), plus the individual L2 errors.
        /// </summary>
        public static void Print(PlanarCouetteRunResult R) {
            for(int i = 0; i < R.L2Errors.Length; i++)
                Console.WriteLine($"{R.Name}: L2 error '{PlanarCouetteRunResult.L2ErrorNames[i]}': \t{R.L2Errors[i]:E6}");
            Console.WriteLine($"{R.Name}: pressure L2 error raw {R.PressureRaw:E6}, mean-free (global) {R.L2("Pressure"):E6}, mean-free (per species) {R.PressureMeanFreePerSpecies:E6}, mean(p_h - p) A {R.PressureMeanA:E6}, C {R.PressureMeanC:E6}");
            Console.WriteLine($"{R.Name}: slip velocity computed {R.SlipComputed:E10} exact {R.SlipExact:E10} (max dev {R.SlipMaxDev:E3}); shear rate computed {R.ShearRateComputed:E10} exact {R.ShearRateExact:E10}; max |Navier residual| {R.NavierResidualMax:E3}");
            Console.WriteLine($"{R.Name}: Newton iterations per time step: {string.Join(",", R.NewtonIterations)}; final residual norms: {string.Join(",", R.NewtonFinalResidual.Select(r => r.ToString("E2", CultureInfo.InvariantCulture)))}");
            if(R.NewtonInitialResidual != null)
                Console.WriteLine($"{R.Name}: residual norms at the start of each time step: {string.Join(",", R.NewtonInitialResidual.Select(r => r.ToString("E2", CultureInfo.InvariantCulture)))}");
            if(R.NoOfProbePoints > 0)
                Console.WriteLine($"{R.Name}: {R.NoOfProbePoints} probe points on the interface: rms slip deviation {R.SlipRmsDev:E3}, Navier residual rms {R.NavierResidualRms:E3}, mean {R.NavierResidualMean:E3}; mean h_C at the probe points {R.hC_MeanAtProbePoints:E4}");
            Console.WriteLine(PlanarCouetteRunResult.Header);
            Console.WriteLine(R.ToRow());
        }
    }
}
