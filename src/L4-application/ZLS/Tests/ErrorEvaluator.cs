using BoSSS.Application.XNSE_Solver;
using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.Control;
using BoSSS.Solution.XdgTimestepping;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using ilPSP;
using BoSSS.Solution.NSECommon;
using BoSSS.Foundation.Grid;
using BoSSS.Solution.Utils;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using BoSSS.Foundation.Quadrature;
using BoSSS.Solution;
using BoSSS.Solution.XNSECommon;
using BoSSS.Foundation.Grid.Classic;
using ilPSP.Utils;
using ZwoLevelSetSolver;
using BoSSS.Solution.Tecplot;

namespace ZwoLevelSetSolver.Tests {

    /*
    /// <summary>
    /// base class for error evaluation within tests
    /// </summary>
    public abstract class ZLSErrorEvaluator : BoSSS.Application.XNSE_Solver.Tests.ErrorEvaluator {


        public ZLSErrorEvaluator(IApplication solver) : base(solver) {
        }

        /// <summary>
        /// Computes the L2 Error of the actual solution against the exact solution in the control object 
        /// </summary>
        public abstract double[] ComputeL2Error(double time, ZLS_Control control);

    }*/

    /// <summary>
    /// error evaluator for ZLS-based tests 
    /// computes error for: velocity, pressure 
    /// </summary>
    /// <remarks>
    /// Seems redundant with <see cref="L2ErrorLogger"/>
    /// </remarks>
    public class ZLSErrorEvaluator<T> : BoSSS.Application.XNSE_Solver.Tests.XNSEErrorEvaluator<T> where T : ZLS_Control, new() {

        public ZLSErrorEvaluator(IApplication solver) : base(solver) {

        }

        new protected ApplicationWithSolver<T> solver {
            get {
                return (ApplicationWithSolver<T>)(base.solver);
            }
        }

        /// <summary>
        /// The error integrals of the base class and of <see cref="ComputeDisplacementError"/> use the largest quadrature order
        /// in the cache of the level-set tracker (<see cref="LevelSetTracker.GetCachedOrders"/>), with fallback 1 if the cache is empty.
        /// After a steady-state computation the cache is empty: with order 1 the "L2 errors" are essentially the errors at the cell centres,
        /// and the cut-cell rules do not even integrate the volume correctly.
        /// Therefore, the cache is filled with an order which is sufficient for the L2 errors of the solution fields, 2 p + 2
        /// (p: highest DG degree of the solution; the errors agree with those of order 3 p + 6 to 4 digits,
        /// see .agent/miao/zls-steady-state/FINDINGS.md, section 11).
        /// If a sufficient order is already cached (time-stepping runs: the order of the operator), nothing changes.
        /// </summary>
        void EnsureSufficientQuadratureOrder() {
            int p = solver.CurrentStateVector.Fields.Max(f => f.Basis.Degree);
            int order = 2 * p + 2;
            var cached = solver.LsTrk.GetCachedOrders();
            if(cached.Count > 0 && cached.Max() >= order)
                return;
            solver.LsTrk.GetXDGSpaceMetrics(solver.LsTrk.SpeciesIdS.ToArray(), order, 1); // fills the cache
        }

        /*

        public double[] ComputeVelocityError(IDictionary<string, Func<double[], double, double>[]> exactVelocity, double time) {
            int D = solver.GridData.SpatialDimension;
            var FluidSpecies = exactVelocity.Keys.ToArray();
            double[] Ret = new double[D];

            int order = 0;
            if(solver.LsTrk.GetCachedOrders().Count > 0) {
                order = solver.LsTrk.GetCachedOrders().Max();
            } else {
                order = 1;
            }

            var SchemeHelper = solver.LsTrk.GetXDGSpaceMetrics(solver.LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper;

            Dictionary<string, double[]> L2Error_Species = new Dictionary<string, double[]>();
            double[] L2Error = new double[D];

            foreach(var spc in FluidSpecies) {
                L2Error_Species.Add(spc, new double[D]);

                SpeciesId spId = solver.LsTrk.GetSpeciesId(spc);
                var scheme = SchemeHelper.GetVolumeQuadScheme(spId);


                for(int d = 0; d < D; d++) {
                    string velocity = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[d];
                    ConventionalDGField Vel_d = ((XDGField)solver.CurrentStateVector.Mapping.Single(Field => Field.Identification == velocity)).GetSpeciesShadowField(spc);

                    double LxError = Vel_d.LxError(exactVelocity[spc][d].Vectorize(time), null, scheme.SaveCompile(Vel_d.GridDat, order));
                    LxError = (LxError > -1e-12 && LxError < 0) ? 0.0 : LxError; // Avoid nans if solution is too close to the analytic one
                    L2Error_Species[spc][d] = LxError.Sqrt();

                    L2Error[d] += L2Error_Species[spc][d].Pow2();

                    solver.QueryHandler.ValueQuery("L2err_" + BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d) + "#" + spc, L2Error_Species[spc][d], true);
                }
            }
            L2Error = L2Error.Select(x => x.Sqrt()).ToArray();

            for(int d = 0; d < D; d++) {
                solver.QueryHandler.ValueQuery("L2err_" + BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d), L2Error[d], true);
                Ret[d] = L2Error[d];
            }
            return L2Error;
        }

        public double ComputePressureError(IDictionary<string, Func<double[], double, double>> exactPressure, double time) {
            int D = solver.GridData.SpatialDimension;
            var FluidSpecies = exactPressure.Keys.ToArray();

            string pressureName = BoSSS.Solution.NSECommon.VariableNames.Pressure;
            XDGField pressure = (XDGField)solver.CurrentStateVector.Mapping.Single(Field => Field.Identification == pressureName);

            int order = 0;
            if(solver.LsTrk.GetCachedOrders().Count > 0) {
                order = solver.LsTrk.GetCachedOrders().Max();
            } else {
                order = 1;
            }
            //order = Math.Max(pressure.Basis.Degree * 2, order);
            Console.WriteLine("pressure error with order " + order);

            var SchemeHelper = solver.LsTrk.GetXDGSpaceMetrics(solver.LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper;

            // pass 1: mean value of pressure difference
            double DiffInt = 0;
            double Volume = 0;
            foreach(var spc in FluidSpecies) {

                SpeciesId spId = solver.LsTrk.GetSpeciesId(spc);
                var scheme = SchemeHelper.GetVolumeQuadScheme(spId);
                var rule = scheme.Compile(solver.GridData, order);

                DiffInt += pressure.GetSpeciesShadowField(spc).LxError(exactPressure[spc].Vectorize(time), (X, a, b) => (a - b), rule);
                Volume += pressure.GetSpeciesShadowField(spc).LxError(exactPressure[spc].Vectorize(time), (X, a, b) => 1.0, rule);
            }
            double PressureDiffMean = DiffInt / Volume;
            Console.WriteLine("Mean Pressure diff: " + PressureDiffMean);

            double L2Error = 0;
            Dictionary<string, double> L2Error_Species = new Dictionary<string, double>();

            foreach(var spc in FluidSpecies) {

                SpeciesId spId = solver.LsTrk.GetSpeciesId(spc);
                var scheme = SchemeHelper.GetVolumeQuadScheme(spId);
                var rule = scheme.Compile(solver.GridData, order);
                double IdV = pressure.GetSpeciesShadowField(spc).LxError(exactPressure[spc].Vectorize(time), (X, a, b) => (a - b - PressureDiffMean).Pow2(), rule);
                L2Error += IdV;
                L2Error_Species.Add(spc, IdV.Sqrt());
                solver.QueryHandler.ValueQuery("L2err_" + BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc, L2Error_Species[spc], true);

            }


            L2Error = L2Error.Sqrt();
            solver.QueryHandler.ValueQuery("L2err_" + BoSSS.Solution.NSECommon.VariableNames.Pressure, L2Error, true);
            return L2Error;
        }
        */

        IDictionary<string, Func<double[], double, double>[]> GetExactSolutionDisplacement(AppControl control) {
            int D = solver.GridData.SpatialDimension;
            return base.GetExactSolution(control, VariableNames.DisplacementVector(D));
        }

        public double[] ComputeDisplacementError(IDictionary<string, Func<double[], double, double>[]> exactDisplacement, double time) {
            int D = solver.GridData.SpatialDimension;
            var FluidSpecies = exactDisplacement.Keys.ToArray();
            //var FluidSpecies = new[] { "C" };
            double[] Ret = new double[D];

            int order = 0;
            if(solver.LsTrk.GetCachedOrders().Count > 0) {
                order = solver.LsTrk.GetCachedOrders().Max();
            } else {
                order = 1;
            }

            var SchemeHelper = solver.LsTrk.GetXDGSpaceMetrics(solver.LsTrk.SpeciesIdS.ToArray(), order, 1).XQuadSchemeHelper;

            Dictionary<string, double[]> L2Error_Species = new Dictionary<string, double[]>();
            double[] L2Error = new double[D];

            foreach(var spc in FluidSpecies) {
                L2Error_Species.Add(spc, new double[D]);

                SpeciesId spId = solver.LsTrk.GetSpeciesId(spc);
                var scheme = SchemeHelper.GetVolumeQuadScheme(spId);


                for(int d = 0; d < D; d++) {
                    string displacement = ZwoLevelSetSolver.VariableNames.DisplacementVector(D)[d];
                    //string displacement = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[d];
                    ConventionalDGField Dis_d = ((XDGField)solver.CurrentStateVector.Mapping.Single(Field => Field.Identification == displacement)).GetSpeciesShadowField(spc);

                    double LxError = Dis_d.LxError(exactDisplacement[spc][d].Vectorize(time), null, scheme.SaveCompile(Dis_d.GridDat, order));
                    LxError = (LxError > -1e-12 && LxError < 0) ? 0.0 : LxError; // Avoid nans if solution is too close to the analytic one
                    L2Error_Species[spc][d] = LxError.Sqrt();

                    L2Error[d] += L2Error_Species[spc][d].Pow2();

                    solver.QueryHandler.ValueQuery("L2err_" + ZwoLevelSetSolver.VariableNames.DisplacementComponent(d) + "#" + spc, L2Error_Species[spc][d], true);
                }
            }
            L2Error = L2Error.Select(x => x.Sqrt()).ToArray();

            for(int d = 0; d < D; d++) {
                solver.QueryHandler.ValueQuery("L2err_" + ZwoLevelSetSolver.VariableNames.DisplacementComponent(d), L2Error[d], true);
                Ret[d] = L2Error[d];
            }
            return L2Error;
        }


        /// <summary>
        /// Computes the L2 Error of the actual solution against the exact solution in the control object 
        /// (<see cref="AppControl.ExactSolutions"/>).
        /// </summary>
        override public double[] ComputeL2Error(double time, AppControl control) {
            int D = solver.GridData.SpatialDimension;
            //double[] Ret = new double[D + 1];

            EnsureSufficientQuadratureOrder();
            var Ret0 = base.ComputeL2Error(time, control);
            
            IDictionary<string, Func<double[], double, double>[]> ExactSolutionDisplacement = this.GetExactSolutionDisplacement(control);
            var Ret1 = new double[D];
            if(ExactSolutionDisplacement != null) {
                Ret1 = ComputeDisplacementError(ExactSolutionDisplacement, time);
            }
            return Ret0.Cat(Ret1);
        }
    }

    /*

    /// <summary>
    /// error evaluator for LevelSet-based tests 
    /// computes error fields for: Phi, PhiDG, gradient of PhiDG 
    /// integral values: area, length
    /// </summary>
    public class LevelSetErrorEvaluator<T> : ZLSErrorEvaluator where T: ZLS_Control, new() {

        public LevelSetErrorEvaluator(IApplication solver) : base(solver) {

        }

        new protected SolverWithLevelSetUpdater<T> solver {
            get {
                return (SolverWithLevelSetUpdater<T>)(base.solver);
            }
        }


        LevelSet exactPhi;

        LevelSetTracker exactLsTrk;

        void SetExactPhiAndLevelSetTracker(double time) {
            // exact level-set field
            Func<double[], double, double> phiExactFunc = solver.Control.Phi;
            exactPhi = new LevelSet(new Basis(solver.GridData, 8), "exactLevelSet");
            exactPhi.Clear();
            exactPhi.ProjectField(NonVectorizedScalarFunction.Vectorize(phiExactFunc, time));
            // exact level-set tracker
            exactLsTrk = new LevelSetTracker((GridData)solver.GridData,
            CutCellQuadratureMethod.Saye, 1, solver.LsTrk.SpeciesNames.ToArray(), exactPhi);
            exactLsTrk.UpdateTracker(time);
        }


        /// <summary>
        /// computes the error against the continuous level set field "Phi"
        /// </summary>
        /// <param name="exactLevelSetFunc"></param>
        /// <param name="time"></param>
        /// <param name="cm"></param>
        /// <returns></returns>
        public double ComputeLevelSetError(CellMask cm) {

            SinglePhaseField PhiCG = solver.LsUpdater.LevelSets[BoSSS.Solution.NSECommon.VariableNames.LevelSetCG].C0LevelSet;

            double L2Error = PhiCG.L2Error(exactPhi, cm);

            solver.QueryHandler.ValueQuery("L2err_Phi", L2Error, true);

            return L2Error;
        }

        /// <summary>
        /// computes the error against the discontinuous level set field "PhiDG"
        /// </summary>
        /// <param name="exactLevelSetFunc"></param>
        /// <param name="time"></param>
        /// <param name="cm"></param>
        /// <returns></returns>
        public double ComputeDGLevelSetError(CellMask cm) {


            SinglePhaseField PhiDG = solver.LsUpdater.LevelSets[BoSSS.Solution.NSECommon.VariableNames.LevelSetCG].DGLevelSet;

            double L2Error = PhiDG.L2Error(exactPhi, cm);

            solver.QueryHandler.ValueQuery("L2err_PhiDG", L2Error, true);

            return L2Error;
        }

        /// <summary>
        /// computes the error of the signed distance property
        /// </summary>
        /// <param name="cm"></param>
        /// <returns></returns>
        //public double ComputeDGLevelSetGradientError(CellMask cm) {

        //    SinglePhaseField PhiDG = solver.LsUpdater.LevelSets[VariableNames.LevelSetCG].DGLevelSet;          

        //    int D = solver.GridData.SpatialDimension;
        //    var GradientPhiDG = new VectorField<SinglePhaseField>(D.ForLoop(d => new SinglePhaseField(PhiDG.Basis, "dPhiDG_dx[" + d + "]")));
        //    GradientPhiDG.Gradient(1.0, PhiDG, cm);

        //    double GradientNorm = 0;

        //    double L2error = GradientNorm - 1.0;

        //    return L2error;
        //}

        /// <summary>
        /// computes the error of the interface points with respect to the given interface form
        /// </summary>
        /// <returns></returns>
        public double ComputeInterfacePointsError(double time) {

            SinglePhaseField PhiCG = solver.LsUpdater.LevelSets[BoSSS.Solution.NSECommon.VariableNames.LevelSetCG].C0LevelSet;
            SubGrid sbgrd = solver.LsTrk.Regions.GetCutCellSubGrid();
            MultidimensionalArray interfaceP = XNSEUtils.GetInterfacePoints(solver.LsTrk, PhiCG, sbgrd);

            Func<double[], double, double> phiExact = solver.Control.Phi;
            double error = 0.0;
            for (int i = 0; i < interfaceP.Lengths[0]; i++) {
                double dist = phiExact(interfaceP.ExtractSubArrayShallow(i, -1).To1DArray(), time);
                error += dist.Pow2();
            }

            return error.Sqrt();
        }


        /// <summary>
        /// computes the interface length in 2D and area in 3D
        /// </summary>
        /// <returns></returns>
        public double ComputeInterfaceSizeError() {

            double exactInterfaceSize = XNSEUtils.GetInterfaceLength(exactLsTrk);
            double interfaceSize = XNSEUtils.GetInterfaceLength(solver.LsTrk);

            return Math.Abs(interfaceSize- exactInterfaceSize);
        }

        /// <summary>
        /// computes the species area
        /// </summary>
        /// <returns></returns>
        public Dictionary<SpeciesId, double> ComputeSpeciesDomainSizeError() {

            Dictionary<SpeciesId, double> spcArea = new Dictionary<SpeciesId, double>();

            foreach (SpeciesId spcId in solver.LsTrk.SpeciesIdS) {
                double exactArea = XNSEUtils.GetSpeciesArea(exactLsTrk, spcId);
                double area = XNSEUtils.GetSpeciesArea(solver.LsTrk, spcId);
                double error = Math.Abs(area - exactArea);
                spcArea.Add(spcId, error);
            }

            return spcArea;
        }


        /// <summary>
        /// Computes the L2 Error of the actual solution against the exact solution in the control object 
        /// (<see cref="ZLS_Control.ExactSolutionVelocity"/> and <see cref="ZLS_Control.ExactSolutionPressure"/>).
        /// </summary>
        public override double[] ComputeL2Error(double time, ZLS_Control control) {

            SetExactPhiAndLevelSetTracker(time);

            CellMask cm = solver.LsTrk.Regions.GetCutCellMask();
            //CellMask cm = solver.LsTrk.Regions.GetNearFieldMask(1);

            var spcIds = solver.LsTrk.SpeciesIdS;

            double[] Ret = new double[2]; //4 + spcIds.Count];

            if (control.Phi != null) {
                //Ret[0] = ComputeInterfacePointsError(time);
                Ret[0] = ComputeLevelSetError(cm);
                Ret[1] = ComputeDGLevelSetError(cm);
            }
            //Ret[2] = ComputeDGLevelSetGradientError(cm);
            //Ret[3] = ComputeInterfaceSizeError();

            //Dictionary<SpeciesId, double> spcArea = ComputeSpeciesDomainSizeError();
            //int n = 4;
            //foreach (SpeciesId spc in spcIds) {
            //    Ret[n] = spcArea[spc];
            //    n++;
            //}

            return Ret;
        }

    }   */
}
