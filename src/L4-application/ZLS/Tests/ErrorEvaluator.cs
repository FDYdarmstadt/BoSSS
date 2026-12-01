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

   
}
