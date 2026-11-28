using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.Control;
using ilPSP;
using System;
using System.Collections.Generic;
using System.Linq;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// Access to the exact solutions (<see cref="AppControl.ExactSolutions"/>) of a control object for the comparison of numerical solutions;
    /// used by the test driver <see cref="ConvergenceTest.SolverConvergenceTest(IEnumerable{AppControl}, string, ConvergenceTestOptions, ValueTuple{string, NormType, double, double, double}[])"/>
    /// as well as by the notebook function `SpatialConvergence`, so that a test and a worksheet cannot disagree on what "exact solution available" means.
    /// </summary>
    public static class ExactSolutionLookup {

        /// <summary>
        /// Exact solution for the DG or XDG field <paramref name="f"/> from the control object, evaluated at physical time <paramref name="time"/>.
        /// </summary>
        /// <param name="ctrl">
        /// Control object; may be null (then null is returned).
        /// All exact solutions of the control object are considered, including those given as delegates;
        /// note that delegates are not serialized, i.e. they are not available in a control object which was re-loaded from a database.
        /// </param>
        /// <param name="f">The field whose exact solution is requested (identification and, for XDG fields, species names are used).</param>
        /// <param name="time">physical time at which the exact solution is evaluated</param>
        /// <returns>
        /// null, if no exact solution is available. Otherwise, a function which maps a species name to the exact solution in that species;
        /// for conventional DG fields it is to be called with `null`.
        /// For XDG fields, the key `field#species` takes precedence over the key `field`,
        /// which applies to all species (same rule as the `GetValueOrDefault` extensions of AppControlExtensions, and as `AppControl.ExactSolutions` is filled by the XNSE solvers).
        /// The exact solution is used as soon as it is specified for **any** species; for a species without an entry (e.g. the solid species of an immersed boundary,
        /// which is not solved for), the returned function yields null, which means: the exact solution there is 0.0 by convention, see <see cref="DGField_Norms.ErrorAgainstExact"/>.
        /// null is returned only if no species has an entry.
        /// </returns>
        public static Func<string, ScalarFunction> TryGetExactSolution(this AppControl ctrl, DGField f, double time) {
            if(ctrl == null)
                return null;
            IDictionary<string, ScalarFunctionTimeDep> ex;
            try {
                ex = ctrl.ExactSolutions_EvaluatorsVec;
            } catch(Exception) {
                return null;
            }
            if(ex == null || ex.Count <= 0)
                return null;

            string name = f.Identification;
            ScalarFunctionTimeDep Lookup(string spc) {
                if(spc != null && ex.TryGetValue(name + "#" + spc, out var r1))
                    return r1;
                if(ex.TryGetValue(name, out var r2))
                    return r2;
                return null;
            }

            string[] spcS = (f is XDGField xf) ? xf.Basis.Tracker.SpeciesNames.ToArray() : new string[] { null };
            var data = new Dictionary<string, ScalarFunctionTimeDep>();
            foreach(var spc in spcS) {
                var d = Lookup(spc);
                if(d != null)
                    data[spc ?? ""] = d;
            }
            if(data.Count <= 0)
                return null;

            return delegate (string spc) {
                if(!data.TryGetValue(spc ?? "", out var d))
                    return null; // no entry for this species: exact solution is 0.0 by convention, see DGField_Norms.ErrorAgainstExact
                return (MultidimensionalArray input, MultidimensionalArray output) => d(input, time, output);
            };
        }

        /// <summary>
        /// Default physical time at which a finished simulation is compared against the exact solution:
        /// - 0.0 for steady simulations (<see cref="AppControl._TimesteppingMode.Steady"/>),
        /// - <see cref="AppControl.Endtime"/>, if it is set,
        /// - otherwise <see cref="AppControl.NoOfTimesteps"/> times <see cref="AppControl.dtFixed"/>, if both are set;
        /// - otherwise an exception is thrown (the time must then be specified explicitly).
        /// </summary>
        public static double DefaultFinalTime(this AppControl ctrl) {
            if(ctrl.TimesteppingMode == AppControl._TimesteppingMode.Steady)
                return 0.0;
            if(ctrl.Endtime < double.MaxValue)
                return ctrl.Endtime;
            if(ctrl.NoOfTimesteps > 0 && ctrl.dtFixed > 0 && ctrl.dtFixed < 1.0e100)
                return ctrl.NoOfTimesteps * ctrl.dtFixed;
            throw new ArgumentException("Unable to determine the final physical time from the control object (neither steady, nor 'Endtime', nor 'NoOfTimesteps' and 'dtFixed' are set); specify it explicitly.");
        }
    }
}
