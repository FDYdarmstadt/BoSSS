using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using BoSSS.Solution.Statistic;
using BoSSS.Foundation.IO;
using NUnit.Framework;

namespace VoronoiTests.Database.Session
{
    class DGFieldArithmeticTests : SessionTest
    {
        class ErrorInfo
        {
            public double[] gridResolution;
            public long[] DOFs;
            public double[] Error;
            public Guid[] guids;
        }

        static ErrorInfo ComputeErrors(NormType norm)
        {
            string fieldName = "T";
            ISessionInfo[] sessions = GetSessions();
            ITimestepInfo[] timesteps = sessions.Select(s => s.Timesteps.Last()).ToArray();
            var fields = SpatialConvergenceAnalysis.LoadFields(new[] { fieldName }, timesteps, out Guid[] guids);
            var res = SpatialConvergenceAnalysis.Compute(fields, new[] { norm })[0];
            ErrorInfo FieldComparisonError = new ErrorInfo{
                gridResolution = res.h,
                DOFs = res.DOFs,
                Error = res.Error,
                guids = guids};
            return FieldComparisonError;
        }

        public override void Run()
        {
            L2Error();
        }

        [Test]
        public static void L2Error()
        {
            ErrorInfo computedInfo = ComputeErrors(NormType.L2_approximate);
        }

        [Test]
        public static void H1Error()
        {
            ErrorInfo computedInfo = ComputeErrors(NormType.H1_approximate);
        }

        [Test]
        public static void L2noMeanError()
        {
            ErrorInfo computedInfo = ComputeErrors(NormType.L2noMean_approximate);
        }
    }
}
