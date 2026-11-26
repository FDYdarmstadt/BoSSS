using BoSSS.Solution.XNSECommon;
using NUnit.Framework;
using System;
using ZwoLevelSetSolver.ContactLine;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Tests for <see cref="ContactAngleFromSurfaceTensions"/> and <see cref="ZLS_Control.UseSurfaceTensionsForContactAngle"/>;
    /// no solver run.
    /// </summary>
    [TestFixture]
    public static class ContactAngleFromSurfaceTensionsTests {

        /// <summary>
        /// reference values (rounded to 3 or 4 digits), with liquid = A, gas = B
        /// </summary>
        static readonly (double AB, double AC, double BC, double BetaDeg, double ThetaSDeg, double n_AC, double n_BC, double n_AB)[] ReferenceCases = new[] {
            (2.0, 2.0, 2.0, 60.000, 90.000, -1.0000, -1.0000, 2.0000),          // equal tensions
            (1.0, 1.0, 1.0, 60.000, 90.000, -0.5000, -0.5000, 1.0000),          // unit tensions
            (46.0, 36.0, 31.0, 46.811, 94.545, -24.6387, -21.2166, 45.8553),    // glycerol on silicone (Style et al.)
            (17.0, 16.0, 28.0, 73.474, 47.412, -4.5513, -7.9648, 12.5161),      // fluorinated oil on silicone (Style et al.)
            (1.0, 0.8, 1.2, 62.114, 69.295, -0.3742, -0.5612, 0.9354),          // general asymmetric
        };

        /// <summary>
        /// comparison against reference values
        /// </summary>
        [Test]
        public static void ReferenceValues() {
            double toDeg = 180.0 / Math.PI;
            foreach(var c in ReferenceCases) {
                var R = ContactAngleFromSurfaceTensions.Compute(c.AB, c.AC, c.BC);
                string name = $"sigma_AB = {c.AB}, sigma_AC = {c.AC}, sigma_BC = {c.BC}";

                Assert.AreEqual(c.BetaDeg, R.Beta * toDeg, 1.0e-3, "beta: " + name);
                Assert.AreEqual(c.ThetaSDeg, R.ThetaS * toDeg, 1.0e-3, "theta_s: " + name);
                Assert.AreEqual(c.n_AC, R.n_AC, 1.0e-4, "n_AC: " + name);
                Assert.AreEqual(c.n_BC, R.n_BC, 1.0e-4, "n_BC: " + name);
                Assert.AreEqual(c.n_AB, R.n_AB, 1.0e-4, "n_AB: " + name);
            }
        }

        /// <summary>
        /// For equal tensions, the static contact angle must be exactly the default <see cref="PhysicalParameters.theta_e"/> (pi/2).
        /// </summary>
        [Test]
        public static void EqualTensionsGiveRightAngle() {
            foreach(double sigma in new[] { 1.0, 2.0, 0.07275, 3.7, 1.0e-5 }) {
                var R = ContactAngleFromSurfaceTensions.Compute(sigma, sigma, sigma);
                Assert.IsTrue(R.ThetaS == Math.PI / 2, $"sigma = {sigma}: theta_s = {R.ThetaS}, expecting exactly pi/2");
                Assert.IsTrue(R.n_AB == sigma, $"sigma = {sigma}: n_AB = {R.n_AB}, expecting exactly {sigma}");
            }
        }

        /// <summary>
        /// invalid input must throw
        /// </summary>
        [Test]
        public static void InvalidInput() {
            Assert.Throws<ArgumentException>(() => ContactAngleFromSurfaceTensions.Compute(10, 1, 1)); // triangle inequality: sigma_AB too large
            Assert.Throws<ArgumentException>(() => ContactAngleFromSurfaceTensions.Compute(1, 3, 1)); // triangle inequality: sigma_AB too small
            Assert.Throws<ArgumentException>(() => ContactAngleFromSurfaceTensions.Compute(1, 0, 1));
            Assert.Throws<ArgumentException>(() => ContactAngleFromSurfaceTensions.Compute(1, 1, -1));
            Assert.Throws<ArgumentException>(() => ContactAngleFromSurfaceTensions.Compute(double.NaN, 1, 1));
        }

        /// <summary>
        /// the physical parameters passed to the GNBC
        /// </summary>
        [Test]
        public static void ControlSwitch() {
            double theta_manual = 80.0 * Math.PI / 180.0;
            var C = new ZLS_Control();
            C.PhysicalParameters.Sigma = 46;
            C.PhysicalParameters.theta_e = theta_manual;
            C.PhysicalParameters.Sigma_AC = 36;
            C.PhysicalParameters.Sigma_BC = 31;

            // switch off (default): unchanged
            Assert.IsFalse(C.UseSurfaceTensionsForContactAngle);
            Assert.AreSame(C.PhysicalParameters, ZLS.GetContactLinePhysParams(C));

            // switch on: computed angle, original parameters unchanged
            C.UseSurfaceTensionsForContactAngle = true;
            var pGNBC = ZLS.GetContactLinePhysParams(C);
            Assert.AreEqual(94.545, pGNBC.theta_e * 180.0 / Math.PI, 1.0e-3);
            Assert.AreEqual(theta_manual, C.PhysicalParameters.theta_e);
            Assert.AreEqual(C.PhysicalParameters.Sigma, pGNBC.Sigma);

            // switch on, equal tensions: identical to the default angle
            C.PhysicalParameters.theta_e = Math.PI / 2;
            C.PhysicalParameters.Sigma_AC = 46;
            C.PhysicalParameters.Sigma_BC = 46;
            Assert.IsTrue(C.PhysicalParameters.Equals(ZLS.GetContactLinePhysParams(C)));

            // the tensions are part of the equality of the physical parameters (e.g. for the job manager)
            var p2 = (PhysicalParameters)C.PhysicalParameters.Clone();
            p2.Sigma_AC += 1.0;
            Assert.IsFalse(C.PhysicalParameters.Equals(p2));

            // switch on, tensions not set
            var C2 = new ZLS_Control();
            C2.UseSurfaceTensionsForContactAngle = true;
            Assert.Throws<ArgumentException>(() => ZLS.GetContactLinePhysParams(C2));
        }
    }
}
