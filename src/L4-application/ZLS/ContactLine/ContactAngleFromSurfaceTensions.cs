using System;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Static contact angle and normal force components at the fluid-fluid-solid contact line,
    /// computed from the three surface tensions.
    ///
    /// Since the solid surface is represented by a single smooth level set, the cusp of the Neumann triangle
    /// cannot be resolved; it is assumed to be symmetric about the solid level-set normal, i.e.
    /// the A-C and the B-C tension each make the same angle \f$ \beta \f$ with the (inward) solid normal.
    /// Then, force balance in normal and tangential direction reads
    /// \f[
    ///    \sigma_{AB} \sin \alpha = (\sigma_{AC} + \sigma_{BC}) \cos \beta, \quad
    ///    \sigma_{AB} \cos \alpha = (\sigma_{BC} - \sigma_{AC}) \sin \beta,
    /// \f]
    /// where \f$ \alpha \f$ is the angle between the A-B interface and the solid level-set tangent, measured through fluid A.
    /// </summary>
    public static class ContactAngleFromSurfaceTensions {

        /// <summary>
        /// Result of <see cref="Compute"/>
        /// </summary>
        public struct Result {

            /// <summary>
            /// static contact angle \f$ \theta_s = \alpha \f$ in radians, measured through fluid A
            /// (the same convention as for <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.theta_e"/> in the GNBC);
            /// </summary>
            public double ThetaS;

            /// <summary>
            /// half opening angle of the (unresolved) solid cusp, in radians
            /// </summary>
            public double Beta;

            /// <summary>
            /// normal component of the A-C tension, \f$ -\sigma_{AC} \cos \beta \f$
            /// </summary>
            public double n_AC;

            /// <summary>
            /// normal component of the B-C tension, \f$ -\sigma_{BC} \cos \beta \f$
            /// </summary>
            public double n_BC;

            /// <summary>
            /// normal component of the A-B tension, \f$ \sigma_{AB} \sin \alpha \f$
            /// </summary>
            public double n_AB;
        }

        /// <summary>
        /// Computes the static contact angle and the normal components from the three surface tensions.
        /// </summary>
        /// <param name="sigma_AB">fluid-fluid surface tension (A-B, e.g. liquid-gas)</param>
        /// <param name="sigma_AC">fluid A - solid surface tension</param>
        /// <param name="sigma_BC">fluid B - solid surface tension</param>
        /// <exception cref="ArgumentException">
        /// if any tension is not positive, or if the Neumann triangle inequality
        /// \f$ |\sigma_{AC} - \sigma_{BC}| \leq \sigma_{AB} \leq \sigma_{AC} + \sigma_{BC} \f$ is violated.
        /// </exception>
        public static Result Compute(double sigma_AB, double sigma_AC, double sigma_BC) {
            if(!(sigma_AB > 0.0 && sigma_AC > 0.0 && sigma_BC > 0.0 && double.IsFinite(sigma_AB + sigma_AC + sigma_BC)))
                throw new ArgumentException($"Surface tensions must be positive and finite (sigma_AB = {sigma_AB}, sigma_AC = {sigma_AC}, sigma_BC = {sigma_BC}).");
            if(sigma_AB < Math.Abs(sigma_BC - sigma_AC) || sigma_AB > sigma_BC + sigma_AC)
                throw new ArgumentException($"Neumann triangle inequality |sigma_BC - sigma_AC| <= sigma_AB <= sigma_BC + sigma_AC violated "
                    + $"(sigma_AB = {sigma_AB}, sigma_AC = {sigma_AC}, sigma_BC = {sigma_BC}): no equilibrium exists.");

            double sin2b = ((sigma_BC + sigma_AC) * (sigma_BC + sigma_AC) - sigma_AB * sigma_AB) / (4.0 * sigma_BC * sigma_AC);
            sin2b = Math.Clamp(sin2b, 0.0, 1.0);
            double sb = Math.Sqrt(sin2b);
            double cb = Math.Sqrt(1.0 - sin2b);

            double ca = Math.Clamp((sigma_BC - sigma_AC) * sb / sigma_AB, -1.0, 1.0);
            double alpha = Math.Acos(ca);
            double sa = Math.Sin(alpha);

            var R = new Result() {
                ThetaS = alpha,
                Beta = Math.Asin(sb),
                n_AC = -sigma_AC * cb,
                n_BC = -sigma_BC * cb,
                n_AB = sigma_AB * sa
            };

            // check force balance
            double tol = 1.0e-10 * Math.Max(sigma_AB, Math.Max(sigma_AC, sigma_BC));
            double resNormal = R.n_AC + R.n_BC + R.n_AB;
            double resTangential = -sigma_AB * ca + (sigma_BC - sigma_AC) * sb;
            if(!(Math.Abs(resNormal) <= tol) || !(Math.Abs(resTangential) <= tol))
                throw new ArithmeticException($"Contact line force balance not satisfied: normal residual {resNormal}, tangential residual {resTangential}.");

            return R;
        }
    }
}
