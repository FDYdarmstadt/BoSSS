using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using ilPSP;
using System;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Reaction of the GNBC force on the solid (species C) at the contact line, see <see cref="ZLS_Control.GNBCReactionOnSolid"/>.
    /// The GNBC (<see cref="BoSSS.Solution.XNSECommon.NSEimmersedBoundary_GNBC"/>) acts on the fluids A and B with the form
    /// 0.5 sigma_AB (cos theta - cos theta_e) t_s each, i.e. with the force F = sigma_AB (cos theta_e - cos theta) t_s on the fluids;
    /// this form applies -F to the solid, so that the forms on A, B and C sum up to zero
    /// (same weighting of the contact-line integrals as in <see cref="EquilibriumContactLine"/>: -1, -1, +2 times MaxSigma = sigma_AB / 2).
    /// </summary>
    /// <remarks>
    /// theta is measured through fluid A between the A-B interface and the solid surface,
    /// cos theta = mu . t_s with the conormal mu of the A-B interface and the tangent t_s of the solid surface
    /// (normal to the contact line, from the A side to the B side), as in <see cref="BoSSS.Solution.XNSECommon.SurfaceTension_GNBC_Contactline"/>.
    /// Only parameter dependent (normals), like the other contact-line forms.
    /// </remarks>
    class GNBCReactionContactLineForm : ContactLineForm, ISpeciesFilter {
        int d;
        double sigma;
        double cosThetaE;

        /// <param name="sigma">fluid-fluid surface tension sigma_AB, as used by the GNBC</param>
        /// <param name="thetaE">static contact angle of the GNBC (radians, through fluid A)</param>
        public GNBCReactionContactLineForm(int d, int D, double sigma, double thetaE) : base(D) {
            this.d = d;
            this.sigma = sigma;
            this.cosThetaE = Math.Cos(thetaE);
        }

        public string ValidSpecies => "C";

        public override double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double V, double[] GradV) {
            Vector nC = SolidSurfaceNormal(ref cpv); // points into the solid
            Vector nF = FluidSurfaceNormal(ref cpv); // points from A to B
            return Integrand(nF, nC, d, sigma, cosThetaE) * V;
        }

        /// <summary>
        /// Coefficient of the test function in the form on the solid: -sigma (cos theta - cos theta_e) t_s[d]
        /// (convention of the contact-line forms: form = -F * V, here F = sigma (cos theta - cos theta_e) t_s on the solid).
        /// </summary>
        internal static double Integrand(Vector nF, Vector nC, int d, double sigma, double cosThetaE) {
            return IntegrandVector(nF, nC, sigma, cosThetaE)[d];
        }

        /// <summary>
        /// All components of <see cref="Integrand(Vector, Vector, int, double, double)"/>: -sigma (cos theta - cos theta_e) t_s.
        /// </summary>
        internal static Vector IntegrandVector(Vector nF, Vector nC, double sigma, double cosThetaE) {
            Vector mu = SurfaceUtilities.Tangent(nF, nC);  // conormal of the A-B interface (solid normal projected onto the A-B interface)
            Vector t_s = SurfaceUtilities.Tangent(nC, nF); // fluid normal projected onto the solid surface: from the A side to the B side
            double cosTheta = mu * t_s;
            return (-sigma * (cosTheta - cosThetaE)) * t_s;
        }
    }
}
