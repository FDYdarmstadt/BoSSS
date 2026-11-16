using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Linq;
using NSEVariableNames = BoSSS.Solution.NSECommon.VariableNames;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Contact-line forces on the solid, distributed over a band of half-width \f$ \varepsilon \f$ on the solid surface
    /// (<see cref="ZLS_Control.ContactLineForceWidth"/>) instead of acting as line forces:
    /// \f[
    ///    \int_{\Gamma_C} \delta_\varepsilon(\psi)\, |\mathbf P_C \nabla\psi|\, \mathbf F \cdot \{\mathbf v\} \, dS, \qquad
    ///    \{\mathbf v\} = \tfrac{1}{2}(\mathbf v_{fluid} + \mathbf v_C), \qquad
    ///    \delta_\varepsilon(\psi) = \frac{1}{2\varepsilon}\Big(1 + \cos\frac{\pi\psi}{\varepsilon}\Big) \text{ for } |\psi| < \varepsilon ,
    /// \f]
    /// with the coordinate \f$ \psi \f$ from <see cref="ContactLineCoordinate"/> and
    /// \f$ \mathbf F = \sigma_{AB} \boldsymbol\mu + (\sigma_{BC} - \sigma_{AC}) \mathbf t_s \f$ evaluated with the local normals
    /// (same expressions as <see cref="LaplaceBeltramiEquilibriumForm"/> on C and <see cref="SolidSurfaceTensionContactLineForm"/>),
    /// optionally plus the reaction of the GNBC force, \f$ \sigma_{AB} (\cos\theta - \cos\theta_e) \mathbf t_s \f$
    /// (<see cref="ZLS_Control.GNBCReactionOnSolid"/>, <see cref="GNBCReactionContactLineForm"/>).
    /// The weight integrates to one across the band, so the total force per unit length of contact line is unchanged.
    /// One instance per fluid-solid pair (A-C and B-C), since the band crosses the contact line.
    /// </summary>
    class DistributedContactLineForce : SurfaceEquation {

        string fluidSpecies;
        string codomainName;

        /// <param name="sigma_AB">fluid-fluid surface tension (pull of the A-B interface)</param>
        /// <param name="sigmaDiff">\f$ \sigma_{BC} - \sigma_{AC} \f$ for the tangential solid line force; 0 to switch it off</param>
        /// <param name="width">half-width \f$ \varepsilon \f$ of the band</param>
        /// <param name="gnbcReactionSigma">
        /// if non-zero: sigma_AB of the GNBC, whose reaction -sigma_AB (cos theta_e - cos theta) t_s is added to the band force
        /// (<see cref="ZLS_Control.GNBCReactionOnSolid"/>, <see cref="GNBCReactionContactLineForm"/>); 0 (default): no reaction
        /// </param>
        /// <param name="gnbcThetaE">static contact angle of the GNBC (radians), only used with <paramref name="gnbcReactionSigma"/></param>
        public DistributedContactLineForce(string fluidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width,
            double gnbcReactionSigma = 0.0, double gnbcThetaE = 0.0) {
            this.fluidSpecies = fluidSpecies;
            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            AddVariableNames(NSEVariableNames.VelocityVector(D));
            var form = new DistributedContactLineForceForm(fluidSpecies, "C", d, D, sigma_AB, sigmaDiff, width, gnbcReactionSigma, gnbcThetaE);
            AddParameter(form.ParameterOrdering.ToArray());
            AddComponent(form);
        }

        public override string FirstSpeciesName => fluidSpecies;

        public override string SecondSpeciesName => "C";

        public override string CodomainName => codomainName;
    }

    /// <summary>
    /// Integrand of <see cref="DistributedContactLineForce"/>, on the solid surface (level set 1), as a jump of the traction:
    /// tested with the average of the fluid and solid test functions (see the comment in <see cref="InnerEdgeForm"/>).
    /// </summary>
    class DistributedContactLineForceForm : ILevelSetForm, ISupportsJacobianComponent {

        string fluidSpecies;
        string solidSpecies;
        int d;
        int D;
        double sigma_AB;
        double sigmaDiff;
        double width;
        double gnbcReactionSigma;
        double gnbcCosThetaE;
        string[] parameters;

        public DistributedContactLineForceForm(string fluidSpecies, string solidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width,
            double gnbcReactionSigma = 0.0, double gnbcThetaE = 0.0) {
            if(!(width > 0.0))
                throw new ArgumentOutOfRangeException(nameof(width), "half-width of the contact-line band must be positive");
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.d = d;
            this.D = D;
            this.sigma_AB = sigma_AB;
            this.sigmaDiff = sigmaDiff;
            this.width = width;
            this.gnbcReactionSigma = gnbcReactionSigma;
            this.gnbcCosThetaE = Math.Cos(gnbcThetaE);
            parameters = ContactLineCoordinate.Names(D)
                .Cat(NSEVariableNames.AsLevelSetVariable(VariableNames.SolidLevelSetCG, NSEVariableNames.NormalVector(D)));
        }

        public int LevelSetIndex => 1;

        public string PositiveSpecies => solidSpecies;

        public string NegativeSpecies => fluidSpecies;

        public TermActivationFlags LevelSetTerms => TermActivationFlags.V;

        public IList<string> ArgumentOrdering => NSEVariableNames.VelocityVector(D);

        public IList<string> ParameterOrdering => parameters;

        public double InnerEdgeForm(ref CommonParams inp, double[] uA, double[] uB, double[,] Grad_uA, double[,] Grad_uB, double vA, double vB, double[] Grad_vA, double[] Grad_vB) {
            double psi = inp.Parameters_IN[0];
            if(Math.Abs(psi) >= width)
                return 0.0;

            var gradPsi = new Vector(D);
            var nC = new Vector(D); // points into the solid
            for(int i = 0; i < D; i++) {
                gradPsi[i] = inp.Parameters_IN[1 + i];
                nC[i] = inp.Parameters_IN[1 + D + i];
            }
            double gradNorm = gradPsi.Abs();
            if(gradNorm <= 0.0 || nC.Abs() <= 0.0)
                return 0.0;
            nC.NormalizeInPlace();
            Vector nF = gradPsi / gradNorm; // normal of the A-B interface, from A to B

            double weight = 0.5 / width * (1.0 + Math.Cos(Math.PI * psi / width)) * (gradPsi - (gradPsi * nC) * nC).Abs();

            // pull of the A-B interface on the solid, sigma_AB times the conormal (as LaplaceBeltramiEquilibriumForm, where MaxSigma = sigma_AB / 2)
            double force = sigma_AB * SurfaceUtilities.Tangent(nF, nC)[d];
            // tangential line force of the solid surface tensions, as SolidSurfaceTensionContactLineForm (form = -F * V)
            if(sigmaDiff != 0.0)
                force -= sigmaDiff * SurfaceUtilities.Tangent(nC, nF)[d];
            // reaction of the GNBC force on the fluids (which acts at the contact line), with the angle from the local normals in the band,
            // like the two terms above (ZLS_Control.GNBCReactionOnSolid)
            if(gnbcReactionSigma != 0.0)
                force += GNBCReactionContactLineForm.Integrand(nF, nC, d, gnbcReactionSigma, gnbcCosThetaE);

            // The force is a prescribed jump of the traction across the solid surface. The fluid-solid coupling
            // (LinearIncompressibleNeoHookeanBoundaryForm) uses the average of the fluid and solid tractions, tested with
            // the jump of the test function; consistency then requires the jump to be tested with the average of the test
            // functions, as for the curvature jump there. Testing it with the solid test function vB only adds the term
            // force * (vB - vA) / 2, which the exact solution does not satisfy and only the velocity penalty balances:
            // an O(h) error (residual flow in the band, solid traction error on the scale of the width).
            return weight * force * 0.5 * (vA + vB); // vA: fluid, vB: solid (positive species)
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            // only parameter dependent, see ContactLineForm
            return new IEquationComponent[] { this };
        }
    }
}
