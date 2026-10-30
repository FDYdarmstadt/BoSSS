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
    ///    \int_{\Gamma_C} \delta_\varepsilon(\psi)\, |\mathbf P_C \nabla\psi|\, \mathbf F \cdot \mathbf v_C \, dS, \qquad
    ///    \delta_\varepsilon(\psi) = \frac{1}{2\varepsilon}\Big(1 + \cos\frac{\pi\psi}{\varepsilon}\Big) \text{ for } |\psi| < \varepsilon ,
    /// \f]
    /// with the coordinate \f$ \psi \f$ from <see cref="ContactLineCoordinate"/> and
    /// \f$ \mathbf F = \sigma_{AB} \boldsymbol\mu + (\sigma_{BC} - \sigma_{AC}) \mathbf t_s \f$ evaluated with the local normals
    /// (same expressions as <see cref="LaplaceBeltramiEquilibriumForm"/> on C and <see cref="SolidSurfaceTensionContactLineForm"/>).
    /// The weight integrates to one across the band, so the total force per unit length of contact line is unchanged.
    /// One instance per fluid-solid pair (A-C and B-C), since the band crosses the contact line.
    /// </summary>
    class DistributedContactLineForce : SurfaceEquation {

        string fluidSpecies;
        string codomainName;

        /// <param name="sigma_AB">fluid-fluid surface tension (pull of the A-B interface)</param>
        /// <param name="sigmaDiff">\f$ \sigma_{BC} - \sigma_{AC} \f$ for the tangential solid line force; 0 to switch it off</param>
        /// <param name="width">half-width \f$ \varepsilon \f$ of the band</param>
        public DistributedContactLineForce(string fluidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width) {
            this.fluidSpecies = fluidSpecies;
            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            AddVariableNames(NSEVariableNames.VelocityVector(D));
            var form = new DistributedContactLineForceForm(fluidSpecies, "C", d, D, sigma_AB, sigmaDiff, width);
            AddParameter(form.ParameterOrdering.ToArray());
            AddComponent(form);
        }

        public override string FirstSpeciesName => fluidSpecies;

        public override string SecondSpeciesName => "C";

        public override string CodomainName => codomainName;
    }

    /// <summary>
    /// Integrand of <see cref="DistributedContactLineForce"/>, on the solid surface (level set 1), acting on the solid test function only.
    /// </summary>
    class DistributedContactLineForceForm : ILevelSetForm, ISupportsJacobianComponent {

        string fluidSpecies;
        string solidSpecies;
        int d;
        int D;
        double sigma_AB;
        double sigmaDiff;
        double width;
        string[] parameters;

        public DistributedContactLineForceForm(string fluidSpecies, string solidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width) {
            if(!(width > 0.0))
                throw new ArgumentOutOfRangeException(nameof(width), "half-width of the contact-line band must be positive");
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.d = d;
            this.D = D;
            this.sigma_AB = sigma_AB;
            this.sigmaDiff = sigmaDiff;
            this.width = width;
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

            // pull of the A-B interface on the solid, as LaplaceBeltramiEquilibriumForm on C (scale 2 times MaxSigma = sigma / 2)
            double force = sigma_AB * SurfaceUtilities.Tangent(nF, nC)[d];
            // tangential line force of the solid surface tensions, as SolidSurfaceTensionContactLineForm (form = -F * V)
            if(sigmaDiff != 0.0)
                force -= sigmaDiff * SurfaceUtilities.Tangent(nC, nF)[d];

            return weight * force * vB; // vB: test function of the positive species, i.e. the solid
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            // only parameter dependent, see ContactLineForm
            return new IEquationComponent[] { this };
        }
    }
}
