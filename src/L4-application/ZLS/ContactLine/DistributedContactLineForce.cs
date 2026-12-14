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
    /// Optionally, with the Navier-slip condition discretized by <see cref="Boundary.NavierSlipNitscheRobinForm"/> or with free slip, the tangential part
    /// is tested such that the band force acts on the solid (<see cref="ZLS_Control.ContactLineBandNitscheRobinCorrection"/>,
    /// see <see cref="DistributedContactLineForceForm"/>).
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
        /// <param name="robinSlipLength">
        /// if positive (and finite): slip length l of <paramref name="fluidSpecies"/> at the solid surface, for the correction of the
        /// Nitsche-Robin discretization of the Navier-slip condition (<see cref="ZLS_Control.ContactLineBandNitscheRobinCorrection"/>);
        /// +infinity: free slip, the tangential part of the band force acts on the solid only (see <see cref="DistributedContactLineForceForm"/>);
        /// 0 (default): no correction
        /// </param>
        /// <param name="fluidViscosity">viscosity of <paramref name="fluidSpecies"/>, only used with <paramref name="robinSlipLength"/></param>
        /// <param name="solidViscosity">(Kelvin-Voigt) viscosity of the solid, only used with <paramref name="robinSlipLength"/></param>
        public DistributedContactLineForce(string fluidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width,
            double gnbcReactionSigma = 0.0, double gnbcThetaE = 0.0,
            double robinSlipLength = 0.0, double fluidViscosity = 0.0, double solidViscosity = 0.0) {
            this.fluidSpecies = fluidSpecies;
            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            AddVariableNames(NSEVariableNames.VelocityVector(D));
            var form = new DistributedContactLineForceForm(fluidSpecies, "C", d, D, sigma_AB, sigmaDiff, width, gnbcReactionSigma, gnbcThetaE,
                robinSlipLength, fluidViscosity, solidViscosity);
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
    /// <remarks>
    /// Correction for the Nitsche-Robin discretization of the Navier-slip condition (only if a slip length is given,
    /// <see cref="ZLS_Control.ContactLineBandNitscheRobinCorrection"/>):
    /// <see cref="Boundary.NavierSlipNitscheRobinForm"/> penalizes the residual mu_F P [[u]] + l P {S n} of the Navier-slip condition
    /// with the average traction {S n}, which is consistent only if the tangential traction is continuous, P S_F n = P S_C n.
    /// This form adds g . {v} to the residual (g = weight * force); together with the consistency term - {sigma n} . [[v]]
    /// (<see cref="Boundary.NeoHookeanBoundaryForm"/>), the exact solution satisfies sigma_F n = {sigma n} - g/2 and sigma_C n = {sigma n} + g/2,
    /// so P {S n} = P S_F n + P g/2, and the Navier-slip residual of the exact solution is l P g/2 inside the band. As a result, in the friction
    /// limit (eta l &gt;&gt; 1) half of the tangential band force acts on the fluid instead of the solid; this does not vanish under mesh refinement
    /// (eta grows like 1/h).
    /// The correction adds the missing term of the residual, - eta/(1 + eta l) (l/2) P g . [[v]], i.e. the tangential part P g is tested with
    /// ((1 - s) v_F + (1 + s) v_C) / 2, s = eta l/(1 + eta l), with the same eta as <see cref="Boundary.NavierSlipNitscheRobinForm"/>:
    /// for l -&gt; 0 (no slip) this is the average, in the friction limit the tangential band force acts on the solid only.
    /// The normal part is not affected (the normal coupling is a penalty of the normal velocity jump).
    /// Free slip (l = +infinity): the coupling has no tangential term (<see cref="Boundary.NavierCauchyBoundary"/>), so the tangential
    /// conditions are natural, P sigma_F n = 0 and P sigma_C n = P g: the tangential part must be tested with v_C only, i.e. s = 1,
    /// which is also the limit of s = eta l/(1 + eta l); without the correction (s = 0), half of P g would act on the fluid.
    /// </remarks>
    class DistributedContactLineForceForm : ILevelSetForm, ISupportsJacobianComponent, ILevelSetEquationComponentCoefficient {

        string fluidSpecies;
        string solidSpecies;
        int d;
        int D;
        double sigma_AB;
        double sigmaDiff;
        double width;
        double gnbcReactionSigma;
        double gnbcCosThetaE;
        double robinSlipLength;
        double fluidViscosity;
        double maxViscosity;
        string[] parameters;

        /// <param name="robinSlipLength">
        /// if positive: slip length for the correction of the Nitsche-Robin discretization of the Navier-slip condition (see remarks);
        /// +infinity: free slip (s = 1); 0: no correction
        /// </param>
        /// <param name="fluidViscosity">mu_F, only used with a finite <paramref name="robinSlipLength"/></param>
        /// <param name="solidViscosity">mu_C, only used with a finite <paramref name="robinSlipLength"/></param>
        public DistributedContactLineForceForm(string fluidSpecies, string solidSpecies, int d, int D, double sigma_AB, double sigmaDiff, double width,
            double gnbcReactionSigma = 0.0, double gnbcThetaE = 0.0,
            double robinSlipLength = 0.0, double fluidViscosity = 0.0, double solidViscosity = 0.0) {
            if(!(width > 0.0))
                throw new ArgumentOutOfRangeException(nameof(width), "half-width of the contact-line band must be positive");
            if(robinSlipLength != 0.0) {
                if(!(robinSlipLength > 0.0))
                    throw new ArgumentOutOfRangeException(nameof(robinSlipLength), "slip length for the Nitsche-Robin correction must be positive (finite: Navier slip, +infinity: free slip)");
                if(!double.IsPositiveInfinity(robinSlipLength) && !(fluidViscosity > 0.0))
                    throw new ArgumentOutOfRangeException(nameof(fluidViscosity), "fluid viscosity must be positive for the Nitsche-Robin correction");
            }
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.d = d;
            this.D = D;
            this.sigma_AB = sigma_AB;
            this.sigmaDiff = sigmaDiff;
            this.width = width;
            this.gnbcReactionSigma = gnbcReactionSigma;
            this.gnbcCosThetaE = Math.Cos(gnbcThetaE);
            this.robinSlipLength = robinSlipLength;
            this.fluidViscosity = fluidViscosity;
            this.maxViscosity = Math.Max(fluidViscosity, solidViscosity); // as in NavierSlipNitscheRobinForm
            parameters = ContactLineCoordinate.Names(D)
                .Cat(NSEVariableNames.AsLevelSetVariable(VariableNames.SolidLevelSetCG, NSEVariableNames.NormalVector(D)));
        }

        MultidimensionalArray cj;

        double penalty;

        /// <summary>
        /// Same penalty as <see cref="Boundary.NavierSlipNitscheRobinForm.CoefficientUpdate"/>; there, the domain variables are velocity and
        /// displacement, which have the same degree in ZLS.
        /// </summary>
        public void CoefficientUpdate(CoefficientSet csA, CoefficientSet csB, int[] DomainDGdeg, int TestDGdeg) {
            double _p = DomainDGdeg.Max();
            int _D = csB.GrdDat.SpatialDimension;
            double penalty_deg_tri = (_p + 1) * (_p + _D) / _D; // formula for triangles/tetras
            double penalty_deg_sqr = (_p + 1.0) * (_p + 1.0); // formula for squares/cubes
            penalty = Math.Max(penalty_deg_tri, penalty_deg_sqr); // the conservative choice

            cj = csB.CellLengthScales;
        }

        /// <summary>
        /// s = eta l/(1 + eta l), eta = (mu_max/mu_F) (p+1)^2 / (2 h_C), as in <see cref="Boundary.NavierSlipNitscheRobinForm"/>;
        /// s = 1 for free slip (l = +infinity)
        /// </summary>
        double RobinFactor(int jCellIn, int jCellOut) {
            if(double.IsPositiveInfinity(robinSlipLength))
                return 1.0;
            double penaltySizeFactor_A = 1.0 / cj[jCellIn];
            double penaltySizeFactor_B = jCellOut >= 0 ? 1.0 / cj[jCellOut] : 0;
            double penaltySizeFactor = Math.Max(penaltySizeFactor_A, penaltySizeFactor_B);
            double eta = 0.5 * (maxViscosity / fluidViscosity) * penaltySizeFactor * penalty;
            double s = eta * robinSlipLength / (1.0 + eta * robinSlipLength);
            if(s.IsNaNorInf())
                throw new ArithmeticException("Inf/NaN in the Nitsche-Robin correction of the contact-line band force.");
            return s;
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
            Vector force = sigma_AB * SurfaceUtilities.Tangent(nF, nC);
            // tangential line force of the solid surface tensions, as SolidSurfaceTensionContactLineForm (form = -F * V)
            if(sigmaDiff != 0.0)
                force = force - sigmaDiff * SurfaceUtilities.Tangent(nC, nF);
            // reaction of the GNBC force on the fluids (which acts at the contact line), with the angle from the local normals in the band,
            // like the two terms above (ZLS_Control.GNBCReactionOnSolid)
            if(gnbcReactionSigma != 0.0)
                force = force + GNBCReactionContactLineForm.IntegrandVector(nF, nC, gnbcReactionSigma, gnbcCosThetaE);

            // The force is a prescribed jump of the traction across the solid surface. The fluid-solid coupling
            // (LinearIncompressibleNeoHookeanBoundaryForm) uses the average of the fluid and solid tractions, tested with
            // the jump of the test function; consistency then requires the jump to be tested with the average of the test
            // functions, as for the curvature jump there. Testing it with the solid test function vB only adds the term
            // force * (vB - vA) / 2, which the exact solution does not satisfy and only the velocity penalty balances:
            // an O(h) error (residual flow in the band, solid traction error on the scale of the width).
            double ret = force[d] * 0.5 * (vA + vB); // vA: fluid, vB: solid (positive species)

            // Nitsche-Robin discretization of the Navier-slip condition: the tangential part acts on the solid (see the remarks of the class);
            // projection with the normal of the surface quadrature, as in NavierSlipNitscheRobinForm
            if(robinSlipLength > 0.0) {
                double fn = 0.0;
                for(int i = 0; i < D; i++)
                    fn += force[i] * inp.Normal[i];
                double force_t = force[d] - fn * inp.Normal[d];
                double s = RobinFactor(inp.jCellIn, inp.jCellOut);
                ret -= 0.5 * s * force_t * (vA - vB);
            }

            return weight * ret;
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            // only parameter dependent, see ContactLineForm
            return new IEquationComponent[] { this };
        }
    }
}
