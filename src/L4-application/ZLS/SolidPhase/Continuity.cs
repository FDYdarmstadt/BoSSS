using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using BoSSS.Solution.XNSECommon;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.SolidPhase {
    /// <summary>
    /// Continuity equation (incompressibility constraint) of the solid, either
    /// - in rate form, div(u) = 0 for the solid velocity u (<see cref="SolidIncompressibility.Velocity"/>, default), or
    /// - in displacement form, div(w) = 0 for the displacement w (<see cref="SolidIncompressibility.Displacement"/>).
    ///
    /// In both cases the divergence form is the transpose of the pressure gradient in the momentum equation of the solid
    /// (<see cref="GradientForm"/>), and jumps of the pressure are penalized.
    /// </summary>
    /// <remarks>
    /// The rate form does not constrain the displacement in the steady limit: there, the displacement evolution equation
    /// reduces to u = 0, so div(u) = 0 is void, and the momentum equation alone, grad p - div(G (grad w + grad w^T)) = f,
    /// cannot determine the displacement and the pressure (every dilatation of the solid can be balanced by a pressure).
    /// The displacement form closes the steady problem.
    /// </remarks>
    class Continuity : BulkEquation {

        string spcName;

        /// <param name="incompressibility">
        /// form of the constraint; <see cref="SolidIncompressibility.Auto"/> must be resolved by the caller
        /// (<see cref="ZLS_Control.EffectiveSolidIncompressibility"/>)
        /// </param>
        /// <param name="boundaryMap">
        /// only for <see cref="SolidIncompressibility.Displacement"/>: provides the Dirichlet values of the displacement at the boundary
        /// </param>
        public Continuity(string spcName, int D, Solid material,
            SolidIncompressibility incompressibility = SolidIncompressibility.Velocity, IncompressibleMultiphaseBoundaryCondMap boundaryMap = null) {
            this.spcName = spcName;
            switch(incompressibility) {
                case SolidIncompressibility.Velocity:
                for(int i = 0; i < D; ++i) {
                    string velocity = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D)[i];
                    AddVariableNames(velocity);
                    var divergence1 = new Divergence(spcName, velocity, i);
                    AddComponent(divergence1);
                }
                AddComponent(new EdgePenaltyForm(SpeciesName, BoSSS.Solution.NSECommon.VariableNames.Pressure, -1.0 / material.Lame2 - 1.0 / material.Viscosity));
                //AddComponent(new EdgePenaltyForm(SpeciesName, BoSSS.Solution.NSECommon.VariableNames.Pressure, -1.0 / (material.Viscosity)));
                //AddComponent(new EdgePenaltyForm(SpeciesName, BoSSS.Solution.NSECommon.VariableNames.Pressure, -1000));
                break;

                case SolidIncompressibility.Displacement:
                if(!(material.Lame2 > 0.0))
                    throw new ArgumentException("The displacement form of the incompressibility constraint requires an elastic solid (Lame2 > 0).");
                string[] displacement = ZwoLevelSetSolver.VariableNames.DisplacementVector(D);
                for(int i = 0; i < D; ++i) {
                    AddVariableNames(displacement[i]);
                    AddComponent(new Divergence(spcName, displacement[i], i, 1.0, boundaryMap));
                }
                // pressure-jump penalty, scaled with the elastic modulus, which takes the role of the viscosity in the steady limit;
                // a steady state of the elastic solid must not depend on its viscosity, therefore no term 1/viscosity as in the rate form
                // (the errors are moderately sensitive to this factor, see .agent/miao/zls-steady-state/FINDINGS.md)
                AddComponent(new EdgePenaltyForm(SpeciesName, BoSSS.Solution.NSECommon.VariableNames.Pressure, -1.0 / material.Lame2));
                //AddComponent(new NonlinearContinuityForm(spcName, ZwoLevelSetSolver.VariableNames.DisplacementVector(D)));
                break;

                default:
                throw new ArgumentException($"Unsupported form of the incompressibility constraint: {incompressibility} ({SolidIncompressibility.Auto} must be resolved by the caller).");
            }
        }

        public override string SpeciesName => spcName;

        public override double MassScale => 0.0;

        public override string CodomainName => BoSSS.Solution.NSECommon.EquationNames.ContinuityEquation;
    }

    /// <summary>
    /// Contribution of component <see cref="d"/> of a vector field to its (negative) divergence, in the weak form which is the transpose of <see cref="GradientForm"/>:
    /// volume term - d/dx_d(u_d) q, inner edges [[u_d]] n_d {q}, boundary edges (u_d - u_d^D) n_d q,
    /// where u^D is the Dirichlet value at the boundary (zero, if no boundary map is provided).
    /// </summary>
    class Divergence : IEdgeForm, IVolumeForm, ISpeciesFilter, ISupportsJacobianComponent {

        string speciesName;
        string[] variables;
        int d;
        double scale;
        IncompressibleMultiphaseBoundaryCondMap boundaryMap;

        /// <param name="boundaryMap">
        /// if not null, the boundary values of <paramref name="variableName"/> are taken from it; otherwise they are zero
        /// </param>
        public Divergence(string speciesName, string variableName, int d, double scale = 1.0, IncompressibleMultiphaseBoundaryCondMap boundaryMap = null) {
            this.speciesName = speciesName;
            this.variables = new string[] { variableName };
            this.d = d;
            this.scale = scale;
            this.boundaryMap = boundaryMap;
        }

        public TermActivationFlags BoundaryEdgeTerms {
            get { return TermActivationFlags.UxV | TermActivationFlags.V; }
        }

        public TermActivationFlags InnerEdgeTerms {
            get { return TermActivationFlags.UxV | TermActivationFlags.V; }
        }

        public IList<string> ArgumentOrdering => variables;

        public IList<string> ParameterOrdering => null;

        public TermActivationFlags VolTerms {
            get { return TermActivationFlags.GradUxV; }
        }

        public string ValidSpecies => speciesName;

        public double BoundaryEdgeForm(ref CommonParamsBnd inp, double[] _uA, double[,] _Grad_uA, double _vA, double[] _Grad_vA) {
            double dirichlet = boundaryMap != null ? boundaryMap.bndFunction[variables[0]][inp.EdgeTag](inp.X, inp.time) : 0.0;
            double flux = (_uA[0] - dirichlet) * inp.Normal[d];
            return scale * flux * _vA;
            //return 0.0;
        }

        public double InnerEdgeForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT, double[] _Grad_vIN, double[] _Grad_vOUT) {
            double flux = (_uIN[0] - _uOUT[0]) * inp.Normal[d];
            flux *=  0.5 * (_vIN + _vOUT);

            //double flux = 0.5 * (_uIN[0] + _uOUT[0]) * inp.Normal[d];
            //flux *= (_vIN - _vOUT);
            return scale * flux;

        }

        public double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double V, double[] GradV) {
            double flux = GradU[0,d] * V;
            return - scale * flux;
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            return new IEquationComponent[] { this };
        }
    }
}
