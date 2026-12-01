using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using ZwoLevelSetSolver.ContactLine;
using ZwoLevelSetSolver.SolidPhase;

namespace ZwoLevelSetSolver.Boundary {
    class NavierCauchyBoundary : SurfaceEquation {

        string fluidSpecies;
        string solidSpecies;
        string codomainName;

        /// <param name="sliplength">
        /// slip length l = mu / betaS of <paramref name="fluidSpecies"/> at the solid surface:
        /// - 0: no slip (betaS = infinity, the default of <see cref="ZLS_Control"/>);
        /// - 0 &lt; l &lt; infinity: Navier slip, see <paramref name="navierSlipFormulation"/>;
        /// - +infinity: free slip (betaS = 0):
        ///   only the normal velocity is coupled (normal part of the consistency term, <see cref="NeoHookeanBoundaryForm"/> with normalTractionOnly,
        ///   and the normal penalty); no tangential interface term, i.e. zero tangential traction on both sides as natural condition
        ///   (on curved interfaces, this is the physical condition P (grad u + grad u^T) n = 0 only with <see cref="BoSSS.Solution.XNSECommon.ViscosityMode.FullySymmetric"/>).
        ///   This is the limit l -&gt; infinity of the Navier-slip coupling with <see cref="NavierSlipFormulation.NitscheRobin"/>.
        /// NaN, negative values or -infinity are rejected.
        /// </param>
        /// <param name="sigmaSolid">
        /// surface tension of the interface between <paramref name="fluidSpecies"/> and <paramref name="solidSpecies"/>;
        /// if non-zero, the traction jump sigma * curvature * n is added (requires the curvature parameter of <see cref="VariableNames.SolidLevelSetCG"/>)
        /// </param>
        /// <param name="navierSlipFormulation">
        /// discretization of the Navier-slip condition, only relevant for 0 &lt; <paramref name="sliplength"/> &lt; infinity
        /// </param>
        public NavierCauchyBoundary(string fluidSpecies, string solidSpecies, int d, int D,
            Solid material, double rho_fluid, double viscosity, double sliplength, double sigmaSolid = 0.0,
            NavierSlipFormulation navierSlipFormulation = NavierSlipFormulation.NitscheRobin) {

            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;

            bool noSlip = sliplength == 0.0;
            bool freeSlip = double.IsPositiveInfinity(sliplength);
            bool navierSlip = sliplength > 0.0 && !freeSlip;
            if(!(noSlip || freeSlip || navierSlip))
                throw new ArgumentOutOfRangeException(nameof(sliplength),
                    $"Slip length of species {fluidSpecies} at the solid surface is {sliplength}, which is not allowed: it is mu/betaS and must be 0 (no slip, betaS = infinity), "
                    + "positive (Navier slip) or +infinity (free slip, betaS = 0); check viscosity and betaS of this species.");

            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.Pressure);
            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D));
            AddVariableNames(ZwoLevelSetSolver.VariableNames.DisplacementVector(D));
            if(sigmaSolid != 0.0)
                AddParameter(BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(ZwoLevelSetSolver.VariableNames.SolidLevelSetCG, BoSSS.Solution.NSECommon.VariableNames.Curvature));

            //Stress equality
            //AddComponent(new NeoHookeanNeumannForm(fluidSpecies, solidSpecies, d, 1, viscosity, material.Viscosity, material.Lame2));
            //AddComponent(new NonLinearNeoHookeanNeumannForm(fluidSpecies, solidSpecies, d, 1, viscosity, material.Viscosity, material.Lame2));
            // free slip: normal component only
            AddComponent(new NeoHookeanBoundaryForm(fluidSpecies, solidSpecies, d, D, 1, viscosity, material.Viscosity, material.Lame2, sigmaSolid, normalTractionOnly: freeSlip));

            //Transport therms 
            AddComponent(new NonLinearSolidConvectionForm(
                BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D), BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D),
                material.Density, rho_fluid, d, 1, fluidSpecies, solidSpecies));

            //Penalty coupling
            double maxViscosity = Math.Max(viscosity, material.Viscosity);
            if(noSlip) {
                Console.Write("using no slip. ");
                //AddComponent(new NoSlipVelocityPenaltyForm(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, maxViscosity));
                AddComponent(new NoSlipVelocityPenaltyFormTangential(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
                AddComponent(new NoSlipVelocityPenaltyFormNormal(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
            } else if(freeSlip) {
                // only the normal velocity is coupled; independent of navierSlipFormulation
                Console.Write("using free slip. ");
                AddComponent(new NoSlipVelocityPenaltyFormNormal(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
            } else {
                switch(navierSlipFormulation) {
                    case NavierSlipFormulation.ResidualPenalty:
                    Console.Write("using navier slip. ");
                    AddComponent(new NavierSlipVelocityPenaltyForm(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
                    break;

                    case NavierSlipFormulation.NitscheRobin:
                    Console.Write("using navier slip (Nitsche-Robin). ");
                    AddComponent(new NavierSlipNitscheRobinForm(fluidSpecies, solidSpecies, d, D, 1, viscosity, material.Viscosity, material.Lame2, sliplength));
                    break;

                    default:
                    throw new NotImplementedException();
                }
                AddComponent(new NoSlipVelocityPenaltyFormNormal(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
            }
        }

        public override string FirstSpeciesName => fluidSpecies;

        public override string SecondSpeciesName => solidSpecies;

        public override string CodomainName => codomainName;
    }
}
