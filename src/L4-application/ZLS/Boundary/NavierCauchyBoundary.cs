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

        /// <param name="sigmaSolid">
        /// surface tension of the interface between <paramref name="fluidSpecies"/> and <paramref name="solidSpecies"/>;
        /// if non-zero, the traction jump sigma * curvature * n is added (requires the curvature parameter of <see cref="VariableNames.SolidLevelSetCG"/>)
        /// </param>
        /// <param name="navierSlipFormulation">
        /// discretization of the Navier-slip condition, only relevant for 0 &lt; <paramref name="sliplength"/> &lt; infinity
        /// </param>
        public NavierCauchyBoundary(string fluidSpecies, string solidSpecies, int d, int D,
            Solid material, double rho_fluid, double viscosity, double sliplength, double sigmaSolid = 0.0,
            NavierSlipFormulation navierSlipFormulation = NavierSlipFormulation.ResidualPenalty) {

            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;

            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.Pressure);
            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D));
            AddVariableNames(ZwoLevelSetSolver.VariableNames.DisplacementVector(D));
            if(sigmaSolid != 0.0)
                AddParameter(BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(ZwoLevelSetSolver.VariableNames.SolidLevelSetCG, BoSSS.Solution.NSECommon.VariableNames.Curvature));

            //Stress equality
            //AddComponent(new NeoHookeanNeumannForm(fluidSpecies, solidSpecies, d, 1, viscosity, material.Viscosity, material.Lame2));
            //AddComponent(new NonLinearNeoHookeanNeumannForm(fluidSpecies, solidSpecies, d, 1, viscosity, material.Viscosity, material.Lame2));
            AddComponent(new NeoHookeanBoundaryForm(fluidSpecies, solidSpecies, d, D, 1, viscosity, material.Viscosity, material.Lame2, sigmaSolid));

            //Transport therms 
            AddComponent(new NonLinearSolidConvectionForm(
                BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D), BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D),
                material.Density, rho_fluid, d, 1, fluidSpecies, solidSpecies));

            //Penalty coupling
            double maxViscosity = Math.Max(viscosity, material.Viscosity);
            if(sliplength == 0.0) {
                Console.Write("using no slip. ");
                //AddComponent(new NoSlipVelocityPenaltyForm(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, maxViscosity));
                AddComponent(new NoSlipVelocityPenaltyFormTangential(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
                AddComponent(new NoSlipVelocityPenaltyFormNormal(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
            } else if(double.IsInfinity(sliplength)) {
                Console.Write("using slip. Not implemented yet!!!");
                AddComponent(new SlipVelocityPenaltyForm(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, maxViscosity));
                //AddComponent(new NoSlipVelocityPenaltyFormTangential(fluidSpecies, solidSpecies, d, D, 1, maxViscosity, material.Lame2, sliplength));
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
