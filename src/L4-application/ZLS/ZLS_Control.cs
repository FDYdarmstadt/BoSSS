using BoSSS.Application.XNSE_Solver;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using Newtonsoft.Json;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.Serialization;
using System.Text;
using System.Threading.Tasks;
using ZwoLevelSetSolver.SolidPhase;


namespace ZwoLevelSetSolver {
    public class ZLS_Control : XNSE_Control {
        [DataMember]
        public Solid Material = new AllOne();

        [DataMember]
        public int Degree { get; private set; }

        /// <summary>
        /// If true, the static contact angle for the GNBC on the immersed boundary is computed from
        /// <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma"/> (A-B), <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_AC"/>
        /// and <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_BC"/> (see <see cref="ContactLine.ContactAngleFromSurfaceTensions"/>)
        /// instead of taken from <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.theta_e"/>; default false.
        /// </summary>
        [DataMember]
        public bool UseSurfaceTensionsForContactAngle = false;

        /// <summary>
        /// If true, the fluid-solid surface tensions <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_AC"/> (A-C)
        /// and <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_BC"/> (B-C) act on the solid surface (level set 1)
        /// as a jump sigma * curvature * n of the traction; default false, i.e. they only enter the contact angle
        /// (see <see cref="UseSurfaceTensionsForContactAngle"/>).
        /// </summary>
        [DataMember]
        public bool UseSolidSurfaceTension = false;

        /// <summary>
        /// Only with <see cref="UseSolidSurfaceTension"/>: if true (default), the tangential line force
        /// (Sigma_BC - Sigma_AC) * t_s of the solid surface tensions acts on the solid at the contact line
        /// (see <see cref="ContactLine.SolidSurfaceTensionContactLineForm"/>); false only for comparison.
        /// </summary>
        [DataMember]
        public bool UseSolidSurfaceTensionLineForce = true;


        public ZLS_Control() : base() {
            NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            UseImmersedBoundary = true;
            Option_LevelSetEvolution = BoSSS.Solution.LevelSetTools.LevelSetEvolution.StokesExtension;
            Option_LevelSetEvolution2 = BoSSS.Solution.LevelSetTools.LevelSetEvolution.StokesExtension;
            AdvancedDiscretizationOptions.ViscosityMode = BoSSS.Solution.XNSECommon.ViscosityMode.FullySymmetric;
            AdvancedDiscretizationOptions.PenaltySafety = 1;
            base.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.useBcMap;
            base.CutCellQuadratureType = BoSSS.Foundation.XDG.CutCellQuadratureMethod.Saye;
        }

        public override Type GetSolverType() {
            return typeof(ZLS);
        }

        public ZLS_Control(int p) : this() {
            
            Degree = p;
            SetDGdegree(p);

            FieldOptions.Add(VariableNames.DisplacementX, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

            FieldOptions.Add(VariableNames.DisplacementY, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

            FieldOptions.Add(VariableNames.DisplacementZ, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

        }

    }


}
