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
        /// <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma"/> (A-B), <see cref="SurfaceTension_AC"/> and <see cref="SurfaceTension_BC"/>
        /// (see <see cref="ContactLine.ContactAngleFromSurfaceTensions"/>) instead of taken from <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.theta_e"/>;
        /// default false.
        /// </summary>
        [DataMember]
        public bool UseSurfaceTensionsForContactAngle = false;

        /// <summary>
        /// Surface tension between fluid A and the solid, only used if <see cref="UseSurfaceTensionsForContactAngle"/> is set.
        /// </summary>
        [DataMember]
        public double SurfaceTension_AC = 0.0;

        /// <summary>
        /// Surface tension between fluid B and the solid, only used if <see cref="UseSurfaceTensionsForContactAngle"/> is set.
        /// </summary>
        [DataMember]
        public double SurfaceTension_BC = 0.0;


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
