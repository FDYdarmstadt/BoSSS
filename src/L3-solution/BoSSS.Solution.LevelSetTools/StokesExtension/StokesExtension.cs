using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Aggregation;
using BoSSS.Foundation.Quadrature;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using BoSSS.Solution.NSECommon;
using ilPSP;
using ilPSP.LinSolvers;
using ilPSP.Tracing;
using ilPSP.Utils;
using MPI.Wrappers;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace BoSSS.Solution.LevelSetTools.StokesExtension {
    
    
    /// <summary>
    /// Level-set evolution using a div-free velocity extension computed from Stokes equation.
    /// Due to the div-free velocity extension, the level-set evolution can be implemented as scalar convection,
    /// which has proven to be very stable in DG.
    /// </summary>
    public class StokesExtension {

        /// <summary>
        /// ctor
        /// </summary>
        public StokesExtension(int D, IncompressibleBoundaryCondMap map, int cutCellQuadOrder, double AgglomerationThrshold, bool fullStokes, StokesExtentionBoundaryOption useBCMap = StokesExtentionBoundaryOption.FreeSlipAtWall) {
            this.D = D;
            this.map = map;
            this.m_CutCellQuadOrder = cutCellQuadOrder;
            this.AgglomerationThreshold = AgglomerationThrshold;
            this.fullStokes = fullStokes;
            this.m_useBCMap = useBCMap; // if false, Neumann boundary conditions are applied everywhere. If true, the boundary conditions from map are applied.
        }

        int D;
        int m_CutCellQuadOrder;
        IncompressibleBoundaryCondMap map;
        double AgglomerationThreshold;
        bool fullStokes;
        StokesExtentionBoundaryOption m_useBCMap;

        const double penalty_safety = 4.0;

        /// <summary>
        /// Options controlling <see cref="SolveExtension"/> (solver dispatch, warm-starting,
        /// preconditioning, pseudo-transient continuation); the single source of truth for their defaults.
        /// </summary>
        public StokesExtensionControl Config = new StokesExtensionControl();

        /// <summary>
        /// Bulk of the artificial Stokes extension equation;
        /// 
        /// Note that it would also be possible to integrate this operator with <see cref="GetInterfaceOperator(int)"/>:
        /// We could simply use an <see cref="XDifferentialOperatorMk2"/> **on single phase fields** for the bulk matrix assembly;
        /// Then, in any cut background cell, the contribution of all cut cells would be summed up (because
        /// the single-phase field has only a single set of DOFs), in sum mimicking a standard cell integration.
        /// Obviously, this is overkill/unnecessary expense.
        /// It could be resolved by tinkering with the quadrature scheme providers 
        /// (<see cref="XDifferentialOperatorMk2.VolumeQuadraturSchemeProvider"/> and <see cref="XDifferentialOperatorMk2.EdgeQuadraturSchemeProvider"/>).
        /// However, since the X-Navier-Stokes terms are implemented in the XNSECommon-package, 
        /// **we cannot use them here anyway, because we would run into circular reference**.
        /// </summary>
        DifferentialOperator GetBulkOperator() {
            var DomVar = VariableNames.VelocityVector(D);
            var CoDomVar = EquationNames.MomentumEquations(D);
            if (fullStokes) {
                DomVar = DomVar.Cat(VariableNames.Pressure);
                CoDomVar = CoDomVar.Cat(EquationNames.ContinuityEquation);
            }
            DifferentialOperator Op = new DifferentialOperator(DomVar, CoDomVar, QuadOrderFunc.Linear() );
            //Op.QuadOrderFunction = QuadOrderFunc.Linear();

            {
                // Momentum, Viscous:
                for(int d = 0; d < D; d++) {
                    var visc = new ExtensionSIP(penalty_safety, d, D, map, ViscosityOption.ConstantViscosity, constantViscosityValue: Config.Viscosity, useBCMap: m_useBCMap);
                    Op.EquationComponents[EquationNames.MomentumEquationComponent(d)].Add(visc);
                }

                if (fullStokes) {
                    // Momentum, Pressure gradient:
                    for (int d = 0; d < D; d++) {
                        var PresDeriv = new ExtensionPressureGradient(d, map, useBCMap: m_useBCMap);
                        Op.EquationComponents[EquationNames.MomentumEquationComponent(d)].Add(PresDeriv);
                    }

                    // Continuity:
                    for (int d = 0; d < D; d++) {
                        var divVol = new Divergence_DerivativeSource(d, D);
                        var divEdg = new ExtensionDivergenceFlux(d, map, useBCMap: m_useBCMap);
                        Op.EquationComponents[EquationNames.ContinuityEquation].Add(divVol);
                        Op.EquationComponents[EquationNames.ContinuityEquation].Add(divEdg);
                    }
                }
            }


            Op.OperatorCoefficientsProvider = BulkOperatorCoefficientsProvider;

            Op.TemporalOperator = null;
            Op.IsLinear = true;
            Op.Commit();
            return Op;
        }

        CoefficientSet BulkOperatorCoefficientsProvider(Foundation.Grid.IGridData g, double time) {

            var r = new CoefficientSet() {
                GrdDat = g
            };

            if(g is Foundation.Grid.Classic.GridData cgdat) {
                r.CellLengthScales = LatestLengthScales;
                r.EdgeLengthScales = null;
            } else {
                Console.Error.WriteLine("Rem: still missing cell length scales for grid type " + g.GetType().FullName);
            }

            MultidimensionalArray SlipLengths = MultidimensionalArray.Create(g.iGeomCells.NoOfLocalUpdatedCells);
            SlipLengths.AccConstant(-1.0); // freeslip on all slipboundaries
            r.UserDefinedValues["SlipLengths"] = SlipLengths;

            //foreach(var kv in UserDefinedValues) {
            //    r.UserDefinedValues[kv.Key] = kv.Value;
            //}


            r.HomotopyValue = 1.0;

            return r;
        }

        /// <summary>
        /// Interface part of the Stokes extension; 
        /// this provides the coupling of the artificial Stokes equation for the extension
        /// to the physical equation, <see cref="InteriorVelocityBoundary"/>.
        /// </summary>
        XDifferentialOperatorMk2 GetInterfaceOperator(int levelSetIndex, LevelSetTracker LsTrk, DGField[] InterfaceVelocity) {
            var BulkOp = GetBulkOperator();

            IEnumerable<string> requiredSpecies = LsTrk.GetSpeciesSeparatedByLevSet(levelSetIndex);
            var Op = new XDifferentialOperatorMk2(
                BulkOp.DomainVar, 
                VariableNames.AsLevelSetVariable("Interface", VariableNames.VelocityVector(D)),
                BulkOp.CodomainVar,
                (int[] a, int[] b, int[] c) => m_CutCellQuadOrder,
                requiredSpecies);

            //var cc = LsTrk.Regions.GetCutCellMask();
            //Console.WriteLine("Stokes Extension No of cut cells " + cc.NoOfItemsLocally.MPISum());
            //Console.WriteLine(InterfaceVelocity.Select(vel => vel.L2Norm(cc)).ToConcatString("[", ",", "]"));
            //Console.WriteLine(InterfaceVelocity.Select(vel => vel.L2Norm()).ToConcatString("[", ",", "]"));
            
            for(int d = 0; d < D; d++) {
                foreach ((string, string) speciesPair in LsTrk.GetSpeciesPairsSeparatedByLevSet(levelSetIndex)) {
                    string negativeSpecies = speciesPair.Item1;
                    string positiveSpecies = speciesPair.Item2;
                    Op.EquationComponents[EquationNames.MomentumEquationComponent(d)].Add(
                        new InteriorVelocityBoundary(positiveSpecies, negativeSpecies, levelSetIndex, d, D, InterfaceVelocity[d])
                        );
                }
            }

            Op.AgglomerationThreshold = 0.0;
            Op.TemporalOperator = null;
            Op.IsLinear = true;
            Op.FreeMeanValue[Op.DomainVar.Last()] = false;
            Op.Commit();

            return Op;
        }

        (BlockMsrMatrix OpMtx, double[] RHS) ComputeMatrix(int levelSetIndex, LevelSetTracker lsTrk, UnsetteledCoordinateMapping mapping, DGField[] Velocity) {
            BlockMsrMatrix opmtx = new BlockMsrMatrix(mapping, mapping);
            double[] RHS = new double[mapping.LocalLength];

            {
                var BulkOp = GetBulkOperator();
                BulkOp.GetMatrixBuilder(mapping, null, mapping).ComputeMatrix(opmtx, RHS);
            }

            {
                var IntfOp = GetInterfaceOperator(levelSetIndex, lsTrk, Velocity);
                var builder = IntfOp.GetMatrixBuilder(lsTrk, mapping, Velocity, mapping);

                foreach(var s in m_LatestAgglom.SpeciesList)
                    builder.CellLengthScales[s] = m_LatestAgglom.CellLengthScales[s];

               
                builder.ComputeMatrix(opmtx, RHS);
            }

    
            RHS.ScaleV(-1.0); // change from affine (lhs) to RHS
            return (opmtx, RHS);
        }

        MultiphaseCellAgglomerator m_LatestAgglom;


        MultidimensionalArray m_LatestLengthScales;

        /// <summary>
        /// Cell Length scales 
        /// </summary>
        /// <remarks>
        /// The Stokes-Extension is some kind of hybrid DG-XDG method:
        /// the main bulk equation is certainly DG but the source/coupling term -- which is enforced by penalties (!) -- is
        /// defined on cut cells, resp. cut cell boundaries.
        /// Therefore, we chose the length scales pessimistic (minimum over cut cells) and hope for the best.
        /// </remarks>
        MultidimensionalArray LatestLengthScales {
            get {
                if(m_LatestLengthScales == null) {
                    var cgdat = m_LatestAgglom.Tracker.GridDat;

                    MultidimensionalArray[] allLenghtScales = new[] { cgdat.Cells.CellLengthScale };
                    foreach(var s in m_LatestAgglom.SpeciesList) {
                        m_LatestAgglom.CellLengthScales[s].AddToArray(ref allLenghtScales);
                    }

                    MultidimensionalArray lenScale = allLenghtScales[0].CloneAs();
                    int JE = lenScale.GetLength(0);
                    for(int k = 1; k < allLenghtScales.Length; k++) {
                        var len_k = allLenghtScales[k];

                        for(int j = 0; j < JE; j++) {
                            double len_kj = len_k[j];
                            if(!len_kj.IsNaNorInf()) {
                                lenScale[j] = Math.Min(lenScale[j], len_kj);
                            }
                        }
                    }

                    m_LatestLengthScales = lenScale;
                    m_LatestLengthScales.CheckForNanOrInf();
                }
                return m_LatestLengthScales;
            }
        }

        static int timestepNo = 0;
        /// <summary>
        /// actually computing the extension velocity
        /// </summary>
        /// <param name="lsTrk"></param>
        /// <param name="VelocityAtInterface">
        /// input: must contain the velocity field to extend, only relevant in cut cells.
        /// </param>
        /// <param name="ExtensionVelocity">
        /// output
        /// </param>
        public void SolveExtension(int levelSetIndex, LevelSetTracker lsTrk, DGField[] VelocityAtInterface, SinglePhaseField[] ExtensionVelocity) {
            using(FuncTrace tr = new FuncTrace()) {
                tr.InfoToConsole = false;
                var gDat = lsTrk.GridDat;
                int deg = ExtensionVelocity[0].Basis.Degree;

                double[] InputVelL2 = VelocityAtInterface.Select(vel => vel.L2Norm()).ToArray();


                m_LatestAgglom = lsTrk.GetAgglomerator(lsTrk.SpeciesIdS.ToArray(), this.m_CutCellQuadOrder, this.AgglomerationThreshold);

                int J = gDat.iLogicalCells.NoOfLocalUpdatedCells;
                var Gradients = lsTrk.DataHistories[0].Current.GetLevelSetGradients(gDat.Grid.RefElements[0].Center, 0, J);
                var yValues = Gradients.ExtractSubArrayShallow(-1, -1, 1);

                DGField[] DummySolFields = ExtensionVelocity;
                if (fullStokes) {
                    SinglePhaseField dummyPressure = new SinglePhaseField(new Basis(gDat, deg - 1), "DummyPressure");
                    DummySolFields = DummySolFields.Cat(dummyPressure);
                }
                CoordinateVector ExtenstionSolVec = new CoordinateVector(DummySolFields);

                (BlockMsrMatrix OpMtx, double[] RHS) = ComputeMatrix(levelSetIndex, lsTrk, ExtenstionSolVec.Mapping, VelocityAtInterface);

                // Level-set-restricted (surface) quadrature for the interface-velocity-mismatch diagnostic
                var ifaceSchemeHelper = lsTrk.GetXDGSpaceMetrics(lsTrk.SpeciesIdS.ToArray(), this.m_CutCellQuadOrder, 1).XQuadSchemeHelper;
                var ifaceQuadRule = ifaceSchemeHelper.GetLevelSetQuadScheme(levelSetIndex, lsTrk.Regions.GetCutCellMask4LevSet(levelSetIndex))
                    .Compile(gDat, this.m_CutCellQuadOrder);

                // Diagnostic: L2 norm of the interface velocity mismatch (normal component only)
                double InterfaceVelocityMismatchNorm() {
                    double acc = 0.0;
                    CellQuadrature.GetQuadrature(new int[] { 1 }, gDat, ifaceQuadRule,
                        delegate (int i0, int Length, QuadRule QR, MultidimensionalArray EvalResult) {
                            NodeSet nodes = QR.Nodes;
                            int N = nodes.NoOfNodes;
                            var normals = lsTrk.DataHistories[levelSetIndex].Current.GetLevelSetNormals(nodes, i0, Length);

                            var diff = MultidimensionalArray.Create(Length, N, D);
                            var ifaceVal = MultidimensionalArray.Create(Length, N);
                            for(int d = 0; d < D; d++) {
                                var extSlice = diff.ExtractSubArrayShallow(-1, -1, d);
                                ExtensionVelocity[d].Evaluate(i0, Length, nodes, extSlice);
                                VelocityAtInterface[d].Evaluate(i0, Length, nodes, ifaceVal);
                                extSlice.Acc(-1.0, ifaceVal);
                            }

                            var dot = MultidimensionalArray.Create(Length, N);
                            dot.Multiply(1.0, diff, normals, 0.0, "jn", "jnd", "jnd");
                            EvalResult.ExtractSubArrayShallow(-1, -1, 0).Multiply(1.0, dot, dot, 0.0, "jn", "jn", "jn");
                        },
                        delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                            for(int j = 0; j < Length; j++)
                                acc += ResultsOfIntegration[j, 0];
                        }
                    ).Execute();
                    return Math.Sqrt(acc.MPISum());
                }

                //var RHSdg = new CoordinateVector(DummySolFields.Select(dd => dd.CloneAs()));
                //RHSdg.SetV(RHS, 1.0);
                //double[] RHSL2norm = RHSdg.Fields.Select(f => f.L2Norm()).ToArray();

                if (this.Config.UseSchurBlockPrec && !this.fullStokes)
                    throw new InvalidOperationException($"{nameof(StokesExtensionControl.UseSchurBlockPrec)} requires {nameof(fullStokes)} (no pressure to combine with otherwise).");

                var AggGrid = CoarseningAlgorithms.CreateSequence(ExtenstionSolVec.Mapping.GridDat, -1);
                var AggBasis = AggregationGridBasis.CreateSequence(AggGrid, ExtenstionSolVec.Mapping.BasisS);
                var configsLevel = new List<BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig>();
                if (this.Config.DisableLocalPreconditioning) {
                    // no local preconditioning transform at all -- handing the solver the raw OpMtx unmodified.
                    for (int i = 0; i < ExtenstionSolVec.Mapping.Fields.Count; i++) {
                        configsLevel.Add(new BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig() {
                            mode = BoSSS.Solution.AdvancedSolvers.MultigridOperator.Mode.Eye,
                            VarIndex = new int[] { i },
                            DegreeS = new int[] { ExtenstionSolVec.Mapping.Fields[i].Basis.Degree }
                        });
                    }
                } else if (this.fullStokes && this.Config.UseSchurBlockPrec) {
                    // single combined block for velocity + pressure
                    configsLevel.Add(new BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig() {
                        mode = BoSSS.Solution.AdvancedSolvers.MultigridOperator.Mode.SchurComplement,
                        VarIndex = Enumerable.Range(0, ExtenstionSolVec.Mapping.Fields.Count).ToArray(),
                        DegreeS = ExtenstionSolVec.Mapping.Fields.Select(f => f.Basis.Degree).ToArray()
                    });
                } else if (this.fullStokes) {
                    for (int i = 0; i < ExtenstionSolVec.Mapping.Fields.Count; i++) {
                        bool isPressure = i == ExtenstionSolVec.Mapping.Fields.Count - 1;
                        configsLevel.Add(new BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig() {
                            mode = isPressure
                                ? BoSSS.Solution.AdvancedSolvers.MultigridOperator.Mode.IdMass_DropIndefinite
                                : BoSSS.Solution.AdvancedSolvers.MultigridOperator.Mode.SymPart_DiagBlockEquilib_DropIndefinite,
                            VarIndex = new int[] { i },
                            DegreeS = new int[] { ExtenstionSolVec.Mapping.Fields[i].Basis.Degree }
                        });
                    }
                } else {
                    for (int i = 0; i < ExtenstionSolVec.Mapping.Fields.Count; i++) {
                        configsLevel.Add(new BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig() {
                            mode = BoSSS.Solution.AdvancedSolvers.MultigridOperator.Mode.SymPart_DiagBlockEquilib_DropIndefinite,
                            VarIndex = new int[] { i },
                            DegreeS = new int[] { ExtenstionSolVec.Mapping.Fields[i].Basis.Degree }
                        });
                    }
                }
                var MultigridOperatorConfig = new BoSSS.Solution.AdvancedSolvers.MultigridOperator.ChangeOfBasisConfig[1][] { configsLevel.ToArray() };

                var bkup_RHS = RHS.CloneAs();
                Exception e;
                try {
                    void SolveOnce(MultigridOperator mgOp_, double[] Pre_Sol_, double[] Pre_RHS_) {
                        if(Config.LinearSolver != null) {
                            var customSolver = Config.LinearSolver.CreateInstance(mgOp_);
                            customSolver.Solve(Pre_Sol_, Pre_RHS_);
                            customSolver.Dispose();
                        } else {
                            mgOp_.OperatorMatrix.Solve_Direct(Pre_Sol_, Pre_RHS_);
                        }
                    }

                    if(Config.UsePseudoTimestepping) {
                        // Repeatedly solve (OpMtx + I/dtau)*u = RHS + u/dtau for a growing dtau (switched-evolution-relaxation), 
                        // until the true residual RHS - OpMtx*u is small, or MaxPseudoTimeSteps is reached.
                        tr.Info("StokesExtension.SolveExtension trying with pseudo-timestepping");
                        double dtau = Config.PseudoDtau0 ?? 1.0;
                        double[] u = Config.WarmStart ? ExtenstionSolVec.ToArray() : new double[ExtenstionSolVec.Mapping.LocalLength];
                        double resNorm_prev = RHS.MPI_L2Norm();

                        for(int k = 0; k < Config.MaxPseudoTimeSteps; k++) {
                            var stw_k = Stopwatch.StartNew();
                            var OpMtx_k = OpMtx.CloneAs();
                            OpMtx_k.AccEyeSp(1.0 / dtau);

                            var RHS_k = RHS.CloneAs();
                            RHS_k.AccV(1.0 / dtau, u);

                            var mgOp_k = new MultigridOperator(AggBasis, ExtenstionSolVec.Mapping, OpMtx_k, null, MultigridOperatorConfig, GetBulkOperator());

                            var Pre_RHS_k = new double[mgOp_k.Mapping.LocalLength];
                            mgOp_k.TransformRhsInto(RHS_k, Pre_RHS_k, true);
                            var Pre_Sol_k = new double[mgOp_k.Mapping.LocalLength];
                            mgOp_k.TransformSolInto(u, Pre_Sol_k);

                            SolveOnce(mgOp_k, Pre_Sol_k, Pre_RHS_k);

                            mgOp_k.TransformSolFrom(u, Pre_Sol_k);

                            var Res = RHS.CloneAs();
                            OpMtx.SpMV(-1.0, u, 1.0, Res);
                            double resNorm = Res.MPI_L2Norm();
                            double rhsNorm = RHS.MPI_L2Norm();
                            double relResNorm = resNorm / Math.Max(rhsNorm, 1.0e-300);

                            ExtenstionSolVec.SetV(u, 1.0);
                            stw_k.Stop();

                            string diagnostics = "";
                            if(Config.WriteDebugInfoLevel >= 2) {
                                double ifaceDiffNorm = InterfaceVelocityMismatchNorm();
                                diagnostics = $", |div(u_ext)|={ExtensionVelocity.Divergence().L2Norm():0.###E-00}, "
                                    + $"|u_ext - u_iface| on interface={ifaceDiffNorm:0.###E-00}";
                            }
                            tr.Info($"pseudo-time step {k+1}: dtau={dtau:0.###E-00}, |RHS|={rhsNorm:0.###E-00}, "
                                + $"true residual={resNorm:0.###E-00} (relative: {relResNorm:0.###E-00}), |u|={u.MPI_L2Norm():0.###E-00}"
                                + $"{diagnostics}, time={stw_k.Elapsed.TotalSeconds:0.###}sec");

                            if(relResNorm < Config.PseudoTimeConvergenceCriterion)
                                break;

                            dtau = Math.Min(dtau * resNorm_prev / resNorm, Config.PseudoDtauMax);
                            resNorm_prev = resNorm;
                        }

                        ExtenstionSolVec.SetV(u, 1.0);
                    } else {
                        var stw = Stopwatch.StartNew();
                        MultigridOperator mgOp = new MultigridOperator(AggBasis, ExtenstionSolVec.Mapping, OpMtx, null, MultigridOperatorConfig, GetBulkOperator());

                        var Pre_RHS = RHS.CloneAs();
                        double[] Pre_Sol = new double[mgOp.Mapping.LocalLength];
                        tr.Info("StokesExtension.SolveExtension trying with Multigridoperator");
                        mgOp.TransformRhsInto(RHS, Pre_RHS, true);
                        if(Config.WarmStart)
                            mgOp.TransformSolInto(ExtenstionSolVec, Pre_Sol);

                        SolveOnce(mgOp, Pre_Sol, Pre_RHS);

                        mgOp.TransformSolFrom(ExtenstionSolVec, Pre_Sol);
                        stw.Stop();

                        string diagnostics = "";
                        if(Config.WriteDebugInfoLevel >= 2) {
                            double ifaceDiffNorm = InterfaceVelocityMismatchNorm();
                            diagnostics = $"|div(u_ext)|={ExtensionVelocity.Divergence().L2Norm():0.###E-00}, "
                                + $"|u_ext - u_iface| on interface={ifaceDiffNorm:0.###E-00}, ";
                        }
                        tr.Info($"{diagnostics}time={stw.Elapsed.TotalSeconds:0.###}sec");
                    }
                    e = null;
                } catch(Exception ee) {
                    e = ee;
                }
                try {
                    e.ExceptionBcast(); // MPI-parallel exception handling 
                    
                } catch {
                    // should be replaced by something more sophisticated
                    //var Residual = RHS.CloneAs();
                    //var cExtenstionSolVec = ExtenstionSolVec.CloneAs();
                    tr.Warning($"StokesExtension.SolveExtension with Multigridoperator failed, trying direct method; got exception: {e}");
                    OpMtx.Solve_Direct(ExtenstionSolVec, bkup_RHS);
                }

                //{
                //    DGField[] stokesShit = VelocityAtInterface.Cat(DummySolFields);
                //    Tecplot.Tecplot.PlotFields(stokesShit, "StokesExt.ls" + levelSetIndex, 0.0, 3);
                //}



                //Console.WriteLine("Difference: {0}", ExtenstionSolVec.L2Dist(cExtenstionSolVec));

                // Console.WriteLine("StokesExt Vel L2: " + RHS.L2Norm());

                double[] OutputVelL2 = ExtensionVelocity.Select(vel => vel.L2Norm()).ToArray();

                // Tecplot.Tecplot.PlotFields(ExtensionVelocity.Cat(lsTrk.LevelSets[0] as LevelSet), this.GetType().ToString().Split('.').Last() + "-" + timestepNo, (double)timestepNo, 2);
                /*
                {
                    double RhsNorm = Residual.L2NormPow2().MPISum().Sqrt();
                    double MatrixInfNorm = OpMtx.InfNorm();
                    OpMtx.SpMV(-1.0, ExtenstionSolVec, 1.0, Residual);

                    double ResidualNorm = Residual.L2NormPow2().MPISum().Sqrt();
                    double SolutionNorm = ExtenstionSolVec.L2NormPow2().MPISum().Sqrt();
                    double Denom = Math.Max(MatrixInfNorm, Math.Max(RhsNorm, Math.Max(SolutionNorm, Math.Sqrt(BLAS.MachineEps))));
                    double RelResidualNorm = ResidualNorm / Denom;

                    //Console.WriteLine("done: Abs.: {0}, Rel.: {1}", ResidualNorm, RelResidualNorm);

                    if(RelResidualNorm > 1.0e-10) {
                        string ErrMsg;
                        using(var stw = new System.IO.StringWriter()) {
                            stw.WriteLine("Stokes Extension: High residual from direct solver.");
                            stw.WriteLine("    L2 Norm of RHS:         " + RhsNorm);
                            stw.WriteLine("    L2 Norm of Solution:    " + SolutionNorm);
                            stw.WriteLine("    L2 Norm of Residual:    " + ResidualNorm);
                            stw.WriteLine("    Relative Residual norm: " + RelResidualNorm);
                            stw.WriteLine("    Matrix Inf norm:        " + MatrixInfNorm);

                            ErrMsg = stw.ToString();
                        }
                        Console.Error.WriteLine(ErrMsg);

                        string curDir = System.IO.Directory.GetCurrentDirectory();
                        string failVault = System.IO.Path.Combine(curDir, "failVault_" + (DateTime.Now.Ticks));
                        Directory.CreateDirectory(failVault);
                        foreach(var plt in System.IO.Directory.GetFiles(curDir, "*.plt")) {
                            System.IO.File.Copy(plt, Path.Combine(failVault, Path.GetFileName(plt)));
                        }

                        OpMtx.SaveToTextFileSparse(Path.Combine(failVault, "StokesExtMtx.txt"));
                        RHS.SaveToTextFile(Path.Combine(failVault, "StokesExtRHS.txt"));
                        ExtenstionSolVec.SaveToTextFile(Path.Combine(failVault, "StokesExtSOL.txt"));

                        throw new ArithmeticException(ErrMsg);

                    }
                }*/


                // plotting for debug reasons
                //Console.WriteLine("StokesExtension Plotting enabled!");
                //Tecplot.Tecplot.PlotFields(ExtenstionSolVec.Fields.Cat(VelocityAtInterface), this.GetType().ToString().Split('.').Last() + "-" + timestepNo, (double)timestepNo, 2);
                //timestepNo++;
            }
        }
    }
}
