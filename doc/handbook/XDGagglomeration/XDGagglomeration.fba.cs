#!/usr/bin/env dotnet
#:include ../../../../internal/src/private-hllmnn/FileBasedApps/examples/getbosspad.cs

using System;
using System.Collections.Generic;
using System.Linq;
using System.IO;
using NUnit.Framework;
using ilPSP;
using ilPSP.Utils;
using ilPSP.LinSolvers;
using BoSSS.Platform;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.IO;
using BoSSS.Solution;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Control;
using BoSSS.Solution.GridImport;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using BoSSS.Solution.Gnuplot;
using BoSSS.Application.XNSE_Solver;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Understanding the agglomeration procedure for eXtended Discontinuous Galerkin ");

Markdown("## Prerequisites\n\n### Loading the BoSSS-library\n\nNote: \n1. This tutorial can be found in the source code repository as as `XDGagglomeration.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");


Markdown("### Implementation of a Scalar Flux\n\nIn this worksheet, Scalar Advection will be used as an example; Therefore it is required to implement the respective equation components (aka. flux)\nfor the bulk and the interface.\n\nBelow, an upwind formulation for the equation\n$$\n   \\text{div}(\\vec{V} c) = 0 \\text{ in } \\Omega = (0,2) \\times (0,1)\n$$\nwith the boundary condition\n$$\n   c = c_{\\text{in}} \\text{ for } \\vec{V} \\cdot \\vec{n}_{\\partial \\Omega} < 0\n$$\nfor the inflow part of the boundary\nis implemented:");

// fba:show-definition cell-6
CellBreak();

// fba:show-definition cell-7
CellBreak();

// fba:show-definition cell-8

Markdown("## Initialize Grid and Fields\n\nWe discretize the domain $\\Omega$ with two cells\n$$\n  K_1 =(0,1) \\times (0,1),~K_2 =(1,2) \\times (0,1)\n$$\nand initialize a field of degree 1 for the LevelSet and a `XDGField` of degree 0.");

double[] xNodes = GenericBlas.Linspace(0, 2, 3);
double[] yNodes = GenericBlas.Linspace(0, 1, 2);
var grid = Grid2D.Cartesian2DGrid(xNodes, yNodes);
int dgDegree = 0;  
int LsDegree = 1; 

var LevelSet = new LevelSet(new Basis(grid, LsDegree), "LevelSet");
var LsTrk = new LevelSetTracker(grid.GridData, CutCellQuadratureMethod.Saye, 1, new string[] { "A", "B" }, LevelSet);
XDGBasis basis = new XDGBasis(LsTrk, dgDegree);  
XDGField c = new XDGField(basis, "c");  
var mapping = c.Mapping;

Markdown("The LevelSet is set as such that the 0-isocontour of the LevelSet leads to a very small cutCell.\n\n$$ \\varphi (x,t)= -x+0.9+1.1t \\quad $$ \n\nWe set the XDGField to\n\n$$c_0(c,t)=1\n$$\n");

double x0 = 0.9;
double a = 1.0;

LevelSet.ProjectField((x, t) =>  -1.0*(x- x0-a*t)); 
LsTrk.UpdateTracker(0.0);

c.GetSpeciesShadowField("A").ProjectField((_2D)((x, t) => 1)); 
c.GetSpeciesShadowField("B").ProjectField((_2D)((x, t) => 1)); 

Markdown("Here we plot the field we just initalized. ");

bool plot = true;

if (plot) {
    var files = Directory.GetFiles(".", "*.plt");
    Array.ForEach(files, file => File.Delete(file));
    Tecplot("SDC_test_Agglo_" + 0, 0.0, 4, LevelSet, c);
}

Markdown("## Cell Agglomeration");

Markdown("An XDG method typically produces very small cut cells; Indeed, depending on the position of the level set, cut cells may become arbitrarily small.\nThis typically leads to unstable methods, for both, implicit and explicit solvers.\n\nTherefore, stabilization techniques are required; One stabilization technique is cell-agglomeration, where small cut cells are **agglomerated with their largest neighbor** (in the same species).\nThen, the XDG-problem is not solved in the original XDG-space (defined through the cut-cell mesh), \nbut in the agglomerated XDG-space (defined through the agglomerated cut-cell-mesh).\n\n(An alternative stabilization technique, which is not supported in BoSSS are e.g. ghost penalties.)");

Markdown("Here We initialize the CellAglomerator. After being initialized we can invesitgate the Volumes of the CutCells. A CutCell $K_{i,s}$ will be agglomerated (merged with another cell) if\n$$ \\frac{\\vert K_{i,s} \\vert}{\\vert K_{i} \\vert} < agglo_{trsh}$$\nIn other words, if its volume divided by the Volume of the correspoding Background Cell is less than the agglomeration treshhold.");

Markdown("\nBy calculating we we have:\n- $\\vert K_1 \\vert =\\vert K_2 \\vert=1$\n- $\\vert K_{1,A} \\vert=0.1 \\cdot 0.1 \\cdot 0.5 = 0.005$\n- $\\vert K_{1,B} \\vert=\\vert K_{1}\\vert -\\vert K_{1,A}\\vert =1-0.005=0.995 $\n- $\\vert K_{2,A} \\vert=\\vert K_{2}\\vert -\\vert K_{2,B} \\vert = 1-0.405=0.595$\n- $\\vert K_{2,B} \\vert=0.9 \\cdot 0.9 \\cdot 0.5=0.405$\n");

Markdown("which we can also obtain from our agglomerator.");

var Agg = LsTrk.GetAgglomerator(LsTrk.SpeciesIdS.ToArray(), 6, __AgglomerationTreshold:0.1);
var CutCellVolumes = Agg.CutCellVolumes;
var CutCellVolumesA = CutCellVolumes[LsTrk.SpeciesIdS[0]].To1DArray();
var CutCellVolumesB = CutCellVolumes[LsTrk.SpeciesIdS[1]].To1DArray();
Console.WriteLine("Cell Volume K_1A: " + CutCellVolumesA[0]);
Console.WriteLine("Cell Volume K_1B: " + CutCellVolumesB[0]);
Console.WriteLine("Cell Volume K_2A: " + CutCellVolumesA[1]);
Console.WriteLine("Cell Volume K_2B: " + CutCellVolumesB[1]);

Markdown("Note that the cell volumes (as well as other cell metrics) provided by the agglomerator are **valid for the agglomerated mesh**. These metrics will/should be used e.g. in the penalty parameters used for Symmetric Interior Penalty (SIP).\n\nIt is, however, also possible to access the non-agglomerated metrics:");

var NonAggCutCellVolumesA = Agg.NonAgglomeratedMetrics.CutCellVolumes[LsTrk.SpeciesIdS[0]].To1DArray();
var NonAggCutCellVolumesB = Agg.NonAgglomeratedMetrics.CutCellVolumes[LsTrk.SpeciesIdS[1]].To1DArray();
Console.WriteLine("Non-agglomerated Cut Cell Volume K_1A: " + NonAggCutCellVolumesA[0]);
Console.WriteLine("Non-agglomerated Cut Cell Volume K_1B: " + NonAggCutCellVolumesB[0]);
Console.WriteLine("Non-agglomerated Cut Cell Volume K_2A: " + NonAggCutCellVolumesA[1]);
Console.WriteLine("Non-agglomerated Cut Cell Volume K_2B: " + NonAggCutCellVolumesB[1]);

Markdown("so we see that in our setting we would want to agglomerate Cut Cell $K_{2A}$ as the fraction is less then our treshhold (0.1)");

Markdown(">## Sidenote: \n>the standard way of handing length scales to an equation component involves two steps:\n>1. Set the `XEvaluatorBase.CellLengthScales` to the appropriate length scale **before** evaluation of the operator,\n>   resp. matrix assembly\n>2. Implementing the `IEquationComponentCoefficient` interfcae for bulk components and \n>   the `ILevelSetEquationComponentCoefficient` interface for level-set components.\n>   The length scales specified (see below) are passed to the `CoefficientUpdate(...)` method.");

Markdown("## The Mass Matrix");

Markdown("For XDG, the mass matrix is quite expensive to compute.\nFurthermore, it also depends on the chosen quadrature order: E.g. a mass matrix for degree 2, computed with 4-th order rules is typically slightly different from a the one computed with a 6-th order rule. In order to compute it we need an Object called `MassMatrixFactory`.");

var MMF = LsTrk.GetXDGSpaceMetrics(LsTrk.SpeciesIdS.ToArray(),6).MassMatrixFactory;

Markdown("Note, that in the simple setting presented here, the entries of the mass matrix are equal to the (non-agglomerated) cut-cell volumes.This is because:\n\n- The cells $K_j$ have a volume of 1.\n- Then, due to orthonormality, the 0-th DG-basis is identical to one.\n- The 0-th polynomial is a constant: $\\phi_{j,0} (\\vec{x}) = C$.\n- Orthonormality enforces $\\int_{K_j} \\phi_{j,0}^2 dV = 1$, therefore $C$ must be 1.\n- The XDG-basis is just the DG-basis restricted to the cut cell. Therefore, if $\\phi_{j,0}^2 = 1$ is integrated over the cut-cell volume, one obtains the volume of the cut cell itself.");

var MM = MMF.GetMassMatrix(mapping);
Console.WriteLine(MM.ToStringDense());

Markdown("The mass-matrix factory can also be used to obtain the inverse of the mass-matrix; these are also cached, since computing the inverse blocks is, for higher DG-orders quite expensive.");

var invMM = MMF.GetMassMatrix(mapping, inverse: true);
Console.WriteLine(invMM.ToStringDense());

Markdown("## Implicit solution of an equation in the agglomerated XDG space");

Markdown("Definition of the operator:");

double cin = 1;

var Op = new XDifferentialOperatorMk2(new string[] {"c"}, new string[] { "codom1" }, (int[] a_1, int[]  b_1, int[]  c_1)  => 4 , new string[] { "A", "B" });
//Bulk
Op.EquationComponents["codom1"].Add(new ScalarTransportFlux("A", cin));
Op.EquationComponents["codom1"].Add(new ScalarTransportFlux("B", cin));
//Interface
Op.EquationComponents["codom1"].Add(new UpwindFlux_XDG_Interface());

Op.AgglomerationThreshold = 0.1;
Op.IsLinear = true;
Op.Commit();

Markdown("### Evaluation of the Residual w.r.t. the original XDG-Basis\nSince the input field `c` is constant and complies with the boundary condition, the expected residual is zero.\n");

Display(c.CoordinateVector);
CellBreak();

var Residual = new double[mapping.LocalLength];
var ev = Op.GetEvaluatorEx(mapping.Fields, null, mapping);
ev.Evaluate(1.0, 0.0, Residual);
Display(Residual);

Markdown("### Solution in the original XDG space");

Markdown("Here we assemble the Operator Matrix and the RHS");

var matrixBuilder = Op.GetMatrixBuilder(mapping, null, mapping);
var OpMatrix = new BlockMsrMatrix(mapping);
var OpAffine = new double[mapping.LocalLength];
matrixBuilder.ComputeMatrix(OpMatrix, OpAffine);
Console.WriteLine(OpMatrix.ToStringDense());
//OpAffine.SaveToStream(Console.Out);

Markdown("Then we can solve the implicit system:\n\n$$Op(c)*c=-r(c)\\approx \\text{RHS}$$");

var RHS = OpAffine.CloneAs();
RHS.ScaleV(-1.0);
var Sol = OpMatrix.Solve_Direct(RHS);
Display(Sol);
CellBreak();

Assert.Less(Sol.L2Dist(c.CoordinateVector), 1.0e-10, "Exact solution is wrong.");

Markdown("### Solution in the agglomerated XDG space");

Markdown("Next we will solve the same system but in the Aggregated space. Hence, we first need to Transform our Matrix and the RHS. This is done using the method `ManipulateMatrixAndRHS(...)`");

var AggOpMatrix = OpMatrix.CloneAs();
var AggOpAffine = OpAffine.CloneAs();
Agg.ManipulateMatrixAndRHS(AggOpMatrix, AggOpAffine, mapping, mapping);
Console.WriteLine(AggOpMatrix.ToStringDense());
AggOpAffine.SaveToStream(Console.Out);

Markdown("As you can see BoSSS keeps the original size of the matrix. So as the cells being agglmerated vanish, we obtain zero-rows and zero-columns for these respective cells. In order to reobtain a uniquely solvable system we therefore need to artificially add a 1 on the diagonal, for the agglomerated cells.");

AggOpMatrix[0, 0] = 1.0;

var AggRHS = AggOpAffine.CloneAs();
AggRHS.ScaleV(-1.0);
var AggSol = OpMatrix.Solve_Direct(AggRHS);
Display(AggSol);

Markdown("Next, the solution in the agglomerated space can be extrapolated to the original space using the `Extrapolate(...)`-method . \n\nDuring the extrapolation, the agglomerated coordinate will be overwritten; we illustrate this by setting the respective entry to `NaN`:");

AggSol[0] = double.NaN;
CellBreak();

Agg.Extrapolate(AggSol, mapping);
Display(AggSol);
CellBreak();

NUnit.Framework.Assert.Less(AggSol.L2Dist(c.CoordinateVector), 1.0e-10, "Exact solution is wrong.");

Markdown("The mass matrix of the agglomerated space can also be obtained by passing the original mass matrix to the \n`ManipulateMatrixAndRHS(...)` method:");

Agg.ManipulateMatrixAndRHS(MM, default(double[]), mapping, mapping);
Console.WriteLine(MM.ToStringDense());

Markdown("### Notes on Extrapolation an Restriction");

Markdown("One can verify the extrapolation by asserting that the **jump norm on agglomerated edges** for e.g. a random field is zero. \n");

var aggRandom = new XDGField(basis);
aggRandom.CoordinateVector.FillRandom(0);
aggRandom.CoordinateVector[0] = double.NaN;
Display(aggRandom.CoordinateVector.ToArray());
CellBreak();

Agg.Extrapolate(aggRandom.CoordinateVector,aggRandom.Mapping);

Markdown("Next, we obtain the agglomerated edges from the Cell Agglomerator for a specific species.\n\nFirst we get the cell agglomerator for the \"A\" species using `GetAgglomerator(LsTrk.GetSpeciesId(\"A\"))`. Then we acces to AgglomerationEdges by `AggInfo.AgglomerationEdges`.");

var AggEdges_SpcA = Agg.GetAgglomerator(LsTrk.GetSpeciesId("A")).AggInfo.AgglomerationEdges;
Display(AggEdges_SpcA);
CellBreak();

Assert.Greater(AggEdges_SpcA.NoOfItemsLocally, 0, "there should be at least 1 aggomeration edge");

Markdown("Then we can compute the JumpNorm on those edges by");

double jmpNormAcrossAgg = aggRandom.GetSpeciesShadowField("A").JumpNorm(AggEdges_SpcA);
Display(jmpNormAcrossAgg);
CellBreak();

Assert.Less(jmpNormAcrossAgg, 1.0e-10, "Extrapolation produced jump across agglomeration edge.");

Markdown("The matrix of the restiction operation is can be accessed by: ");

var RestrMtx = Agg.GetRowManipulationMatrix(mapping);
Display(RestrMtx.ToStringDense());

Markdown("One can also observe that the Extrapolation (aka. Prolongation, aka. Injection) is the transpose of this:");

var ExpolMtx = Agg.GetColManipulationMatrix(mapping);
Display(ExpolMtx.ToStringDense());
CellBreak();

Assert.IsTrue((RestrMtx - ExpolMtx.Transpose()).InfNorm() == 0.0, "Resriction and Extrapolation Matrix must be transpose");

Markdown("However, even when ignoring the zero row and column, which correspond to an un-used DOF in the agglomerated domain,\none can observe that the Solution Extrapolation  RHS-Restriction/Projection ");

Display((RestrMtx*ExpolMtx).ToStringDense());

Markdown("### The L2-projection to the agglomerated XDG space\n\nIn the next section we want to focus on the projection of a solution $u(x)$ from the original space to the agglomerated. While the injection is canonoical (i.e. any member of the aggregate XDG space must also be a member of the original XDG space, due to the sub-space structure), the restriction is not.\n\nThe $L^2$-Projection can be constructed in the following way;\nLet $Q^T = \\text{RestrMtx}$ and $Q = \\text{ExpolMtx}$; \nfor the theoretical consideration here, we ommit the zero-rows and columns.\n\nThe solution is given as a coordinate vector $\\tilde{u} $ such that $u(x)= \\underline{\\phi} \\cdot \\tilde{u}.$ We now want to find a coordinatevector corresponding to projection onto the agglomerated space that is $\\underline{\\phi}^A \\cdot \\tilde{u}^A$.\n\nThe agglomerate XDG basis $ \\underline{\\phi}^A $ is related to the original basis $\\underline{\\phi}$\nthrough the relation \n$$\n  \\underline{\\phi}^A = \\underline{\\phi} Q .\n$$\nFurthermore, let $M = \\langle \\underline{\\phi}^T , \\underline{\\phi} \\rangle $ be the mass matrix of the original XDG basis.\n");

Markdown("Then the mass matrix of $\\underline{\\phi}^A$ is given as\n$$\n  M^A := \\langle {\\underline{\\phi}^{A}}^T , \\underline{\\phi}^{A} \\rangle \n       = \\langle Q^T \\underline{\\phi}^T , \\underline{\\phi} Q \\rangle \n       = Q^T \\langle \\underline{\\phi}^T , \\underline{\\phi} \\rangle Q\n       = Q^T M Q.\n$$\n\nNow, the member $\\underline{\\phi}^A \\cdot \\tilde{u}^A$ of the agglomerated XDG space \nshould represent the $L^2$-Projection of $\\underline{\\phi} \\cdot \\tilde{u}$ from the original XDG space.\nThe ansatz for the projection is\n$$\n  \\langle  {\\underline{\\phi}^{A}}^T, \\underline{\\phi}^A \\cdot \\tilde{u}^A - \\underline{\\phi} \\cdot \\tilde{u} \\rangle = 0,\n$$\ni.e. we enforce orthogonality of the approximation residual \n$\\underline{\\phi}^A \\cdot \\tilde{u}^A - \\underline{\\phi} \\cdot \\tilde{u}$\nto all elements of $ {\\underline{\\phi}^{A}}^T$.\n");

Markdown("We infer:\n$$\n  \\langle  {\\underline{\\phi}^{A}}^T, \\underline{\\phi}^{A} \\rangle \\tilde{u}^A \n  = \n  \\langle  {\\underline{\\phi}^{A}}^T, \\underline{\\phi} \\rangle \\tilde{u}\n$$\nand further\n$$\n  M^A \\tilde{u}^A = Q^T M  \\tilde{u}.\n$$\nTherefore, the matrix of the $L^2$-Projection in the respective bases is given as:\n$$\n  \\tilde{u}^A = ( {M^A}^{-1} Q^T M ) \\tilde{u}.\n$$\nOne can easily verify that the composition of extrapolation (matrix $Q$) and $L^2$-Projection is the identity:\n$$\n   ( {M^A}^{-1} Q^T M ) Q =  {M^A}^{-1} {M^A} = I.\n$$\n");

Markdown("Right now the `MultiPhaseAgglomerator` does not support this operation but the `MultiGridOperator` must be used instead");

Markdown("### Solution using the multigrid operator");

Markdown("The multigrid operator performes a change of basis for the DG representation; \nUsing e.g. the `IdMass` configuration ensures an orthonormal XDG basis.\n\nNote: the following `MultigridOperator.ChangeOfBasisConfig` and will, at some point, be merged into the \n`IDifferentialOperator` interface.");

var MgConfig = new MultigridOperator.ChangeOfBasisConfig[1][];
MgConfig[0] = new MultigridOperator.ChangeOfBasisConfig[] {
    new MultigridOperator.ChangeOfBasisConfig() {
        VarIndex = new int[] { 0 },
        DegreeS = new int[] { c.Basis.Degree },
        mode = MultigridOperator.Mode.IdMass_DropIndefinite
    }
};
CellBreak();

var MgOp = Op.GetMultigridOperator(mapping, MgConfig);

Markdown("Then, the mass matrix is the identity:");

Display(MgOp.MassMatrix.ToStringDense());

Markdown("The operator matrix can be accesd via:");

Display(MgOp.OperatorMatrix.ToStringDense());

Markdown("Note that the `MultigridOperator` also gets rid of the unused DOF's after agglomeration; \nTherefore, the matrices in the example above are only 3x3 after transformation.");

int L = MgOp.Mapping.LocalLength;
Display(L);

Markdown("An easy-to-use driver function `UniSolver.Solve(...)` allows to use the multigrid operator in order to solve the steady-state equation opsed by the `IDifferentialOperator`;");

var c2 = new XDGField(basis);
Op.Solve(c2.Mapping, verbose:true);
Display(c2.CoordinateVector);
CellBreak();

Assert.Less(c2.CoordinateVector.L2Dist(c.CoordinateVector), 1e-12, "Solution form UniSolver is wrong");

Markdown("To solve an equation manualy, using the multigrid operator, the following recipe can be used:");

var RHSManual = OpAffine.CloneAs();
RHSManual.ScaleV(-1);

// the RHS must be transferred into the agglomerated XDG space, w.r.t. the cannonical basis
Agg.ManipulateMatrixAndRHS(default(MsrMatrix), RHSManual, mapping, mapping); 

// it can then be converted to the orthonormal basis constructed in the `MultigridOperator`
var RHS_onb = new double[L];
MgOp.TransformRhsInto(RHSManual, RHS_onb, false);

// now, solve:
var Sol_onb = MgOp.OperatorMatrix.Solve_Direct(RHS_onb);

// transform the solution to the agglomerate XDG space:
XDGField c3 = new XDGField(basis);
MgOp.TransformSolFrom(c3.CoordinateVector, Sol_onb);

// perform the extrapolation 
Agg.Extrapolate(c3.Mapping);
Display(c3.CoordinateVector);
CellBreak();

Assert.Less(c3.CoordinateVector.L2Dist(c.CoordinateVector), 1e-12, "Manual Multigrid solution is wrong");
CellBreak();

BoSSSshell.End();

// fba:definition-start cell-6
static class CommonStuff {
    public static double a = 1;

    public static double FlowFunc(double x) {
        return a;
    }

    public static Vector FlowField(double[] X) {
        var flowfield = new Vector(2);
        flowfield.x = FlowFunc(X[1]);
        flowfield.y = 1;
        return flowfield;
    }
}
// fba:definition-end cell-6

// fba:definition-start cell-7
class ScalarTransportFlux : ISpeciesFilter, IEdgeForm, IVolumeForm {
    public double cin;

    public ScalarTransportFlux(string spc, double _cin) {
        this.cin = _cin;
        this.spc = spc;
    }
   

    protected double BorderEdgeFlux(double time, double[] x, double[] normal, byte EdgeTag, double[] Uin, int jEdge) {
        Vector n = normal;
        var flowfield = CommonStuff.FlowField(x);
        double[] Uout = new double[1];
        if(flowfield * n < 0){ // inflow
            Uout[0] = cin;
        } else {
            Uout = Uin;
        }
        return InnerEdgeFlux(time, x, normal, Uin, Uout, jEdge);
    }

    protected double InnerEdgeFlux(double time, double[] x, double[] normal, double[] Uin, double[] Uout, int jEdge) {
        Vector n = normal;
        var flowfield = CommonStuff.FlowField(x);
        if(flowfield * n > 0)
            return (flowfield * Uin[0]) * n;

        else
            return (flowfield * Uout[0]) * n;
    }

    protected void Flux(double time, double[] x, double[] U, double[] output) {
        var flowfield = CommonStuff.FlowField(x);
        Vector o;
        o = flowfield * U[0];
        output[0] = o.x;
        output[1] = o.y;
    }

    public double InnerEdgeForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT, double[] _Grad_vIN, double[] _Grad_vOUT) {
        return InnerEdgeFlux(inp.time, inp.X, inp.Normal, _uIN, _uOUT,inp.iEdge) * (_vIN-_vOUT);
    }

    public double BoundaryEdgeForm(ref CommonParamsBnd inp, double[] _uA, double[,] _Grad_uA, double _vA, double[] _Grad_vA) {
        return BorderEdgeFlux(inp.time, inp.X, inp.Normal, inp.EdgeTag, _uA, inp.iEdge)*_vA;
    }

    public double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double V, double[] GradV) {
        double[] output= new double[2];
        Flux(cpv.time, cpv.Xglobal, U, output);
        return -1*(output * (Vector) GradV);
    }

    public IList<string> ArgumentOrdering  =>  new string[] { "c" };
    
    string spc=""; 
    
    public string ValidSpecies => spc;

    public TermActivationFlags BoundaryEdgeTerms => TermActivationFlags.UxV | TermActivationFlags.V;

    public TermActivationFlags InnerEdgeTerms => TermActivationFlags.UxV;

    public TermActivationFlags VolTerms => TermActivationFlags.UxGradV;

    public IList<string> ParameterOrdering => null;
}
// fba:definition-end cell-7

// fba:definition-start cell-8
public class UpwindFlux_XDG_Interface : ILevelSetForm, ILevelSetEquationComponentCoefficient {

    

    public int LevelSetIndex => 0;

    public string PositiveSpecies => "A";

    public string NegativeSpecies => "B";

    public TermActivationFlags LevelSetTerms {
        get {
            return TermActivationFlags.UxV;
        }
    }

    public IList<string> ArgumentOrdering {
        get {
            return new string[] { "c" };
        }
    }




    public double InnerEdgeForm(ref CommonParams inp, double[] uA, double[] uB, double[,] Grad_uA, double[,] Grad_uB, double vA, double vB, double[] Grad_vA, double[] Grad_vB) {
        // Flux across the interface
        // Took Regular Flux
        Vector n = new Vector(2); n.x = inp.Normal.x; n.y = inp.Normal.y;
        var vel = CommonStuff.FlowField(inp.X);

        if(vel * n > 0)
            return (vel * uA[0]) * n * (vA - vB);
        else
            return (vel * uB[0]) * n * (vA - vB);

        //throw new NotSupportedException("Has to be checked again.");
    }



    public void CoefficientUpdate(CoefficientSet csA, CoefficientSet csB, int[] DomainDGdeg, int TestDGdeg) {
        return;
    }

    public IList<string> ParameterOrdering => null;


}
// fba:definition-end cell-8
