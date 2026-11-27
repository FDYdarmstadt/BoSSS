#!/usr/bin/env dotnet
#:include ../../../../internal/src/private-hllmnn/FileBasedApps/examples/getbosspad.cs

using System;
using System.Collections.Generic;
using System.Linq;
using ilPSP;
using ilPSP.Utils;
using BoSSS.Platform;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using BoSSS.Solution;
using BoSSS.Solution.Control;
using BoSSS.Solution.GridImport;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using BoSSS.Solution.Gnuplot;
using BoSSS.Application.XNSE_Solver;
using ilPSP.LinSolvers;
using ilPSP.Connectors.Matlab;
using NUnit.Framework;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Symmetric Interior Penalty for the Poisson Equation\n\n## What's new\n\n- Symmetric Interior Penalty method (SIP)\n- investigating matrix properties\n\n## Prerequisites\n\n- basics SIP method\n- spatial operator, chapter corresponding to the DifferentialOperator\n- implementing numerical fluxes and convergence study, chapter corresponding to the NumericalFluxex\n\n## Problem statement\nWe consider the 2D Poisson problem:\n$$ \\Delta u = f(x,y) $$\n\nwhere $f(x,y) \\neq 0$ is an arbitrary function of $x$ and/or $y$.\nWithin this exercise, we are going to investigate the Symmetric Interior Penalty discretization method (SIP) for the Laplace operator\n\n$$a_{\\text{sip}}(u,v)\n= \\int_{\\Omega} \\underbrace{\\nabla u \\cdot \\nabla v}_{\\text{Volume\\ term}}dV\n  - \\oint_{\\Gamma \\setminus \\Gamma_{N }} \\underbrace{\n        M(\\nabla u) \\cdot n_{\\Gamma}J(v)\n     }_{\\text{consistency term}} + \\underbrace{\n        M(\\nabla v) \\cdot \\vec{n}_{\\Gamma} J(u)\n     }_{\\text{symmetry term}} dA\n  + \\oint_{\\Gamma \\setminus \\Gamma_{N}} \\underbrace{\n       \\eta J(u)J(v)\n    }_{\\text{penalty term}} dA$$\n\nWhere $M$ shall denote the Mean and $J$ the Jump operator. The use of these fluxes including a penalty term stabilizes the DG-discretization for the Laplace operator.");

Markdown("## Solution within the **BoSSS** framework\n\nFirst, we initialize the new worksheet;\nNote: \n1. This tutorial can be found in the source code repository as as `sip.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");


Markdown("We need the following packages:");

Markdown("BoSSScmdSilent BoSSSexeSilent");

Markdown("## Implementation of the SIP fluxes\nWe are going to implement the SIP-form\n$$\na_{\\text{sip}}(u,v)\n= \\int_{\\Omega} \\underbrace{\\nabla u \\cdot \\nabla v}_{\\text{volume\\ term}}dV\n  - \\oint_{\\Gamma \\setminus \\Gamma_{N }} \\underbrace{\n        M {\\nabla u} \\cdot n_{\\Gamma}J(v)\n     }_{\\text{consistency term}} + \\underbrace{\n        M{\\nabla v} \\cdot \\vec{n}_{\\Gamma} J(u)\n     }_{\\text{symmetry term}} dA\n  + \\oint_{\\Gamma \\setminus \\Gamma_{N}} \\underbrace{\n       \\eta J(u)J(v)\n    }_{\\text{penalty term}} dA\n$$\nFirst, we need a class in which the integrands are defined.\nThis also includes some technical aspects like the *TermActivationFlags*.");

// fba:show-definition cell-9
CellBreak();

/*
// An alternative implementation which derives from the build-in, pre-defined SIP implementation:
public class SipLaplace : BoSSS.Solution.NSECommon.SIPLaplace {

    public SipLaplace() : base(2.2, "u") { }

    public double PenaltySafety  {
        get { return base.m_penalty_base; }
        set { base.m_penalty_base = value; }
    }
    
    protected override bool IsDirichlet(ref CommonParamsBnd inp) {
        if(Math.Abs(Math.Abs(inp.X.y) - 1.0) < 1.0e-8)
            return false; // Neumann b.c.   @ y == +1,-1
        else
            return true; //  Dirichlet b.c. @ x = +1,-1
    }
    
    override public double Nu(double[] x, double[] p, int jCell) {
            return -1.0;
    }
}*/

Markdown("## Evaluation of the Poisson operator in 1D\nWe consider the following problem:\n$$\n\\Delta u = 2,\\quad -1<x<1,\\quad u(-1)=u(1)=0.\n$$\nThe solution is $u_{ex}(x) = 1 - x^2$. Since this is quadratic, we can represent it **exactly** in a DG space of order 2.\nAs usual, we have to set up a grid, a basis and a right-hand-side.:");

var grd1D                     = Grid1D.LineGrid(GenericBlas.Linspace(-1,1,10));
var DGBasisOn1D               = new Basis(grd1D, 2);
var RHS                       = new SinglePhaseField(DGBasisOn1D, "RHS");
RHS.ProjectField((double x) => 2);
CellBreak();

var i_SipLaplace              = new SipLaplace();
var Operator_SipLaplace       = i_SipLaplace.Operator();

Markdown("We now want to calculate the residual after inserting the exact solution as well as a wrong solution. \nThe implementation of the exact solution:");

var u_ex         = new SinglePhaseField(DGBasisOn1D, "$u_{ex}$");
u_ex.ProjectField((double x) => 1.0 - x*x);

Markdown("The implementation of a spurious, i.e. a wrong solution; we take the exact solution and add random values in each cell:");

var u_wrong      = new SinglePhaseField(DGBasisOn1D, "$u_{wrong}$");
u_wrong.ProjectField((double x) => 1.0 - x*x);
Random R         = new Random();
for(int j = 0; j < grd1D.GridData.Cells.NoOfLocalUpdatedCells; j++){
    double ujMean = u_wrong.GetMeanValue(j);
    ujMean += R.NextDouble();
    u_wrong.SetMeanValue(j, ujMean);
}

Markdown("Evaluating the Laplace operator using the different solutions:");

var Residual     = new SinglePhaseField(DGBasisOn1D,"Resi1");
var ResidualNorm = new List<double>();
foreach(var uField in new DGField[] {u_ex, u_wrong}) {
    Residual.Clear();
    Operator_SipLaplace.Evaluate(uField, Residual);  // evaluate
    Residual.Acc(-1.0, RHS);    
    double ResiNorm = Residual.L2Norm();
    ResidualNorm.Add(ResiNorm);
    Console.WriteLine("Residual for " + uField.Identification + " = " + ResiNorm);  
}
CellBreak();

/// tests BoSSScmdSilent
Assert.LessOrEqual(ResidualNorm[0], 1e-10);
Assert.GreaterOrEqual(ResidualNorm[1], 1e-1);

Markdown("## The matrix of the Poisson Operator\nIf we do not know the exact solution, we have to solve a linear system.\nTherefore, we not only need to evaluate the operator,\nbut we need its matrix.\nThe *Mapping* controls which degree-of-freedom of the DG approximation\nis mapped to which row, resp. column of the matrix.");

var Mapping           = new UnsetteledCoordinateMapping(DGBasisOn1D);
var Matrix_SipLaplace = Operator_SipLaplace.ComputeMatrix(Mapping,null,Mapping);
CellBreak();

Display(Matrix_SipLaplace.NoOfCols);
CellBreak();

Display(Matrix_SipLaplace.NoOfRows);

Markdown("We see that the matrix has 27 rows and columns.\n\n### Matrix rank and determinant of the matrix \n\n**Matrix\\_SipLaplace**:\nUse the functions *rank* and *det* to analyze the matrix (warning: this can get costly \nfor larger matrices!).\nInterpret the results:\n\n- What does it mean, when a matrix has full rank?\n- How many solutions can a linear system have?\n");

double rank = Matrix_SipLaplace.rank(); 
Console.WriteLine("Matrix rank = " + rank);
 
double det = Matrix_SipLaplace.det();   
Console.WriteLine("Determinante = " + det);

Markdown("So the matrix of the SIP discretization has a unique solution.");

/// tests BoSSScmdSilent
Assert.AreEqual(rank, Matrix_SipLaplace.NoOfCols);
Assert.Greater(det, 1.0);

Markdown("## Advanced topics");

Markdown("### The penalty parameter of the SIP and stability in 2D\n\nWe define a two-dimensional grid:");

var grd2D       = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1,1,21), 
                                         GenericBlas.Linspace(-1,1,16));
var DGBasisOn2D = new Basis(grd2D, 5);
var Mapping2D   = new UnsetteledCoordinateMapping(DGBasisOn2D);

Markdown("We are going to choose the **PenaltySafety** for the **SipLaplace**\nfrom the following list");

double[] SFs = new double[] 
      {0.001, 0.002, 0.01, 0.02, 0.1, 0.2, 1, 2, 10, 20, 100};

Markdown("and compute the condition number as well as the determinate.\nWe consider the example \n$$\n    -\\Delta u = \\pi^2 (a_x^2 + a_y^2)/4 \\cos(a_x \\pi x/2) \\cos(a_y \\pi y/2) \n      \\text{ with } \n      (x,y) \\in (-1,1)^2\n$$\nand $u = 0$ on the boundary.\nThe exact solution is $u_{Ex}(x,y) = \\cos(a_x \\pi  x/2) \\cos(a_x \\pi y/2)$, where $a_x$ and $a_y$ must be odd numbers\nto comply with homogeneous bounary condition.");

double ax = 1.0; // must be an even number to comply with homogeneous Dirichlet boundary condition
double ay = 3.0; // must be an odd number to comply with homogeneous Dirichlet boundary condition
Func<double[], double> exSol = 
        (X => Math.Cos(X[0]*ax*Math.PI*0.5)*Math.Cos(X[1]*ay*Math.PI*0.5));
Func<double[], double> exRhs = 
        (X => ((ax.Pow2() + ay.Pow2())/4.0)*Math.PI.Pow2()
             *Math.Cos( X[0]*ax*Math.PI*0.5 )*Math.Cos( X[1]*ay*Math.PI*0.5 )); // == - /\ exSol

SinglePhaseField RHS2D = new SinglePhaseField(DGBasisOn2D, "RHS");
RHS2D.ProjectField(exRhs);
double[] RHSvec = RHS2D.CoordinateVector.ToArray();

Markdown("We check our discretization once more in 2D; the residual should be low,\nbut not exactly (resp. up to $10^{-12}$) since the solution is not \npolynomial and cannot be fulfilled exactly.");

SinglePhaseField uExact2D = new SinglePhaseField(DGBasisOn2D,"u");
uExact2D.ProjectField(exSol);
var Matrix_SIP_sf     = Operator_SipLaplace.ComputeMatrix(Mapping2D,
                                                          null,
                                                          Mapping2D);
SinglePhaseField Residual2D = new SinglePhaseField(DGBasisOn2D,"Residual");
Residual2D.Acc(1.0, RHS2D);
Matrix_SIP_sf.SpMV(-1.0, uExact2D.CoordinateVector, 1.0, Residual2D.CoordinateVector);
Console.WriteLine("Residual L2 norm: " + Residual2D.L2Norm());

Markdown("We also check that the matrix is symmetric:");

var checkMatrix = Matrix_SIP_sf - Matrix_SIP_sf.Transpose();
Display(checkMatrix.InfNorm());
CellBreak();

/// tests BoSSScmdSilent
Assert.LessOrEqual(checkMatrix.InfNorm(), 1e-8);

Markdown("### Matrix properties for different penalty factors\nNow, we assemble the matrix of the SIP for different \n**PenaltySafety**-factors. We also try to solve the linear system\nusing an iterative method.\n\n As Matlab is called multiple times during this \ncommand, it can take some minutes until it is done.");

int cnt     = 0;
var Results = new List<(double safetyFactor, double condNumber, int NoOfIterations, double L2errror, bool isDefinite)>();
foreach(double sf in SFs) {

    cnt++;
    i_SipLaplace.PenaltySafety    = sf;
    var Matrix_SIP_sfLoop         = Operator_SipLaplace.ComputeMatrix(
                                    Mapping2D, null, Mapping2D);
    double condNo1                = Matrix_SIP_sfLoop.condest();  
    bool definite                 = Matrix_SIP_sfLoop.IsDefinite();
 
    /// We solve the system 
    /// 
    ///     Matrix\_SIP\_sf \cdot u =  RHS
    /// 
    /// using a an iterative solver, the so-called 
    /// conjugate gradient (CG) method.
    /// CG requires a positive definite matrix. 
    /// The function \code{Solve\_CG} returns the number of iterations.
    SinglePhaseField uIter = new SinglePhaseField(DGBasisOn2D,"u");
    uIter.InitRandom();
    int NoOfIter = Matrix_SIP_sfLoop.Solve_CG(uIter.CoordinateVector, RHSvec);
 
    SinglePhaseField Error = new SinglePhaseField(DGBasisOn2D,"Error");
    Error.ProjectField(exSol);
    Error.Acc(-1.0, uIter);
 
    double L2err = uIter.L2Error(exSol);
 
    Console.WriteLine(sf + "\t" + condNo1.ToString("0.#E-00") 
                         + "\t" + NoOfIter 
                         + "\t" + L2err.ToString("0.#E-00") 
                         + "\t" + definite);
    Results.Add((sf, condNo1, NoOfIter, L2err, definite));
}
CellBreak();

/// tests BoSSScmdSilent
foreach(var r in Results) {
    if(r.safetyFactor >= 1 && r.safetyFactor <= 20) {
        Assert.LessOrEqual(r.condNumber, 1e7); // cond No.
        Assert.LessOrEqual(r.NoOfIterations, 7000); // iter
        Assert.LessOrEqual(r.L2errror, 1e-4); // L2 err
        Assert.IsTrue(r.isDefinite); // definite   
    }
    if(r.Item1 <= 0.1) {
        Assert.IsFalse(r.isDefinite); // indefinite   
    }
}

Markdown("### Plotting\nPlot the number of conjugate gradient iterations versus the \n**PenaltySafety**.");

var xValues = Results.Select(r => r.safetyFactor).ToArray();
var yValues = Results.Select(r => ((double)(r.NoOfIterations))).ToArray();

var plt = new Plot2Ddata();
plt.AddDataGroup(xValues, yValues);

/// A logarithmic scale is used for the horizontal axis.
plt.LogX = true;

/// Set Format
plt.dataGroups[0].Format =  new PlotFormat(lineColor: LineColors.Blue, 
                                           pointSize: 2, 
                                           dashType: DashTypes.DotDashed, 
                                           Style: Styles.LinesPoints, 
                                           pointType:PointTypes.OpenCircle);
// Show!
Display(plt.PlotNow());

Markdown("### Convergence study, indefinite vs. definite.\nWe are going to solve the SIP-system for different grid resolutions,\ncomparing an insufficient penalty to a penalty which is large enough.");

double[] Resolution = new double[] { 2, 4, 8, 16, 32, 64 };
List<double> L2Error_indef  = new List<double>();
List<double> L2Error_posdef = new List<double>();
int cntResolution = 0;
foreach(int Res in Resolution) {
    cntResolution++;
    //var grd2D = Grid2D.UnstructuredTriangleGrid(GenericBlas.Linspace(-1,1,(int)Res + 1), 
    //                                            GenericBlas.Linspace(-1,1,(int)Res + 1));
    var grd2DResolution = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1,1,(int)Res + 1), 
                                      GenericBlas.Linspace(-1,1,(int)Res + 1));
    var gdata2D = new GridData(grd2DResolution);
    var DGBasisOn2DResolution = new Basis(gdata2D, 2);
    var Mapping2DResolution  = new UnsetteledCoordinateMapping(DGBasisOn2DResolution);
 
    SinglePhaseField RHSResolution = new SinglePhaseField(DGBasisOn2DResolution, "RHS");
    RHSResolution.ProjectField(exRhs);
    SinglePhaseField uEx = new SinglePhaseField(
           new Basis(gdata2D, DGBasisOn2DResolution.Degree*2),
           "Error");
    uEx.ProjectField(exSol);
 
 
    i_SipLaplace.PenaltySafety    = 0.01;
    var Matrix_SIP_indef          = Operator_SipLaplace.ComputeMatrix(
                                    Mapping2DResolution,null,Mapping2DResolution);
 
    SinglePhaseField u_indef = new SinglePhaseField(DGBasisOn2DResolution,"u_indef");
    Matrix_SIP_indef.Solve_Direct(u_indef.CoordinateVector, 
                                  RHSResolution.CoordinateVector);
    var Error_indef = uEx.CloneAs();
    Error_indef.AccLaidBack(-1.0, u_indef);
    L2Error_indef.Add(Error_indef.L2Norm());
 
    /// In order to have a positive definite system, we are
    /// using  PenaltySafety = 2!
    i_SipLaplace.PenaltySafety    = 2.0;
    var Matrix_SIP_posdef         = Operator_SipLaplace.ComputeMatrix(
                                    Mapping2DResolution, null, Mapping2DResolution);
 
    SinglePhaseField u_posdef = new SinglePhaseField(DGBasisOn2DResolution,"u_posdef");
    Matrix_SIP_posdef.Solve_Direct(u_posdef.CoordinateVector, 
                                   RHSResolution.CoordinateVector);
    var Error_posdef = uEx.CloneAs();
    Error_posdef.AccLaidBack(-1.0, u_posdef);
    L2Error_posdef.Add(Error_posdef.L2Norm());
    
    //Tecplot("ConvStudy-" + cntResolution, uEx, u_posdef, u_indef); // activate this line for plotting!
    
    Console.WriteLine(L2Error_indef.Last().ToString("0.#E-00") 
                      + "\t" + L2Error_posdef.Last().ToString("0.#E-00"));
}

Markdown("### Convergence Plot and Conclusions\nThe convergence plot should unveil that there is something wrong if the\npenalty factor is set too low.\nUnfortunately, **it does not**, so this is some kind of **anti-example**;\nIt is in this tutorial anyway **to illustrate the difficulties of numerical testing**.\nInterested readers migth check out the source code and \ntry to modify the test `BoSSS.Application.SipPoisson.Tests.TestProgram.TestOperatorConvergence3D(2)`\nso that it fails.\n\nThe reason why the indefinite matrix still gives a solution convergence \nis very likely that the solver which is used in BoSSS is also (sometimes) capable\nof solving singular or close-to-singular systems, i.e. systems without a unique solution.\nIn those cases, it selects a solution with a minimal solution norm. \nSince BoSSS uses an orthonormal basis the $L^2$ norm of the DG-Field is identical to the $l_2$ norm of the \ncoordinate vector (Parseval's identity).\nTherefore, the solver by chance adds additional stability which is not part of the (instable) discretization.\n\n~~While the solution of the indefinite system may look right at the first\nglance, we see that we do not obtain grid convergence for \n*Error\\_indef*.~~\n\nThe error of the positive definite system, *Error\\_posdef*, where the \npenalty is chosen sufficiently large converges with the expected \nrate.");

var plotConvergence = new Plot2Ddata();
plotConvergence.AddDataGroup("indef mtx", Resolution, L2Error_indef);
plotConvergence.AddDataGroup("pos def mtx", Resolution, L2Error_posdef);

/// A double-logarithmic scale is used:
plotConvergence.LogX = true;
plotConvergence.LogY = true;

/// Set Format
plotConvergence.dataGroups[0].Format =  new PlotFormat(lineColor: LineColors.Red, 
                                           pointSize: 2, 
                                           dashType: DashTypes.DotDashed, 
                                           Style: Styles.LinesPoints, 
                                           pointType:PointTypes.OpenCircle);
plotConvergence.dataGroups[1].Format =  new PlotFormat("Blue-.o"); // altenatively, using MATLAB-like format strings
plotConvergence.dataGroups[1].Format.PointSize = 2;
// Show!
Display(plotConvergence.PlotNow());

Markdown("Finally, we are going to compute the convergence rate of the SIP\ndiscretization.\n\nWe compute the slope of the log-log plot:");

double dk = Resolution.LogLogRegressionSlope(L2Error_posdef);
CellBreak();

Display(dk);
CellBreak();

/// tests BoSSScmdSilent
Assert.LessOrEqual(dk, -2.9);

Markdown("### Visualization of minimal Eigenvectors");

Markdown("An alternative way of identifying problems with the discretization is the investigation \nof minimal Eigenvalues (in absolute value) and the respective Eigenvectors/Eigensolutions.\n\nThis very often unveils stability issues on rather coarse meshes.");

var grd2DEigen       = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1,1,11), 
                                         GenericBlas.Linspace(-1,1,11));
var DGBasisEigen = new Basis(grd2DEigen, 2);
var MappingEigen   = new UnsetteledCoordinateMapping(DGBasisEigen);
CellBreak();

i_SipLaplace.PenaltySafety    = 0.01;
var Matrix_SIP_indefEigen          = Operator_SipLaplace.ComputeMatrix(MappingEigen,null,MappingEigen);

i_SipLaplace.PenaltySafety    = 4.0;
var Matrix_SIP_posdefEigen         = Operator_SipLaplace.ComputeMatrix(MappingEigen,null,MappingEigen);

Markdown("For both matrixes (indefinite and positive definite) one can determine the respective Eigenvectors (for the minimal Eigenvalue).\nSince Eigenvectors represent solution to the matrix for a RHS that is a multiple of the Eigenvector itself,\nit makes sense to interpret the Eigenvecor as a DG field.");

(var lmin_indef, var EvectMin_indef) = Matrix_SIP_indefEigen.MinimalEigen();
DGField dg_EvectMin_indef = new SinglePhaseField(DGBasisEigen, "MinimaEvect-indef");
dg_EvectMin_indef.CoordinateVector.SetV(EvectMin_indef);
Display(lmin_indef);
CellBreak();

(var lmin_posdef, var EvectMin_posdef) = Matrix_SIP_posdefEigen.MinimalEigen();
DGField dg_EvectMin_posdef = new SinglePhaseField(DGBasisEigen, "MinimaEvect-posdef");
dg_EvectMin_posdef.CoordinateVector.SetV(EvectMin_posdef);
Display(lmin_posdef);

Markdown("In many cases, the visualization of Eigenvalues unveils spurious solutions, resp. instabilities\nwhich are hidden in the operator discretization.\nCompare the Visualization of both Eigenvectors, e.g. in Tecplot or Visit:");

Tecplot("Eigenvectors", dg_EvectMin_indef, dg_EvectMin_posdef);

Markdown("## Further reading\n\n- DiPietroErn2011\n- Arnold_1982\n");

BoSSSshell.End();

// fba:definition-start cell-9
public class SipLaplace :
        BoSSS.Foundation.IEdgeForm,   // edge integrals
        BoSSS.Foundation.IVolumeForm, // volume integrals
        IEquationComponentCoefficient // update of coefficients (e.g. length scales) required for penalty parameters 
{
    /// We do not use parameters (e.g. variable viscosity, ...)
    /// at this point: so this can be null
    public IList<string> ParameterOrdering { 
        get { return new string[0]; } 
    } 
    /// but we have one argument variable, $u$ (our trial function)
    public IList<String> ArgumentOrdering { 
        get { return new string[] { "u" }; } 
    }
    /// The \code{TermActivationFlags} tell \BoSSS which kind of terms, 
    /// i.e. products of u, v, \nabla u, and \nabla v
    /// the VolumeForm(...) actually contains.
    /// This additional information helps to improve the performance.
    public TermActivationFlags VolTerms {
        get {
            return TermActivationFlags.GradUxGradV;
        }
    }
    /// activation flags for the 'InnerEdgeForm(...)'
    public TermActivationFlags InnerEdgeTerms {
        get {
            return (TermActivationFlags.AllOn);
            // if we do not care about performance, we can activate all terms.
        }
    }
    public TermActivationFlags BoundaryEdgeTerms {
       get {
           return TermActivationFlags.AllOn;
        }
    }
    /// For the computation of the penalty factor $\eta$,
    /// we require
    /// some length scale for each cell and 
    /// the polynomial degree of the DG approximation.
    MultidimensionalArray cj;
    double penalty_base; // base factor must be scaled by polynomial degree  
    /// The additional scaling of the penalty by polynomial degree 
    /// and in depencence of geometry can be obtained through 
    /// impmenting the \code{IEquationComponentCoefficient} interface:
    public void CoefficientUpdate(CoefficientSet cs, int[] DomainDGdeg, int TestDGdeg) {
        int D = cs.GrdDat.SpatialDimension;
        double _D = D;
        double _p = DomainDGdeg.Max();

        double penalty_deg_tri = (_p + 1) * (_p + _D) / _D; // formula for triangles/tetras
        double penalty_deg_sqr = (_p + 1.0) * (_p + 1.0); // formula for squares/cubes

        penalty_base = Math.Max(penalty_deg_tri, penalty_deg_sqr); // the conservative choice
        //Console.WriteLine("Setting penalty base factor for deg " + _p + " to " + penalty_base);

        cj = ((GridData)(cs.GrdDat)).Cells.cj;
    }     
    
            
    /// The safety factor for the penalty factor should be in the order of 1.
    /// A very large penalty factor increases the condition number of the 
    /// system, but without affecting stability.
    /// A very small penalty factor yields to an unstable discretization.
    public double PenaltySafety = 2.2; 
    /// The actual computation of the penalty factor, which should be 
    /// used in the \code{InnerEdgeForm} and \code{BoundaryEdgeForm} functions.
    /// Hint: for the parameters \code{jCellIn}, \code{jCellOut} and \code{g},
    /// take a look at
    /// \code{CommonParams} and \code{CommonParamsBnd}.
    double PenaltyFactor(int jCellIn, int jCellOut) {
        double cj_in         = cj[jCellIn];
        double eta           = penalty_base * cj_in * PenaltySafety;
        if(jCellOut >= 0) {
            double cj_out = cj[jCellOut];
            eta           = Math.Max(eta, penalty_base * cj_out * PenaltySafety);
        }
        
        return eta;
    }
    
    /// The following functions cover the actual math.
    /// For any discretization of the Laplace operator, we have to specify:
    /// 
    /// - a volume integrand,
    /// - an edge integrand for inner edges, i.e. on $\Gamma_i$,
    /// - an edge integrand for boundary edges, i.e. on $\partial \Omega$.
    /// 
    /// The integrand for the volume integral:
    public double VolumeForm(ref CommonParamsVol cpv, 
           double[] U, double[,] GradU, // the trial-function u 
           //            (i.e. the function we search for) and its gradient
           double V, double[] GradV     // the test function; 
           ) {
 
        double acc = 0;
        for(int d = 0; d < cpv.D; d++)
            acc += GradU[0, d] * GradV[d];
        return acc;
    }
    /// The integrand for the integral on the inner edges,
    /// 
    ///   -( M{\nabla u} J{v}) \cdot \vec{n}_{\Gamma} 
    ///   -( M{\nabla v} J{u}) \cdot \vec{n}_{\Gamma} 
    ///   + \eta J{u}  J{v} :
    /// 
    public double InnerEdgeForm(ref CommonParams inp, 
        double[] U_IN, double[] U_OT, double[,] GradU_IN, double[,] GradU_OT, 
        double V_IN, double V_OT, double[] GradV_IN, double[] GradV_OT) {
 
        double eta = PenaltyFactor(inp.jCellIn, inp.jCellOut);
 
        double Acc = 0.0;
        for(int d = 0; d < inp.D; d++) { // loop over vector components 
            // consistency term: -({{ \/u }} [[ v ]])*Normal
            // index d: spatial direction
            Acc -= 0.5 * (GradU_IN[0, d] + GradU_OT[0, d])*(V_IN - V_OT)
                       * inp.Normal[d];
 
            // symmetry term: -({{ \/v }} [[ u ]])*Normal
            Acc -= 0.5 * (GradV_IN[d] + GradV_OT[d])*(U_IN[0] - U_OT[0])
                       * inp.Normal[d];
        }
 
        // penalty term: eta*[[u]]*[[v]]
        Acc += eta*(U_IN[0] - U_OT[0])*(V_IN - V_OT);
        return Acc;
    } 
    /// The integrand on boundary edges, i.e. on $\partial \Omega$, is
    ///  
    ///   -( M{\nabla u} J{v}) \cdot \vec{n}_{\Gamma} 
    ///   -( M{\nabla v} J{u}) \cdot \vec{n}_{\Gamma} 
    ///   +  \eta J{u}  J{v} .
    /// 
    /// For the boundary we have to consider the special definition for 
    /// the mean-value operator $M{-}$ and the jump operator 
    /// $J{-}$ on the boundary.
    public double BoundaryEdgeForm(ref CommonParamsBnd inp, 
        double[] U_IN, double[,] GradU_IN, double V_IN, double[] GradV_IN) {
 
        double eta = PenaltyFactor(inp.jCellIn, -1);
        double Acc = 0.0;
        for(int d = 0; d < inp.D; d++) { // loop over vector components 
            // consistency term: -({{ \/u }} [[ v ]])*Normale
            // index d: spatial direction
            Acc -= (GradU_IN[0, d])*(V_IN) * inp.Normal[d];
 
            // symmetry term: -({{ \/v }} [[ u ]])*Normale
            Acc -= (GradV_IN[d])*(U_IN[0]) * inp.Normal[d];
        }
 
        // penalty term: eta*[[u]]*[[v]]
        Acc += eta*(U_IN[0])*(V_IN);
 
 
        return Acc;
    }
}
// fba:definition-end cell-9
