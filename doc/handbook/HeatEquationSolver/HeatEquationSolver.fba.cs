#!/usr/bin/env dotnet
#:include ../../../../internal/src/private-hllmnn/FileBasedApps/examples/getbosspad.cs

using System;
using System.Collections.Generic;
using System.Linq;
using ilPSP;
using ilPSP.Utils;
using BoSSS.Platform;
using BoSSS.Platform.LinAlg;
using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.IO;
using BoSSS.Solution;
using BoSSS.Solution.Control;
using BoSSS.Solution.GridImport;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Gnuplot;
using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSFE_Solver;
using BoSSS.Solution.XdgTimestepping;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Heat Equation Solver using most recent API\n\n## What's new?\n\n\n- using the `XDGTimestepper` to perform a high-order, implicit time integration on the Heat equation\n- performing an ad-hoc time convergence study within notebook. We point out an **important difference**\n  regarding the error computed against the exact solution vs. the error computed against the numerical solution with the finest timestep (aka. \"experimental error\")\n\n## Prerequisites\n\n- implementation of the Symmetrical Interior Penalty (SIP) form for the Laplace operator,  chapter **SIP**\n\n\n## Problem statement\n\nWe are investigating the instationary Heat equation\n$$\n  \\partial_t u - \\Delta u = 0 \\text{ in } (x,y) \\in (-1,1)^2, \\ \\ \\ u = 0 \\text{ on }  \\partial (-1,1)^2\n$$\nwith the initial value\n$$\n    u_0(x,y) = \\cos(x \\pi / 2) \\cos(y \\pi / 2),\n$$\nand the exact solution\n$$\n    u_{\\text{ex}}(t,x,y) = ( -\\pi^2 / 2 ) u_0(x,y).\n$$");

Markdown("## Solution within the BoSSS framework\n\nFirst, we initialize the new worksheet;\nNote: \n1. This tutorial can be found in the source code repository as as `HeatEquationSolver.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");


Markdown("## Creation of Grid and Differential Operator\n\nHere, 1 2D, $16 \\times 16$ mesh is used:");

var grid = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1,1,17), GenericBlas.Linspace(-1,1,17));

Markdown("Regarding the spatial part of the operator, we re-use the SIP-implementation \nwhich is already available in the `BoSSS.Solution.NSECommon` library.\nFor this implementation, whe have to specify the diffusion coefficient (here to -1.0)\nas well as the Location of the Dirichlet boundary.");

// fba:show-definition cell-8

Markdown("We compose the differential operator from the previously created \n`Laplace` implementation. \nThe `Laplace` is also called an \"equation component\". \nIndividual equation components can be combined int a differential/spatial operator.\nThis \"componentization\" allows to later re-use the components in different operators.");

var Op = new DifferentialOperator(1, 0, 1, QuadOrderFunc.Linear(), "u", "R1");

Op.EquationComponents["R1"].Add(new Laplace()); // adding 

Op.TemporalOperator = new ConstantTemporalOperator(Op);
Op.IsLinear = true;
Op.Commit();

Markdown("**Note on historical development and inconsistent naming conventions:**\nUntil 2020-API changes, (API-layer 2, aka. `BoSSS.Foundation`) BoSSS concentrated on spatial operators. \nThus, differential operators were called \"spatial operators\".\nTime discretization was taken car of in higher levels and/or left to the user.\nLater, as an attempt to unify the temporal integration, the `ITemporalOperator` was created,\nwhich was added to the spatial operator, rendering its naming inconsistent.\nAt some later point (mid 2023), the spatial operator was renamed to \"differential operator\", but the oly name \nmight still appear in multiple places, especially in the documentation.");

Markdown("## Performing Temporal Integration");

SinglePhaseField TimeIntegrate(SinglePhaseField u0, double EndTime, int NoOfTimeteps) {
    var u1 = u0.CloneAs();
    var Timestepper = new XdgTimestepping(Op, new DGField[] { u1 }, new DGField[] { new SinglePhaseField(u0.Basis)}, 
                            TimeSteppingScheme.SDIRK_54);


    double dt = EndTime/NoOfTimeteps;

    for(int i = 0; i < NoOfTimeteps; i++)
        Timestepper.Solve(dt*i, dt);
    
    return u1;
}

Markdown("Specify the initial value; For the initial field we also specify the DG polynomial degree 4,\nwhich also sets the DG polynomial degree for the numerical solution.");

var u0 = new SinglePhaseField(new Basis(grid, 4), "u");
u0.ProjectField((double[] X) => Math.Cos(X[0]*Math.PI*0.5)*Math.Cos(X[1]*Math.PI*0.5));
CellBreak();

Tecplot("u0", u0);
CellBreak();

//for(int i = 0; i < 10; i++) {
//    Console.WriteLine("   --------------  timestep: " + (i + 1));
//    var u1 = TimeIntegrate(u0, 0.1, 1);
//    Tecplot("u" + (i+1), u1);
//    u0 = u1;
//}

Markdown("## Performing a temporal convergence study");

var NoOfTimestepS = new int[] { 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000/*, 2000, 5000*/ };
var solutions = new List<SinglePhaseField>();
for(int i = 0; i < NoOfTimestepS.Length; i++) {
    Console.WriteLine("   --------------  computing no of timeteps: " + NoOfTimestepS[i]);
    var u1 = TimeIntegrate(u0, 0.1, NoOfTimestepS[i]);
    //Tecplot("u1." + i, u1);
    solutions.Add(u1);
}
CellBreak();

for(int i = 0; i < solutions.Count; i++)
    Tecplot("u1." + i, solutions[i]);

Markdown("Computing the error against the exact solution:");

double uExEq(double[] X) {
   double Lambda = -Math.PI.Pow2()*0.5;
   double tend = 0.1;
   double u0 = Math.Cos(X[0]*Math.PI*0.5)*Math.Cos(X[1]*Math.PI*0.5);
   return Math.Exp(Lambda*tend)*u0;
}
CellBreak();

double[] ErrEx = new double[solutions.Count];
for(int i = 0; i < ErrEx.Length; i++) {
    ErrEx[i] = solutions[i].L2Error(uExEq);
}
CellBreak();

Display(ErrEx);

Markdown("Computing the error against the finest solution:");

var uFinest = solutions.Last();
CellBreak();

var Errs = solutions.Take(solutions.Count - 1).Select(u => u.L2Error(uFinest)).ToArray();
CellBreak();

Display(Errs);

Markdown("Computing the error between each solution and the finer one:");

double[] diffs = new double[solutions.Count - 1];
for(int i = 0; i < diffs.Length; i++) {
    diffs[i] = solutions[i].L2Error(solutions[i + 1]);
}
CellBreak();

Display(diffs);

Markdown("Computing the experimental error of the DG discretization with DG polynomial degree $k$ against degree $k-1$.");

double ErrHi(SinglePhaseField u) {
    SinglePhaseField uLo = new SinglePhaseField(new Basis(u.Basis.GridDat, u.Basis.Degree - 1));
    uLo.AccLaidBack(1.0, u);
    var uHi = u.CloneAs();
    uHi.AccLaidBack(-1.0, uLo);
    return uHi.L2Norm();
}
CellBreak();

double[] HiDeg = new double[solutions.Count];
for(int i = 0; i < HiDeg.Length; i++) {
    HiDeg[i] = ErrHi(solutions[i]);
}
CellBreak();

Display(HiDeg);

Markdown("### Plotting different errors");

var gp = new Gnuplot();
double[] ts = NoOfTimestepS.Take(NoOfTimestepS.Length).Select(x => (double)x).ToArray();
double[] ts1 = ts.Take(NoOfTimestepS.Length - 1).ToArray();
gp.PlotLogXLogY(ts1, Errs,  title:"Exp Error", format:new PlotFormat("-xk"));
gp.PlotLogXLogY(ts1, diffs, title:"Diffs", format:new PlotFormat("-ob"));
gp.PlotLogXLogY(ts,  ErrEx, title:"Exact Error", format:new PlotFormat("-+r"));
gp.PlotLogXLogY(ts,  HiDeg, title:"High Degree Norm", format:new PlotFormat(":ok"));
Display(gp.PlotNow());

Markdown("Confirming the order of the time integration:");

double slope = ts.Take(6).LogLogRegressionSlope(Errs.Take(6));
Display(slope);
CellBreak();

NUnit.Framework.Assert.LessOrEqual(slope, -3.5, "time convergence of the DIRK_54 method is not reached.");

Markdown("Note that the lower limit (lower plateau) of the error plots looks different, depending \n- whether we compare against the finest solution (aka. experimental error, \"Exp Error\" in plot),\n- or we compare against the \"real\" exact solution (\"Exact Error\" in plot).\n\nFro finer time-steps, the experimental error is reducing further and further,\nthe lower plateau is the floating-point accuracy limit of the `double` data type.\nThe exact error hits its lower plateau at a much higher level,\nwhere the accuracy limit by the DG polynomial degree and the spatial accuracy is reached.\nI.e., using a finer resolution and/or higher DG degree will bring the lower limit of the red curve further down. \nThe blue and red curve are not affected by the spatial resolution - one would have to \nuse increased floating-point accuracy (not feasible for BoSSS) to get this limit lower.");

BoSSSshell.End();

// fba:definition-start cell-8
class Laplace : BoSSS.Solution.NSECommon.SIPLaplace {

    public Laplace() : base(1.4, "u") { } // override the constuctor; 
    //                                       The factor 1.4 is a constant "safty factor" multiper for the penalty parameter.
    //                                       The base implementation takes care about all other penalty factor dependencies, 
    //                                       i.e. dependence of the penatly factor on local cell size, DG polynomial degree and cell shape.
    //                                       The second argument, "u", is the name of the variable for the `ArgumentOrdering`.


    // Specifies whetherss a specific point (`inp.X`) is either a Dirichlet or a Neumann boundary;
    // Since in our case ther, the entire boundary should be Diriclet, we always return true.
    protected override bool IsDirichlet(ref CommonParamsBnd inp) {
        return true;
    }
    
    // diffusion coefficient
    override public double Nu(double[] x, double[] p, int jCell) {
        return -1.0;
    }

}
// fba:definition-end cell-8
