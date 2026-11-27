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
using BoSSS.Platform.LinAlg;
using BoSSS.Solution.Timestepping;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# What's new\r\n\r\n- implementing the Lax-Friedrichs flux\r\n- computation of \"experimental order of convergence\" (EOC)\r\n\r\n\r\n# Prerequisites\r\n\r\n- definition of fluxes, -> chapter  **DifferentialOperator**\r\n- grid generation, -> chapter  **GridInstantiation**\r\n- basics of convergence studies, -> chapter  **GridInstantiation**\r\n\r\nWithin this tutorial the Lax-Friedrichs flux will be implemented as an alternative to the Upwind flux (see chapter **DifferentialOperator**). \r\n For both fluxes a convergence study will be performed and the \"experimental order of convergence\" (EOC) will be computed. \r\nFor the implementation of the Lax-Friedrichs flux and the Upwind flux it is recommended to work through chapter **DifferentialOperator** first \r\n as the definition of fluxes is explained there in more detail. For the second part of the tutorial, \r\n chapter **GridInstantiation** has already taught the basics of doing a convergence study.\r\n\r\n# 1 Problem statement\r\n\r\nAs an examplary problem, we consider the scalar transport equation\r\n>$$\r\n>\\frac{\\delta c}{\\delta t} + \\nabla \\cdot (\\vec{u} c) = 0\r\n>$$\r\nin the domain $\\Omega = [-1, 1] \\times [-1, 1]$, where the concentration $c = c(x,y,t) \\in \\mathbb{R}$ is unknown and the velocity field is given by\r\n>$$\r\n>\\vec{u} = \\begin{pmatrix}\r\n>y\\\\-x\r\n>\\end{pmatrix}\r\n>$$\r\nThe analytical solution for the problem above is given by \r\n>$$\r\n>c_\\text{Exact}(x,y,t) = \\cos(\\cos(t) x - \\sin(t) y) \\quad \\text{ for } (x,y) \\in \\Omega,\r\n>$$\r\nwhich can be used to describe the initial and boundary conditions. \r\n\r\n# 2 Solution within the BoSSS Framework");


Markdown("First, we define functions for the given velocity field and the exact solution");

// fba:show-definition cell-4

Markdown("# 2 Definition of the numerical fluxes# \r\n\r\nBefore implementing the **ScalarTransportFlux** as done in Tutorial 4, we define both fluxes \r\nas functions in terms of the parameters **Uin**, **Uout**, the normal vector **n** and the\r\n**velocityVector**. Recalling the Upwind flux, the corresponding flux function is defined as");

Func<double, double, Vector, Vector, double> upwindFlux =     
    delegate(double Uin, double Uout, Vector n, Vector velocityVector) {     
 
        if (velocityVector * n > 0) {     
            return (velocityVector * Uin) * n;     
        } else {     
           return (velocityVector * Uout) * n;     
        }     
    };

Markdown("The second flux we are considering now, is the Lax-Friedrichs flux\r\n$$\r\n\\hat{f}(c_h^-, c_h^+, \\vec{u} \\cdot \\vec{n}) = \\overline{\\vec{u} \\, c_h} \\cdot \\vec{n} + \\frac{C}{2} \\lbrack \\lbrack {c_h} \\rbrack \\rbrack.\r\n$$\r\nThe constant $C \\in \\mathbb{R}^+$ has to be sufficiently large in order to guarantee the stability of the \r\nnumerical scheme. We choose \r\n$$\r\nC = \\max \\vert{\\vec{u} \\cdot \\vec{n}}\\vert = 1\r\n$$\r\nfor the given problem.");

double C = 0.3;     
 
Func<double, double, Vector, Vector, double> laxFriedrichsFlux =     
    delegate(double Uin, double Uout, Vector n, Vector velocityVector) {     
 
        return 0.5 * (Uin + Uout) * velocityVector * n - C * (Uout - Uin);     
    };

Markdown("For the implementation of the **ScalarTransportFlux** we want to generate \r\ninstances by the definition of the **numericalFlux**. \r\n\r\nTherefore a new constructor is implemented \r\nand the implementation of **InnerEdgeFlux** is rewritten in terms of the **numericalFlux**.");

// fba:show-definition cell-10

Markdown("For both numerical fluxes we define a **DifferentialOperator** that uses the corresponding flux to compute div(...)");

var upwindOperator = new DifferentialOperator(     
    new string[] { "ch" },     
    new string[] { "div" },     
    QuadOrderFunc.NonLinear(2));
CellBreak();

upwindOperator.EquationComponents["div"].Add(     
    new ScalarTransportFlux(upwindFlux));
CellBreak();

upwindOperator.Commit();
CellBreak();

var laxFriedrichsOperator = new DifferentialOperator(     
    new string[] { "ch" },     
    new string[] { "div" },     
    QuadOrderFunc.NonLinear(2));
CellBreak();

laxFriedrichsOperator.EquationComponents["div"].Add(     
    new ScalarTransportFlux(laxFriedrichsFlux));
CellBreak();

laxFriedrichsOperator.Commit();

Markdown("\r\n# 3 Convergence study\r\n\r\nIn the following a convergence study for the discretization error will be performed on grids \r\nwith $2\\times2$, $4\\times4$, $8\\times8$ and $16\\times16$ cells.\r\n\r\nThe error at $t = \\pi /4$\r\nwill be investigated for the polynomial degrees $p = 0, \\ldots, 3$ of the ansatzfunctions. \r\n\r\nThe study will be done for both numerical fluxes.\r\n\r\nWe start by defining a series of nested grids for the convergence study\r\n");

int[] numbersOfCells = new int[] { 2, 4, 8, 16 };
CellBreak();

GridData[] grids = new GridData[numbersOfCells.Length];
CellBreak();

for (int i = 0; i < numbersOfCells.Length; i++) {     
 
    double[] nodes = GenericBlas.Linspace(-1.0, 1.0, numbersOfCells[i] + 1);     
 
    GridCommons grid = Grid2D.Cartesian2DGrid(nodes, nodes);     
 
    grids[i] = new GridData(grid);     
}

Markdown("Then, a **SinglePhaseField** is defined for each polynomial degree on each grid.\r\nThe initial value is projected on each field.");

int[] dgDegrees = new int[] { 0, 1, 2, 3 };
CellBreak();

SinglePhaseField[,] fields =      
    new SinglePhaseField[dgDegrees.Length, numbersOfCells.Length];
CellBreak();

for (int i = 0; i < dgDegrees.Length; i++) {     
    for (int j = 0; j < numbersOfCells.Length; j++) {     
 
        Basis basis = new Basis(grids[j], dgDegrees[i]);     
        fields[i, j] = new SinglePhaseField(     
                              basis, "ch_" + dgDegrees[i] + "_" + grids[j]);     
        fields[i, j].ProjectField(X => MyGlobals.cExact(X, 0.0));     
    }     
}

Markdown("Since the error at a fourth revolution is considered, the initial concentration has to be simulated until \r\n$\\textbf{endTime} = \\pi / 4$. For the timestepping we are using the classical fourth order Runge-Kutta scheme. \r\n\r\nThe timestep size should be chosen small enough in order to reduce the **temporal** error,\r\nso that the **spatial** error dominates for the convergence study.");

double endTime        = Math.PI / 4.0;     
int numberOfTimesteps = 100;     
double dt             = endTime / numberOfTimesteps;

Markdown("A **MultidimensionalArray** is a special double array that enables **shallow** resizing and data\r\nextraction. For example, sub-arrays can be extracted without needing to copy the entries of\r\nthe **MultidimensionalArray**. BoSSS makes extensive use of this class because this is crucial\r\nfor the performance.\r\nHere, we create a three-dimensional array, where the first index corresponds to the flux\r\nfunction, the second to the DG degree and the third to the number of cells.");

MultidimensionalArray errors =      
    MultidimensionalArray.Create(2, dgDegrees.Length, grids.Length);
CellBreak();

for (int i = 0; i < dgDegrees.Length; i++) {     
    for (int j = 0; j < numbersOfCells.Length; j++) {     
 
        // Clones an object and casts it to the type of the original object  
        // at the same time.  
        SinglePhaseField c = fields[i, j].CloneAs();     
 
        // Instantiate the timestepper (classical Runge-Kutta scheme)     
        // for the evolution of the concentration c with Upwind flux     
        RungeKutta timeStepper = new RungeKutta(     
            RungeKutta.RungeKuttaSchemes.RungeKutta1901,     
            upwindOperator, c);     
 
        // Integrate in time for each timestep     
        for (int k = 0; k < numberOfTimesteps; k++) {     
            timeStepper.Perform(dt);     
        }     
 
        // Compute the error w.r.t. analytical solution     
        errors[0, i, j] = c.L2Error(X => MyGlobals.cExact(X, endTime));     
 
        // Simulate with the Lax-Friedrichs flux     
        c = fields[i, j].CloneAs();     
        timeStepper = new RungeKutta(     
                             RungeKutta.RungeKuttaSchemes.RungeKutta1901,      
                             laxFriedrichsOperator, c);     
        for (int k = 0; k < numberOfTimesteps; k++) {     
            timeStepper.Perform(dt);     
        }     
        errors[1, i, j] = c.L2Error(X => MyGlobals.cExact(X, endTime));     
    }     
}

Markdown("\r\n# 4 Plotting results\r\n\r\nFor the convergence plots the error is plotted over the mesh size, \r\nwhere the coarsest grid size is defined as size = 1.\r\n");

var sizes = numbersOfCells.Select(s => 2.0 / s).ToArray();

Markdown("First, we are looking at the convergence plot of the Upwind flux. \r\nTherefore, an instance of Gnuplot has to be generated.");

var gpUpwind = new Gnuplot();     
gpUpwind.SetYRange(Math.Pow(10,-7), Math.Pow(10,0));
CellBreak();

for (int i = 0; i < dgDegrees.Length; i++) {     
 
    /// Here, we use the shallow extraction features of    
    /// \code{MultidimensionalArray} mentioned above.   
    /// The command \code{ExtractSubArrayShallow(0, i, -1)}    
    /// is roughly equivalent to writing "errors[0, i, :]" in Matlab   
    var errorsForDegree = errors.ExtractSubArrayShallow(0, i, -1).To1DArray();     
 
    // some formatting of the plot data for the convergence study      
    PlotFormat format = new PlotFormat(lineColor: (LineColors)(i+1),     
                                       Style: Styles.LinesPoints,       
                                       pointType: PointTypes.Diamond,       
                                       pointSize: 2.0);     
 
    // Create log-log plot mesh size vs. error for dgDegrees[i]    
    gpUpwind.PlotLogXLogY(sizes, errorsForDegree,      
                          "Upwind, order " + dgDegrees[i], format);     
}
CellBreak();

Display(gpUpwind.PlotNow()); // perform the plotting

Markdown("The convergence plot is also done for the Lax-Friedrichs flux.");

var gpLaxFriedrichs = new Gnuplot();     
gpLaxFriedrichs.SetYRange(Math.Pow(10,-7), Math.Pow(10,0));
CellBreak();

for (int i = 0; i < dgDegrees.Length; i++) {     
 
    var errorsForDegree = errors.ExtractSubArrayShallow(1, i, -1).To1DArray();     
 
    PlotFormat format = new PlotFormat(lineColor: (LineColors)(i+1),     
                                       Style: Styles.LinesPoints,       
                                       pointType: PointTypes.Diamond,       
                                       pointSize: 2.0);     
 
    gpLaxFriedrichs.PlotLogXLogY(sizes, errorsForDegree,      
                                 "LaxFriedrichs, order " + dgDegrees[i],      
                                 format);     
}
CellBreak();

Display(gpLaxFriedrichs.PlotNow());

Markdown("\r\n# 5 Linear regression by ordinary least squares\r\n\r\nFor the determination of the experimental order of convergence (EOC) the linear regression is used \r\nto compute the slope of the line in the log-log plot. In the following, the ordinary least squares method \r\nis implemented to estimate the regression coefficient of the slope for given sets of x- and y-values.");

Func<double[], double[], double> slope =      
    delegate(double[] xValues, double[] yValues) {     
 
    if (xValues.Length != yValues.Length) {     
        throw new ArgumentException();     
    }     
 
    xValues = xValues.Select(s => Math.Log10(s)).ToArray();     
    yValues = yValues.Select(s => Math.Log10(s)).ToArray();     
 
    double xAverage = xValues.Sum() / xValues.Length;     
    double yAverage = yValues.Sum() / yValues.Length;     
 
    double v1 = 0.0;     
    double v2 = 0.0;     
 
    // Computation of the regression coefficient for the slope     
    for (int i = 0; i < yValues.Length; i++) {     
        v1 += (xValues[i] - xAverage) * (yValues[i] - yAverage);     
        v2 += Math.Pow(xValues[i] - xAverage, 2);     
    }     
    return v1 / v2;     
};

Markdown("Verification that the slope is computed correctly     ");

Display(Math.Abs(slope(sizes, new double[] { 64.0, 16.0, 4.0, 1.0 }) - 2.0) < 1e-14);

Markdown("The experimental orders of convergence (EOC) are computed for both fluxes \r\nfor each polynomial degree of the ansatzfunctions");

for (int i = 0; i < dgDegrees.Length; i++) {     
 
    Console.WriteLine();     
 
    var errorsForDegree = errors.ExtractSubArrayShallow(0, i, -1).To1DArray();     
 
    Console.WriteLine(     
        "Upwind flux, order {0}:\t\t {1:F2}", i,      
        slope(sizes, errorsForDegree));     
 
    errorsForDegree = errors.ExtractSubArrayShallow(1, i, -1).To1DArray();     
 
    Console.WriteLine(     
        "Lax-Friedrichs flux, order {0}:\t {1:F2}", i,     
        slope(sizes, errorsForDegree));     
}
CellBreak();

BoSSSshell.End();

// fba:definition-start cell-4
public static class MyGlobals {
    public static double u(double[] X) => X[1];
    public static double v(double[] X) => -X[0];
    public static double cExact(double[] X, double t) => Math.Cos(Math.Cos(t)*X[0] - Math.Sin(t)*X[1]);
}
// fba:definition-end cell-4

// fba:definition-start cell-10
class ScalarTransportFlux : NonlinearFlux {     
 
    private Func<double, double, Vector, Vector, double> numericalFlux;     
 
    // Provides instances of this class with a specific flux implementation     
    public ScalarTransportFlux(     
        Func<double, double, Vector, Vector, double> numericalFlux) {     
 
        this.numericalFlux = numericalFlux;     
    }     
 
    public override IList<string> ArgumentOrdering {     
        get { return new string[] { "ch" }; }     
    }     
 
    protected override void Flux(     
        double time, double[] x, double[] U, double[] output) {     
 
        output[0] = MyGlobals.u(x) * U[0];     
        output[1] = MyGlobals.v(x) * U[0];     
    }     
 
    // Makes use of the flux implementation supplied in the constructor     
    protected override double InnerEdgeFlux(     
        double time, double[] x, double[] normal,      
        double[] Uin, double[] Uout, int jEdge) {     
 
        Vector n              = new Vector(normal);     
        Vector velocityVector = new Vector(MyGlobals.u(x), MyGlobals.v(x));     
 
        return numericalFlux(Uin[0], Uout[0], n, velocityVector);     
    }     
 
    protected override double BorderEdgeFlux(     
        double time, double[] x, double[] normal, byte EdgeTag,     
        double[] Uin, int jEdge) {     
 
        double[] Uout = new double[] { MyGlobals.cExact(x, time) };     
 
        return InnerEdgeFlux(time, x, normal, Uin, Uout, jEdge);     
    }     
}
// fba:definition-end cell-10
