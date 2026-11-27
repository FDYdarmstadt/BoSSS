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
using System.IO;
using BoSSS.Solution.Tecplot;
using BoSSS.Platform.LinAlg;
using BoSSS.Solution.Timestepping;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("## What's new\r\n\r\n- generating .plt-files for visualization\r\n- implementing a numerical flux\r\n- definition and evaluation of the spatial operator\r\n- explicit time integration\r\n\r\n## Prerequisites\r\n\r\n- projection onto a DG-field\r\n\r\nWithin this tutorial, we are going to implement the scalar transport equation via the definition of a spatial operator and an explicit time integrator. The implementation of the numerical flux is described on the basis of a upwinding scheme. For the visualization of the results, we are generating .plt-files, which can be opened by a viewer of your choice\r\n\r\n## Problem statement\r\nWe are considering the following definition of the scalar transport equation with\r\n$$\r\n\r\n   \\frac{\\partial c}{\\partial t} + \\nabla \\cdot (\\vec{u} c) = 0,\r\n$$\r\nwhere $c = c(x,y,t) \\in \\mathbb{R}$ is the unknown concentration and\r\n$(y,-x)$\r\nis a given velocity field in $\\Omega = [-1, 1] \\times [-1, 1]$. Furthermore, the exact solution is given by\r\n$$\r\n    c_\\text{Exact}(x,y,t) = \\cos(\\cos(t) x - \\sin(t) y) \\quad \\text{ for } (x,y) \\in \\Omega\r\n$$\r\nIn this tutorial we will simulate the evolution of the concentration $c(x,y,t)$.\r\n# 1 Solution within the *BoSSS* framework\r\nWe start a new project");


Markdown("Delete old plots in the current directory if any");

Directory.GetFiles(".", "*.plt").ForEach(file => File.Delete(file));

Markdown("# 2 Projection and visualization\r\n\r\nIn this first section we get to know the plotting tool **Tecplot**, \r\nwhich generates .plt-files of our **DGFields**. \r\nPreviously, we define the exact solution $c_{Exact}(x,y,t)$ and \r\nthe scalar components of the velocity field $\\vec{u}$ as functions:");

// fba:show-definition cell-7
CellBreak();

// fba:show-definition cell-8

Markdown("Next, we need to construct the computational domain, i.e a unit square with one cell.\r\n");

double[] nodes = GenericBlas.Linspace(-1.0, 1.0, 2); 
GridCommons grid = Grid2D.Cartesian2DGrid(nodes, nodes); 

Markdown("We instantiate the **SinglePhaseField** *ch* with a **Basis** of DG-degreee of 2. Then we can project the initial value $c(x,y,0.0)$ onto *ch*.\r\n");

int dgDegree = 2;  
Basis basis = new Basis(grid, dgDegree);  
SinglePhaseField ch = new SinglePhaseField(basis, "ch");  
ch.ProjectField(X => ExactSol.c(X, 0.0));

Markdown("Now, we can export the initial projection in our **Tecplot** format.");

Markdown("One important parameter for visualization is **superSampling**. It is essential for higher order methods since almost all\r\nplotting tools work with piecewise linear interpolations of the data in the vertices. For our\r\ncase, the plot with **superSampling**=0 would just show a constant value! By increasing the\r\nrate of the **superSampling**, we provide more sampling points for the plot tool.\r\n\r\n- This has nothing to do with the computation! Only required for visualization!\r\n- The number of sampling points grows exponentially with the value of\r\n**superSampling**. Never use a value above 5 or 6!\r\n");

uint superSampling = 0;  
Tecplot tecplot    = new Tecplot(grid.GridData, superSampling);
//tecplot.PlotFields( 
//    "plot_tutorial4_superSampling0", 
//    0.0, 
//    ch);
CellBreak();

superSampling = 3;  
tecplot    = new Tecplot(grid.GridData, superSampling); 
//tecplot.PlotFields( 
//    "plot_tutorial4_superSampling3", 
//    0.0, 
//    ch);

Markdown("There should now be two plot-files in your current directory. Those can be opened by any standard viewer for .plt-files.");

Markdown("# 3 Implementation of the (numerical) flux\r\n\r\nBefore we can define the spatial operator for the scalar transport equation, we need to implement the flux for the given problem, i.e. the flux of the divergence operator.\r\n\r\nA flux defines the volume term \r\n(the **flux**) as well as the boundary terms (via the **numerical flux**).\r\nWe derive such a flux from the class **NonlinearFlux** which simplifies the implementation of fluxes in\r\nflux-based formulations. ");

// fba:show-definition cell-20

Markdown("# 4 Definition of a spatial operator\r\n\r\nThe next step is the definition of the spatial operator.");

var spatialTerm = new DifferentialOperator( 
    new string[] { "c" },        // Domain variable 
    new string[] { "div" },      // Co-domain variable
    QuadOrderFunc.NonLinear(2)); // Order of integration

Markdown("The name of the **domain variable** must be the same used in **ArgumentOrdering**\r\nin the definition of the flux, i.e **ScalarTransportFlux**.\r\nThe name of the **co-domain variable** is arbitrary and is used when the \r\nfluxes are added. In our case, we only have one type of flux.\r\n\r\n\r\n**QuadOrderFunc.NonLinear(int x)** computes the required integration order \r\nfor a non-linear flux. Here, the flux is given by $\\vec{u} c$, where $\\vec{u}$ is linear. \r\n\r\nSo, we have second order terms (flux times the ansatz functions), i.e the required\r\norder is **2*dgDegree+1** ");

Markdown("We add the flux of the divergence operator to the corresponding equation component, identified by the \r\n**co-domain variable**,");

spatialTerm.EquationComponents["div"].Add(new ScalarTransportFlux());

Markdown("and finalize the definition of the operator");

spatialTerm.Commit();

Markdown("# 5 Time integration\r\n\r\nFinally, we have to specify a time stepping scheme to solve the time dependent\r\nscalar transport equation. For simplification, we use \r\nthe **ExplicitEuler** scheme, which just needs the **DifferentialOperator** and \r\nthe **DGField** as arguments.");

ExplicitEuler timeStepper = new ExplicitEuler(spatialTerm, ch);

Markdown("We want to perform a full revolution ($t \\in [0, 2\\pi]$) with 24 timesteps.");

double endTime = 2.0 * Math.PI; 
int numberOfTimesteps = 24;

Markdown("Plot the initial data");

tecplot.PlotFields( 
    "plot_tutorial4_0", 
    0.0, 
    ch); 

Markdown("Now, we can start the simulation, where the **timestepper** performs in each iteration one\r\nexplicit euler timestep with the timestep size **dt**");

double dt = endTime / numberOfTimesteps; 
for (int i = 1; i <= numberOfTimesteps; i++) { 
    timeStepper.Perform(dt); 
    tecplot.PlotFields(          // plot each timestep
        "plot_tutorial4_" + i, 
        timeStepper.Time, 
        ch); 
}

Markdown("Furthermore, we can postprocess our simulation data in various ways: For example, \r\nwe can compute the L2-Error at the end of the simulation");

double error = ch.L2Error(X => ExactSol.c(X, timeStepper.Time)); 
Display(error);

Markdown("# 6 Advanced topics \r\nSo far we used the **timestepper** to evaluate the **DifferentialOperator** in order to get \r\nthe current change rate for the explicit Euler scheme. In the next section we will evaluate the operator \r\nin each iteration manually. But first we set the **DGField** back to the initial values and plot\r\n");

ch.ProjectField(X => ExactSol.c(X, 0.0));
tecplot.PlotFields( 
    "plot_tutorial4_advanced_0", 
    0.0, 
    ch);

Markdown("\r\n## Evaluation of the spatial operator\r\nTo evaluate the **DifferentialOperator**, we have to provide a mapping of the DG-coordinates of **ch**.\r\nThis describes a bijective mapping between **local unique indices** and **global unique indices**\r\n");

var mapping = new CoordinateMapping(ch);

Markdown("In other words, it maps the DG-coordinates into one long, one-dimensional **CoordinateVector**\r\n");

var DGCoordinates = new CoordinateVector(mapping);

Markdown("Now, we can create an evaluator of the **DifferentialOperator** for the **DGField** **ch**");

var evaluator = spatialTerm.GetEvaluatorEx(mapping.Fields, null, mapping);

Markdown("In our case this evaluator computes the fluxes of the divergence operator evaluated for the **DGField** **ch**\r\n");

double[] flux = new double[ch.CoordinateVector.Count]; 
evaluator.time = 0.0;
evaluator.Evaluate(1.0, 0.0, flux);

Markdown("After the evaluation the output flux is \r\n>flux = 0.0 $\\cdot$ flux + 1.0 $\\cdot$ spatialTerm(time: 0.0)\r\n\r\nFinally, we can use this kind of **spatial operator** evaluation to implement the explicit Euler scheme manually.   \r\n");

double physTime = 0.0;
for (int i = 1; i <= numberOfTimesteps; i++) { 
    evaluator.time = physTime;
    evaluator.Evaluate(1.0, 0.0, flux);
    DGCoordinates.axpy<double[]>(flux, -dt);
    physTime += dt;
    tecplot.PlotFields(        
        "plot_tutorial4_advanced" + i, 
        physTime, 
        ch); 
}
CellBreak();

double errorExact = ch.L2Error(X => ExactSol.c(X, physTime)); 
Display(errorExact);
CellBreak();

BoSSSshell.End();

// fba:definition-start cell-7
public static class ExactSol {
    public static double c(double[] X, double t) => Math.Cos(Math.Cos(t)*X[0] - Math.Sin(t)*X[1]);
}
// fba:definition-end cell-7

// fba:definition-start cell-8
public static class VelField {
    public static double u(double[] X) => X[1];
    public static double v(double[] X) => -X[0];
}
// fba:definition-end cell-8

// fba:definition-start cell-20
class ScalarTransportFlux : NonlinearFlux {  
 
    /// <ArgumentOrdering> defines on which arguments this flux depends, and in which order. 
    /// Here, we have just one argument (the concentration <c>). The name is arbitrary at this point, but has to be 
    /// referenced when defining the spatial operator (see next section). Since this flux only depends on one
    /// argument, the parameters <U>, <Uin> and <Uout> will have a length of 1 and will contain the
    /// local values of $c$ in the first entry, i.e. <U[0]> in the method <Flux(...)>
    public override IList<string> ArgumentOrdering {  
        get { return new string[] { "c" }; }  
    }  
 
    ///<Flux(...)> defines the volume term. The array <output> (whose length is determined by the
    /// spatial dimension of the problem) has to contain the evaluated <flux> on exit.
    protected override void Flux(double time, double[] x, double[] U, double[] output) {  
        output[0] = VelField.u(x) * U[0];  
        output[1] = VelField.v(x) * U[0];  
    }  
 
    /// <InnerEdgeFlux(...)> defines the <numerical flux> between inner edges. The parameters 
    /// <Uin> and <Uout> contain the value from the <in> and <out> side, respectively, 
    /// where the normal vector <normal> points from <in> to <out>
    protected override double InnerEdgeFlux(double time, double[] x, double[] normal, 
    double[] Uin, double[] Uout, int jEdge) {  
        Vector n              = new Vector(normal);  
        Vector velocityVector = new Vector( VelField.u(x),  VelField.v(x));  
 
        if (velocityVector * n > 0) {  
            return (velocityVector * Uin[0]) * n;  
        } else {  
            return (velocityVector * Uout[0]) * n;  
        }  
    }  
 
    /// <BorderEdgeFlux(...)> defines the <numerical flux> at boundary edges, where only inner values 
    /// (<Uin>) are given. Here, we reuse <InnerEdgeFlux(...)> and the exact solution <cExact> 
    /// to define a suitable boundary condition.
    protected override double BorderEdgeFlux(double time, double[] x, double[] normal, 
                                             byte EdgeTag, double[] Uin, int jEdge) {  
        double[] Uout = new double[] { ExactSol.c(x, time) };  
        return InnerEdgeFlux(time, x, normal, Uin, Uout, jEdge);  
    }  
} 
/// \leftskip=0cm
// fba:definition-end cell-20
