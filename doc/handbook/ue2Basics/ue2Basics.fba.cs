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
using NUnit.Framework;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# DG Basics: Projection and Approximation Properties ");

Markdown("## What's new\n\n- Creating numerical grids\n- Projecting functions onto the DG space and further evaluation\n- Performing a hp-convergence study\n");

Markdown("### Prerequisites\n\nNo **BoSSS** specific prerequisites are needed to complete this tutorial.\n");

Markdown("## Problem statement\n\nFirst, we define two functions:\n$g_1$ is continuous, $g_2$ has a discontinuity at $x = \\pi$ in the first derivative\n\n$$ g_1(x) := \\sin(x), $$\n$$g_2(x) := \\vert \\sin(x) \\vert ,$$\n\nThe function argument is a vector $x \\in R^n$, consisting only of one entry \nsince we are working in a one dimensional space. \n\n**BoSSS** however supports 1D, 2D and 3D, so the spatial coordinate \nis a general vector.\n");

Markdown("\n## Solution within the BoSSS framework");

Markdown("Note: \n1. This tutorial can be found in the source code repository as asd `ue2Basics.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");


Markdown("### Plotting the functions\n\n First, we plot the functions that are defined above over the interval $(0 ,2 \\pi)$ with \n1000 sampling points using a Gnuplot-object.");

Func<double[],double> g1 = (X => Math.Sin(X[0]));          
// continuous, smooth         
Func<double[],double> g2 = (X => Math.Abs(Math.Sin(X[0])));          
// continuous, non-smooth

Markdown("We define equidistant sampling points...");

double[] x = GenericBlas.Linspace(0, 2.0*Math.PI, 1000);

Markdown("...and compute the function values. In the loop, we have to convert the scalar **x[i]** into an array\nwith one element, since $g_1$ has to be feed with arrays.");

double[] g1_values = new double[x.Length];
for(int i = 0; i < x.Length; i++) {
    g1_values[i] = g1(new[] { x[i]} );
}
CellBreak();

/// Instead of loops, we can also use Linq-functions:
double[] g2_values = x.Select(x => g2(new []{ x })).ToArray();

Markdown("For now, we are using the simple plotting interface, which supports\nMatlab-Style format specifiers and color names. \n\n(More advanced plots can be produced with **Plot2Ddata** and/or **Gnuplot** classes)\n\n>## Note\n>In order to obtain an output for the plot or any other command, there must not be a semicolon **;** \n> at the end of the line! ");

Display(Plot(X1:x, Y1:g1_values, Name1:"function g1", Format1:"--red",
     X2:x, Y2:g2_values, Name2:"function g2", Format2:"-.blue"));

Markdown("Next, we create a grid which has a cell boundary exactly at the position of\nthe discontinuity of $g_2$.");

var Nodes1 = new double[] {0, 2, Math.PI, 4.5, 2*Math.PI };         
var Grid1 = Grid1D.LineGrid(Nodes1);

Markdown("We can get the total number of cells by using the following command:");

Display(Grid1.NumberOfCells);

Markdown("The recently created grid-object is not directly usable because it contains only the nodes of the grid. \n\nWe have to create a **GridData**-object which provides all necessary transformation metrics, etc. .\n");

var gdata1 = new GridData(Grid1);

Markdown("### Projection onto the DG space\nAt this point, we are able to create the so-called ***DG fields*** to approximate ***$g_1$***\non ***grid1***. \n\nTherefore, we project ***$g_1$*** onto ***grid1*** using polynomial orders\nof $p=2$ and $p=8$.\n");

var g1_grid1_p2 = new SinglePhaseField(new Basis(gdata1, 2), "g1 with p2 at Grid 1");      
g1_grid1_p2.ProjectField(g1);
CellBreak();

var g1_grid1_p8 = new SinglePhaseField(new Basis(gdata1, 8), "g1 with p8 at Grid 1");         
g1_grid1_p8.ProjectField(g1);

Markdown("Now, let us plot the projected solution for $p=2$. \n\nBy using the upsampling parameter, we can determine \nthe amount of sampling points per cell.\n");

var upsampling = 20;
CellBreak();

var gp1 = new Gnuplot();
CellBreak();

gp1.PlotField(g1_grid1_p2,          
    new PlotFormat(lineColor: (LineColors)(1)),
    upsampling);
CellBreak();

Display(gp1.PlotNow()); // shows the plot

Markdown("### Computing the $L^2$-error\n Next, we learn how to compute the $L^2$-error for both approximations of $g_1$ with different polynomial degrees:\n");

Display(g1_grid1_p2.L2Error(g1));
CellBreak();

Display(g1_grid1_p8.L2Error(g1));

Markdown("### Plotting the point-wise error\n\nNow, we plot the point-wise error for the approximation of $g_1$ \non **grid1** with a polynomial degree of 8.");

int K = 20; // number of points per cell         
var gp2 = new Gnuplot();         
gp2.PlotLogError(g1_grid1_p8, g1, "g1 with p8 at Grid 1", 20,          
    new PlotFormat(lineColor: (LineColors)(1)));         
Display(gp2.PlotNow());

Markdown("### Decay behavior of the DG modes for smooth and non-smooth functions\nWe investigate the decay behavior of the DG modes for smooth and non-smooth \nfunctions. \n\nFor this purpose, we create a second grid which has the\ndiscontinuity of $g_2$ within a cell and project $g_2$ onto this grid\nlike mentioned above.\n");

var Nodes2      = new double[] {0, 2, 4.5, 2*Math.PI };         
var Grid2       = Grid1D.LineGrid(Nodes2);         
var gdata2      = new GridData(Grid2);         
var g2_grid2_p8 = new SinglePhaseField(new Basis(gdata2, 8), "g2_p8 at Grid2");         
g2_grid2_p8.ProjectField(g2);

Markdown("The cell coordinates can be extracted by using the **Coordinates** parameter.");

double[] cell1 = g2_grid2_p8.Coordinates.GetRow(1);          
    // coord. in cell 1 (with kink)
CellBreak();

double[] cell0 = g2_grid2_p8.Coordinates.GetRow(0);          
    // coord. in cell 0 (smooth)
CellBreak();

double[] cell2 = g2_grid2_p8.Coordinates.GetRow(2);          
    // coord. in cell 2 (smooth)

Markdown("Only the absolute value shall be plotted. We use a for-loop to replace the data in \n**cell0**, **cell1** and **cell2** by their absolute values.\n");

for(int i = 0; i < cell0.Length; i++) {         
    cell0[i] = Math.Abs(cell0[i]);         
    cell1[i] = Math.Abs(cell1[i]);         
    cell2[i] = Math.Abs(cell2[i]);         
 }
CellBreak();

Display(Plot(X1:null, Y1:cell1, Name1:"disc. cell", Format1:"*-magenta",
     X2:null, Y2:cell0, Name2:"cell0",      Format2:"o-blue",
     X3:null, Y3:cell2, Name3:"cell2",      Format3:"o-red"));

Markdown("#### Note\nUsing a shortcut for the for-loop above, the absolute values in **cell0**\ncan also be stored using the following command:");

double[] cell0Heun = g2_grid2_p8.Coordinates.GetRow(0)         
    .Select(d => Math.Abs(d)).ToArray();

Markdown("Now, we would like to plot the logarithm (use **Math.Log10(...)**) of the absolute\nvalues of the DG coordinates.");

Display(Plot(X1:null, Y1:cell1, Name1:"disc. cell", Format1:"*-magenta",
     X2:null, Y2:cell0Heun, Name2:"cell0Heun",      Format2:"o-blue",
     X3:null, Y3:cell2, Name3:"cell2",      Format3:"o-red",
     logY:true));

Markdown("### Convergence study\nIn this section, we learn how to perform a convergence study for $g_2$\nfor two different sequences of grid resolutions and different polynomial\norders. \n\nTherefore, we define two different sequences of grid resolutions:\n");

int[][] ResSeq = new int[2][];

Markdown("Grid resolutions so that the kink in **g2** is located at a cell boundary:");

ResSeq[0] = new int[] { 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048 };

Markdown("Grid resolutions so that the kink in **g2** is located within a cell:");

ResSeq[1] = new int[] { 3, 7, 15, 31, 63, 127, 255, 511, 1023, 2047 };

Markdown("We save our errors into a multidimensional array by looping over \n\n- the resolution sequence\n- the polynomial order\n- the resolution");

var Errors = MultidimensionalArray.Create(2, 5, ResSeq[0].Length);
CellBreak();

for(int i = 0; i < 2; i++) { // loop over the resolution sequence         
    for(int p = 0; p <= 4; p++) { // loop over polynomial orders         
        for(int k = 0; k < ResSeq[i].Length; k++) { // loop over different resolutions        
 
            Console.Write("polynomial order {1}"+         
            ",\tResolution {0}... ", ResSeq[i][k], p);         
 
            var grid  = Grid1D.LineGrid(GenericBlas.Linspace(0,         
            2.0*Math.PI, ResSeq[i][k] + 1));           
                 // number of nodes == number of cells + 1         
 
            var gData = new GridData(grid);         
 
            var g2_h  = new SinglePhaseField(new Basis(gData, p));         
 
            g2_h.ProjectField(g2);         
 
            Errors[i,p,k] = g2_h.L2Error(g2);         
 
            Console.WriteLine("\tdone: L2 error is {0:0.###e-00}.", Errors[i,p,k]);         
        }         
    }         
 }
CellBreak();

/// NUnit test (few random tests)
Assert.LessOrEqual(Errors[1,4,9],8E-06);       
Assert.LessOrEqual(Errors[1,3,9],7.5E-06);       
Assert.LessOrEqual(Errors[1,2,9],2E-05);       
Assert.LessOrEqual(Errors[1,1,9],2E-05);       
Assert.LessOrEqual(Errors[0,3,9],1E-12);       
Assert.LessOrEqual(Errors[0,3,9],1E-12);       
Assert.LessOrEqual(Errors[1,4,0],0.25);       
Assert.LessOrEqual(Errors[0,0,0],0.2);       
Assert.LessOrEqual(Errors[0,3,0],1E-03);

Markdown("We plot the error for the grids which have the kink at the cell boundary,\nthere we reach spectral convergence:");

var hValues = ResSeq[0].Select(J => Math.PI*2.0/J);
Display(Plot(X1:hValues, Y1:Errors.ExtractSubArrayShallow(0,0,-1).To1DArray(),
     Name1:"grid1,p0", Format1:"o-red",
     X2:hValues, Y2:Errors.ExtractSubArrayShallow(0,1,-1).To1DArray(),
     Name2:"grid1,p1", Format2:"o-blue",
     X3:hValues, Y3:Errors.ExtractSubArrayShallow(0,2,-1).To1DArray(),
     Name3:"grid1,p2", Format3:"o-green",
     X4:hValues, Y4:Errors.ExtractSubArrayShallow(0,3,-1).To1DArray(),
     Name4:"grid1,p3", Format4:"o-magenta",
     X5:hValues, Y5:Errors.ExtractSubArrayShallow(0,4,-1).To1DArray(),
     Name5:"grid1,p4", Format5:"o-orange",
     logX:true, logY:true));

Markdown("Now we plot the error for the grids which have the kink within a cell;\ndue to the low regularity, the convergence of the DG method\ndegenerates:");

var hValuesFine = ResSeq[0].Select(J => Math.PI*2.0/J);
Display(Plot(X1:hValuesFine, Y1:Errors.ExtractSubArrayShallow(1,0,-1).To1DArray(),
     Name1:"grid1,p0", Format1:"o-red",
     X2:hValuesFine, Y2:Errors.ExtractSubArrayShallow(1,1,-1).To1DArray(),
     Name2:"grid1,p1", Format2:"o-blue",
     X3:hValuesFine, Y3:Errors.ExtractSubArrayShallow(1,2,-1).To1DArray(),
     Name3:"grid1,p2", Format3:"o-green",
     X4:hValuesFine, Y4:Errors.ExtractSubArrayShallow(1,3,-1).To1DArray(),
     Name4:"grid1,p3", Format4:"o-magenta",
     X5:hValuesFine, Y5:Errors.ExtractSubArrayShallow(1,4,-1).To1DArray(),
     Name5:"grid1,p4", Format5:"o-orange",
     logX:true, logY:true));

Markdown("## Where to go from here? (Further Reading)\nThis tutorial addressed the very basics of setting up a **BoSSS~application**, namely grid instantiation, the $L^2$-projection of functions onto the DG space and performing a spatial convergence study. Where do you go from here? We recommend that you continue with other relevant basics as provided in the tutorials dealing with the creation of a spatial operator, explicit time integration and the implementation of numerical fluxes.");

BoSSSshell.End();
