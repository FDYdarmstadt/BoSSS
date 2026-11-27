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
using CNS;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Introduction to Compressible Navier Stokes Solver (CNS)\n\n## What's new\n\n- running a simple simulation with the CNS solver\n- the important input data to solve the Euler equations\n- generating a simple mesh by using the \\BoSSS{} internal mesher\n- the post-processing of the data, i.e. visualization in Paraview or VisIt\n\n## Prerequisites\n\n- the ***BoSSS** framework\n- a visualization tool, e.g ***Paraview*** or ***VisIt***\n- the knowledge of how to setup a database for ***BoSSS***\n\n");

Markdown("\n## Problem statement\nWe only briefly describe the non dimensional Euler equations in 2D\n>$$\\frac{\\partial}{\\partial t}\\vec{U}+\\frac{\\partial}{\\partial x_j}\\vec{F}^c_j(U)= 0,$$\nwhere $\\vec{U}$ are the conserved flow variables and $\\vec{F}^c_x$  are the convective fluxes, i.e.\n>$$\\vec{U} = \n\\begin{pmatrix}  \n  \\rho \\\\\n  \\rho u_i \\\\\n  \\rho E\n\\end{pmatrix} , \\quad \\textrm{and} \\quad \\vec{F}^c_i = \\begin{pmatrix}\n  \\rho u_i\\\\\n  \\rho u_i u_j + \\frac{1}{\\gamma \\textit{Mach}^2}p \\delta_{ij}\\\\\n  u_j (\\rho E+p)\n\\end{pmatrix}.$$\n");

Markdown("\n### Note:\n\nIn our non dimensional equations, we introduce $\\textit{Mach}$. \n\nThese Quick Start tutorials are aimed to show some of the main features of the compressible flow \nsolver (**Compressible Navier-Stokes (CNS)**) in the **BoSSS** framework.\n\nNote, that **BoSSS** uses a C\\# code based input data and interprets these in \nthe ***REPL*** fashion. \n\nThis gives us more flexibility in the way how we can start a \nsimulation. \n\nWe can have the traditional way of defining an input file, where we define all \nimportant parameters in C\\# code, or we can also use some predefined functions in the framework \nto generate our input data and manipulate them interactively in the **BoSSSpad**.\n\nAs an example, we will simulate the well known isentropic vortex for the Euler equations. \n");

Markdown("\n## Isentropic vortex\n\n### Note\n1. This tutorial can be found in the source code repository as as `IsentropicVortex.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, \n   you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");


Markdown("We start with creating a database and loading the namespace.");

/// We create, resp. open a \BoSSS database:
var myDatabase = CreateTempDatabase();
CellBreak();

Display(typeof(CNS.CNSProgram).Assembly.Location);

Markdown("In BoSSS, every solver requires a so-called **Control Object** at startup.\nThis is (an instance of) a special class, for each solver which contains all solver settings.\nFor the `CNS`-solver used in this example, the respective control object class is `CNSControl`.\nThe class `ControlExamples` provides some predefined control sets for \ndifferent typical test cases, i.a. the isentropic vortex. \n\nA control object can be passed in different ways:\n- when executing the solver form command line, it can be passes as a file;\n  This can be eiter a C#-script or a JSON-serialization of the control-object.\n  The respective command-line is `CNS.exe --control path-to-controle-file`.\n- also at command line, obe might pass the reference to an internal function: E.g. \n  `CNS.exe --control 'cs:CNS.ControlExamples_Subsonic.IsentropicVortex( ...further-args... )'`.\n- In this example, the solver is launched directly from within BoSSSpad, so no file is required.\n  Instead, the control object is instaniated and configured directly and passed to a solver\n\nFor the isentropic vortex, you have to specify \n\n- path to a database (here: EMPTY path)\n- number of cells in each direction (here: 20)\n- DG order (here: 2)\n- advection velocity of the vortex (here: 1.0)\n");

// use the predsefined IsentropicVortex example as a foundation for a control object
int noOfCellsPerDirection = 20;       
var c = ControlExamples_Subsonic.IsentropicVortex(myDatabase.Path,      
                                         noOfCellsPerDirection,2,1.0);
c.savetodb = true;       

Markdown("Now, we have a set of input data stored in our variable **c** and we \ncan have a look at different parameters directly via \\code{BoSSSpad}.\n\n### How to define/change input data\n\nIn this section we will walk you through the most important parameters for \nrunning the test case.\n\nWe start with the grid and use the ability of **BoSSS**\nto generate simple grids with its own mesh generator. \n\nOnce we start the simulation, the control object **c** is parsed and the grid defined by the **GridFunc**\nis generated on the fly and stored in the database. Here, we defined a \n**delegate** function which returns a uniform cartesian grid.\n\nFirst, we have to define a 1-D array, which spans from -10 to 10 and is divided into the number \nof cells, which we previously set to **int noOfCellsPerDirection = 20**. \n\nThe function **Grid2D.Cartesian2DGrid** generates a\nuniform 2-D grid out of this array by using it for x and y direction\nAdditionally we specify periodic boundary conditions in x and y direction\nby setting \n>**periodicX: true** and **periodicY: true**. ");

c.GridFunc = delegate {       
   double[] nodes = GenericBlas.Linspace(-10, 10, noOfCellsPerDirection + 1);       
   var grid = Grid2D.Cartesian2DGrid(nodes, nodes,       
                                     periodicX: true, periodicY: true);       
   return grid;       
};

Markdown("The **CNS solver** is able to solve the Euler and the compressible Navier-Stokes equations. By setting");

Display(c.ActiveOperators);

Markdown("we only use the convective fluxes, i.e the Euler equations, and set it to");

Display(c.ConvectiveFluxType);

Markdown("Note: here, *Optimized* means, that this is the HLLC flux should be used, but implemented in an performance-optimized version.");

Markdown("### Further Settings: \n\n\n\nAs initial conditions, we choose the analytical solution, which can be found in various publications, e.g. Hu (2006).\n\nThe Mach number is set in the following:");

Display(c.MachNumber);

Markdown("Further, we have to define a **simulation time**, i.e");

Display(c.Endtime);

Markdown("Finally, we need a **time stepping scheme**");

Display(c.ExplicitScheme);

Markdown("...of **order**...");

Display(c.ExplicitOrder);

Markdown("...to run the simulation.");

Markdown("These are all predefined input values, which were set by calling **ControlExamples_Subsonic.IsentropicVortex(...)**.\n\nSince we are in the interactive mode, we can change them directly.\n\nFor example, we can reduce the order of our **timestepping scheme** to 3, \n\nbecause we only use DG order 2:");

c.ExplicitOrder = 3;      
Display(c.ExplicitOrder);

Markdown("Or we can change the **Mach number** to");

c.MachNumber = 0.7;    
Display(c.MachNumber);

Markdown("## Run a simulation\nWe adjusted our input values and now we can run a simulation.\n\nIn the interactive mode, we can simply call `Run()` on the control\nobject, which will execute the solver.\nThis is not the typicall way of running a solver in BoSSS, and only appropriate for small computations\nwhich obly take seconds or minutes; it also does not allow parallel execution.\nFor more complex simulations, one can use the *Workflow Mamagement* (see respective tutorial)\nto run the computation outside of the Jupyter notebook, either in a (parallel) background process\nand even on other computers/servers, resp. HPC (High Performance Computing) clusters. ");

c.PrintInterval = 5;
var SI          = c.Run();

Markdown("The **Run()** command finally returns a session info, which carries some\nbasic information on the solver run (mainly where ist was stored).");

Display(SI);

Markdown("## Execution in Console mode\nWe can also run this simulation in the *traditional* way, which most\nof you are familiar with from other academical codes. \n\nWe define an input file, which is nothing else than the above C\\# code. \n\nWe can run it by calling\n>**CNS.exe -c IsentropicVortex.cs**. \n\nYou can find the input file in \n*ControlExamples folder* in the doc directory.");

Markdown("## Postprocessing\n\nWe saved our data in the database and lastly we want to postprocess it, \ni.e visualize the individual fields like density, momentum or pressure.\n\n### Note: \n\nIf you have run the simulation in the console mode, you now have to start \nthe **BoSSSpad**.\n\nIn our example, we find the corresponding session in our first database as first session");

//myDatabase.Sessions.First();

Markdown("To convert data to the Tecplot format, we just need to export it (in order to run the command delete the comment)");

//myDatabase.Sessions.First().Export().Do()

Markdown("We can open the folder directly by using (works only in **BoSSSPad**)");

//myDatabase.Sessions.First().Export().Do()

Markdown("... where we find the files with our data.\n\nFor more information about our databases and useful commands for postprocessing,\nwe refer to our tutorials about the database and the database command overview.");

BoSSSshell.End();
