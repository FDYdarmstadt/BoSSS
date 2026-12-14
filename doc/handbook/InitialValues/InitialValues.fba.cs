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
using ilPSP.Connectors.Matlab;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("\n# Introduction\n");


Markdown("# Note: \n- Setting Boundary values and initial values is similar; \n- For most solvers, inital and boundary values are set the same way;\n- We will use the incompressible solver as an example:");

Markdown("Create a control object:");

var C = new XNSE_Control();

Markdown("\n# 1 From Formulas\nIf the Formula is simple enough to be represented by C\\# code,\nit can be embedded in the control file.\n\nHowever, the code bust be put into a string, since it is not \npossible to serialize classes/objects from the notebook\ninto a control object:");

string code =  
 "static class MyInitialValue {" // class must be static!
 
    // Warning: static constants are allowed,
    // but any changes outside of the current text box in BoSSSpad
    // will not be recorded for the code that is passed to the solver.
+ " public static double alpha = 0.7;"
 
    // a method, which should be used for an initial value,
    // must be static!
+ " public static double VelocityX(double[] X, double t) {"
+ "    double x = X[0];"
+ "    double y = X[1];"
+ "   return Math.Sin(x*y*alpha);"
+ " }"  
+ "}";
CellBreak();

var fo = new BoSSS.Solution.Control.Formula("MyInitialValue.VelocityX", 
                                             true, code);

Markdown("Use the BoSSSpad-intrinsic **GetFormulaObject** to set tie inital value:");

C.AddInitialValue("VelocityX", fo);
CellBreak();

/// Deprecated:
/// Note: such a declaration is very restrictive;
/// \code{GetFormulaObject} works only for 
/// \begin{itemize}
/// \item a static class
/// \item no dependence on any external parameters
/// \end{itemize}
/// E.g. the following code would only change the behavior in BoSSSpad,
/// but not the code that is passed to the solver:
CellBreak();

//Deprecated:
//MyInitialValue.alpha = 0.5;
//MyInitialValue.VelocityX(new double[]{ 0.5, 0.5 }, 0.0);
CellBreak();

Display(C.InitialValues["VelocityX"].Evaluate(new double[]{ 0.5, 0.5 }, 0.0));

Markdown("# 2 Advanced functions\n\nSome more advanced mathematical functions, e.g.\nJacobian elliptic functions $\\text{sn}(u|m)$, $\\text{cn}(u|m)$ and $\\text{dn}(u|m)$\nare available throug the GNU Scientific Library, for which BoSSS provides\nbindings, see e.g.\n**BoSSS.Platform.GSL.gsl\\_sf\\_elljac\\_e**");

Markdown("\n## 2.1 From MATLAB code\nAsssume e.g. the following MATLAB code; obviously, this could  \nalso be implemented in C\\#, we yust use something smple for demonstration:");

string[] MatlabCode = new string[] {
@"[n,d2] =  size(X_values);",
@"u=zeros(2,n);",
@"for k=1:n",
@"X=[X_values(k,1),X_values(k,2)];",
@"",
@"u_x_main     = -(-sqrt(X(1).^ 2 + X(2).^ 2) / 0.3e1 + 0.4e1 / 0.3e1 * (X(1).^ 2 + X(2).^ 2) ^ (-0.1e1 / 0.2e1)) * sin(atan2(X(2), X(1)));",
@"u_y_main     = (-sqrt(X(1).^ 2 + X(2).^ 2) / 0.3e1 + 0.4e1 / 0.3e1 * (X(1).^ 2 + X(2).^ 2) ^ (-0.1e1 / 0.2e1)) * cos(atan2(X(2), X(1)));",
@"",   
@"u(1,k)=u_x_main;",
@"u(2,k)=u_y_main;",
@"end" };

Markdown("We can evaluate this code in **BoSSS** using the MATLAB connector;\nWe encapsulate it in a **ScalarFunction** which allows \n**vectorized** evaluation \n(multiple evaluatiuons in one function call) e\nof some function.\n\nThis is much more efficient, since there will be significant overhead\nfor calling MATLAB (starting MATLAB, checking the license, \ntransfering data, etc.).");

ScalarFunction VelocityXInitial = 
delegate(MultidimensionalArray input, MultidimensionalArray output) {
    int N          = input.GetLength(0); // number of points which we evaluate 
    //                                      at once.
    var output_vec = MultidimensionalArray.Create(2, N); // the MATLAB code
    //                        returns an entire vector.
    using(var bmc = new BatchmodeConnector()) {
       bmc.PutMatrix(input,"X_values");
 
       foreach(var line in MatlabCode) {
           bmc.Cmd(line);   
       }
 
       bmc.GetMatrix(output_vec, "u");
 
       bmc.Execute(); // Note: 'Execute' has to be *after* 'GetMatrix'
   }
   output.Set(output_vec.ExtractSubArrayShallow(0,-1)); // extract row 0 from 
   //                       'output_vec' and store it in 'output'
};

Markdown("We test our implementation:");

var inputTest = MultidimensionalArray.Create(3,2); // set some test values for input
inputTest.SetColumn(0, GenericBlas.Linspace(1,2,3));
inputTest.SetColumn(1, GenericBlas.Linspace(2,3,3));
 
var outputTest = MultidimensionalArray.Create(3); // allocate memory for output
CellBreak();

VelocityXInitial(inputTest, outputTest);

Markdown("We recive the following velocity values for our input coordinates:");

Display(outputTest.To1DArray());

Markdown("\n# Projecting the MATLAB function to a DG field\n\nAs for a standard calculation, we create a mesh, save it to some database\nand set the mesh in the control object.");

var nodes        = GenericBlas.Linspace(1,2,11);
GridCommons grid = Grid2D.Cartesian2DGrid(nodes,nodes);
CellBreak();

var db = CreateTempDatabase();
CellBreak();

db.SaveGrid(ref grid);
CellBreak();

C.SetGrid(grid);

Markdown("We create a DG field for the $x$-velocity on our grid:");

var gdata = new GridData(grid);
CellBreak();

var b = new Basis(gdata, 3); // use DG degree 2
CellBreak();

var VelX = new SinglePhaseField(b,"VelocityX"); // important: name the DG field
//                                 equal to initial value name

Markdown("Finally, we are able to project the MATLAB function onto the DG field:");

//VelX.ProjectField(VelocityXInitial);

Markdown("One might want to check the data visually, so it can be exported\nin the usual fashion");

//Tecplot("initial",0.0,2,VelX);

Markdown("\n# Storing the initial value in the database and linking it in the control object\n");

Markdown("The DG field with the initial value can be stored in the database.\nthis will create a dummy session.");

BoSSSshell.WorkflowMgm.Init("TestProject");
CellBreak();

var InitalValueTS = db.SaveTimestep(VelX); // further fields an be 
//                                                  appended
CellBreak();

Display(BoSSSshell.WorkflowMgm.Sessions);
CellBreak();

/// Now, we can use this timestep as a restart-value for the simulation:
CellBreak();

C.SetRestart(InitalValueTS);
CellBreak();

BoSSSshell.End();
