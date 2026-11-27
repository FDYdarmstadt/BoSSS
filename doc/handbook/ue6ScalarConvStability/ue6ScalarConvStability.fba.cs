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
using ilPSP.LinSolvers;
using ilPSP.Connectors.Matlab;
using System.Numerics;
using NUnit.Framework;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# What's new\r\n\r\n- structure of stiffness matrix\r\n- stability regions of explicit time integration schemes\r\n- determination and significance of most critical Eigenvalue\r\n- calculation of stable time step $dt_0$\r\n- influence of grid resolution and polynomial degree on time step size\r\n\r\n\r\n# Prerequisites\r\n\r\n- implementation of fluxes, chapter **DifferentialOperator** and **NumFlux**\r\n- explicit time integration, chapter **DifferentialOperator**\r\n- basics of convergence studies, chapters **GridInstantiation** and **NumFlux** \r\n- grid generation, chapter **GridInstantiation**\r\n\r\n\r\nIn this tutorial, you will learn the basics of time discretization. Using the Upwind, \r\nCentral and two Lax-Friedrichs fluxes the tutorial first visualizes the structure of the stiffness matrix and its Eigenvalues.\r\nThen the stability regions of explicit time integration schemes, e.g. the explicit Euler method, are considered. \r\nUsing the fourth order Runge-Kutta scheme the Eigenvalues are studied for different polynomial orders \r\nand grid resolutions in order to find the most critical Eigenvalue. Finally, the influence of grid resolution \r\nand polynomial degree on the time step size is examined and the stable time step $dt_0$ determined in order to obtain a stable and converging solution.\r\n\r\n# Problem statement\r\n\r\nTo keep it simple, the one-dimensional scalar transport equation\r\n$$\r\n\\frac{\\delta  g}{\\delta t} + \\nabla \\cdot \\left(uc\\right) = 0\r\n$$\r\nwill be used, where $g=g(x,t) \\in \\mathbb{R}$ is the unknown concentration and $u=1$ the velocity field in a **periodic** domain~$\\Omega = \\left[-\\pi,\\pi\\right]$.\r\n\r\nThe linear PDE can be written in its semi-discrete form\r\n$$\r\n\\frac{\\delta  \\vec{g}}{\\delta  t} + M \\, \\vec{g} + **\\vec b** = 0\r\n$$\r\nwith the unknown DG coefficients~$\\vec{g}$, the system or stiffness matrix~$M$ and the affine part~$\\vec{b}$. \r\nThe affine part is given by source terms and boundary conditions. In this case, $\\vec{b}= 0$.\r\n\r\n# Solution within the BoSSS Framework\r\n");


Markdown("# Definition of the operator matrix} \\label{sec:scalarConvection_matrix");

Markdown("The function~**u** is defined for later usage.");

Func<double[], double> u = (X => 1.0);

Markdown("The function~**GetOperatorMatrix** constructs the operator matrix~$M$ corresponding to the semi-discrete ODE system.");

Func<int, int, LinearFlux, MsrMatrix> GetOperatorMatrix =       
    delegate(int numberOfCells, int dgDegree, LinearFlux flux) {       
        double[] nodes = GenericBlas.Linspace(-Math.PI, Math.PI,       
            numberOfCells + 1);       
        GridData gridData = new GridData(Grid1D.LineGrid(       
            nodes, periodic: true));       
 
        Basis basis = new Basis(gridData, dgDegree);       
        SinglePhaseField g = new SinglePhaseField(basis);       
 
        var op = new DifferentialOperator(       
            new string[] { "g" },         // domain variable       
            new string[] { "div" },     // co-domain variable      
            QuadOrderFunc.Linear());       
        op.EquationComponents["div"].Add(flux);       
 
        op.Commit();       
 
        /// The \code{MsrMatrix} is a sparse matrix, where \emph{MSR} stands for \emph{Mutable Sparse Row}. That is, the
        /// matrix can be changed, and the entries are stored in a compressed format where we only have
        /// a small number of column entries per row. This is crucial to be able to handle larger
        /// systems and is required by most linear solvers.
        MsrMatrix operatorMatrix = new MsrMatrix(g.Mapping);       
        double[] affineOffset = new double[g.Mapping.LocalLength];       
        /// Compute the matrix~\code{operatorMatrix} and the affine part~\code{affineOffset} such that an operator
        /// evaluation~$op(g)$ can be expressed as \code{operatorMatrix} $\times$ \code{g} + \code{affineOffset}.
        op.ComputeMatrix(g.Mapping, null, g.Mapping, operatorMatrix,       
            affineOffset, false);       
 
        /// Since we do not enforce any boundary conditions, \code{affineOffset} should be zero.
        if (affineOffset.Any(d => d != 0.0)) {       
            throw new Exception(       
                "We have only periodic boundary conditions."       
                + " Affine part should be zero!");       
        }       
 
        return operatorMatrix;       
    };

Markdown("# Definition of numerical fluxes\r\n\r\nAs in the previous tutorials, the Upwind flux is used.");

Func<double, double, double, double, double> upwindFlux =       
    delegate (double Uin, double Uout, double n, double velocity) {       
        if (velocity * n > 0) {       
            return (velocity * Uin) * n;       
        } else {       
            return (velocity * Uout) * n;       
        }       
    };

Markdown("Moreover, the Lax-Friedrichs flux with a constant **C** (here, different values are used) is implemented.\r\n\r\n If **C** equals zero, the Lax-Friedrichs flux is equivalent to\r\nthe central flux.");

Func<double, Func<double, double, double, double, double>>       
  laxFriedrichsFlux =       
    C => delegate (double Uin, double Uout, double n, double velocity) {       
             return 0.5 * (Uin + Uout) * velocity * n - C * (Uout - Uin);       
         };

Markdown("In general, the flux implementation is similar to the one in the previous tutorials, but in this case, it is one-dimensional and uses **LinearFlux**\r\nas a base class. This class helps to create the entries of the operator matrix discussed above.");

// fba:show-definition cell-15

Markdown("# Definition of operators and construction of system matrices\r\n\r\nA dictionary is created to access the different fluxes easily.");

var fluxes = new Dictionary<string, Func<double, double, double, double,       
    double>>() {       
        { "Upwind",                   upwindFlux },       
        { "Central",                  laxFriedrichsFlux(0.0) },       
        { "Lax-Friedrichs (C = 0.1)", laxFriedrichsFlux(0.1) },       
        { "Lax-Friedrichs (C = 0.3)", laxFriedrichsFlux(0.3) }       
};

Markdown("Some initial configurations (polynomial **degree** and **numberOfCells**) are done, as well as defining the system matrices for the above-defined fluxes.\r\n");

int degree = 2;       
int numberOfCells = 10;       
MsrMatrix[] matrices = new MsrMatrix[fluxes.Count];       
for (int i = 0; i < fluxes.Count; i++) {       
    LinearFlux flux = new LinearTransportFlux(fluxes.ElementAt(i).Value);       
    matrices[i] = GetOperatorMatrix(numberOfCells, degree, flux);       
}

Markdown("# Investigation of operator matrices\r\n\r\nThe style of the plots is defined.");

PlotFormat format = new PlotFormat(       
    Style: Styles.Points,       
    pointType: PointTypes.Asterisk,       
    pointSize: 0.1);

Markdown("**SetMultiplot** enables multiple plots per graphic.");

Gnuplot gp1 = new Gnuplot(baseLineFormat: format);       
gp1.SetMultiplot(2, fluxes.Count / 2);       
gp1.SetXLabel("Matrix column");       
gp1.SetYLabel("Matrix row");       
// Invert y-axis       
gp1.SetYRange(numberOfCells * (degree + 1), 0);
CellBreak();

for (int i = 0; i < fluxes.Count; i++) {       
    // Select the active sub-plot       
    gp1.SetSubPlot(i / 2, i % 2, title: fluxes.ElementAt(i).Key);       
    /// \code{SetSubPlot} visualizes the non-zero entries of the system matrix. The block size defines the number
    /// of entries per cell. In our case, we have \code{degree} + 1 polynomials per cell such that the
    /// matrix-block associated with a single cell is a (\code{degree} + 1) $\times$ (\code{degree} + 1) sub-matrix.
    gp1.PlotMatrixStructure(matrices[i].ToFullMatrixOnProc0(),       
    blockSize: degree + 1);       
    // Finalize the sub-plot       
    gp1.WriteDeferredPlotCommands();       
}
CellBreak();

Display(gp1.PlotNow());

Markdown("Now, we can see purple and green blocks in the matrix plots.\r\nThe purple blocks are the diagonal blocks that couple the DOF **inside** in a cell.\r\n\r\nThe off-diagonal green blocks define the coupling between neighboring cells.\r\n\r\nMoreover, the differences in the matrix structure for the different fluxes,\r\n\r\nespecially when comparing the upwind and the central flux to the Lax-Friedrichs variants, is investigate\r\n\r\n\r\n- **Upwind flux:** Using the upwind flux, the coupling between cells is asymmetric because the flow\r\n         direction is taken into account. As a result, the DOF for a given cell depend on\r\n         the DOF of its left neighbor (green blocks above the diagonal), but not on the DOF of\r\n         its right neighbor (no green blocks below the diagonal in case of Upwind flux).\r\n- **Central flux**: It can be shown (not proven in this tutorial) that the first entry of each\r\n         diagonal block vanishes. That is because of the symmetry of the basis functions, since\r\n         the corresponding term equals zero as well. Please note, that this is a special case for the\r\n         basis function used here.\r\n\r\n\r\n# Analysis of the spectrum of common explicit ODE integrators\r\n\r\nThe discrete spectrum of a linear operator in a periodic domain is given by the eigenvalues of\r\nthe corresponding system matrix. Here, we will use Matlab to analyze the spectrum\r\nfor the different fluxes. For the stability analysis, we have to use the standard form:\r\n\r\n$$\\frac{\\delta \\vec u}{\\delta t} = -M \\, \\vec u $$");

Markdown("The **BatchmodeConnector** initializes an interface to Matlab:");

BatchmodeConnector connector = new BatchmodeConnector();

Markdown("We will use the array~**eigenValues** to store the eigenvalues of the matrix for each flux. The first index\r\ncorresponds to the flux, the second index to the eigenvalue and the third index to the part of\r\nthe eigenvalue (0: real part; 1: imaginary part).");

MultidimensionalArray eigenvalues = MultidimensionalArray.Create(       
    fluxes.Count, (int)matrices[0].NoOfCols, 2);
CellBreak();

for (int i = 0; i < fluxes.Count; i++) {       
    // Transfer sparse matrix to Matlab and name the Matlab       
    // variables "M0", "M1", ...       
    connector.PutSparseMatrix(matrices[i], "M" + i);       
    // Compute \emph{all} eigenvalues of the individual matrices       
    // and sort them by magnitude       
    connector.Cmd("eigenvalues{0} = sort(eig(full(M{0})))", i);       
 
    // Separate real and imaginary part; negating the real part       
    // accounts for the minus sign in the standard form discussed above       
    connector.Cmd("result{0} = [-real(eigenvalues{0}) " +       
        "imag(eigenvalues{0})]", i);       
 
    // Retrieve results       
    connector.GetMatrix(eigenvalues.ExtractSubArrayShallow(i, -1, -1),       
        "result" + i);       
}

Markdown("Calling Matlab takes some time on most machines, even though the individual calculations are\r\nquite fast (suppressing the output). This is due to the slow startup of Matlab...");

connector.Execute(PrintOutput: false);

Markdown("Now, the eigenvalues are plotted in the complex plane.");

Plot2Ddata[,] specMulPlot = new Plot2Ddata[2,2];
CellBreak();

for (int i = 0; i < fluxes.Count; i++) {       
    string key   = fluxes.ElementAt(i).Key;
    var specPlot = new Plot2Ddata();
    specMulPlot[i / 2, i % 2] = specPlot;
    specPlot.Title     = key;  
    specPlot.XrangeMin = -15;
    specPlot.XrangeMax = +1;
    specPlot.YrangeMin = -15;
    specPlot.YrangeMax = +15;
    specPlot.Xlabel    = "Real";
    specPlot.Ylabel    = "Imaginary";
 
    var p = specPlot.AddDataGroup(
        eigenvalues.ExtractSubArrayShallow(i, -1, 0).To1DArray(),       
        eigenvalues.ExtractSubArrayShallow(i, -1, 1).To1DArray());       
    p.Format.Style     = Styles.Points;
    p.Format.PointSize = 2;
}
CellBreak();

Display(specMulPlot.PlotNow());

Markdown("We will compare the spectra of the different operator matrices.\r\nThe spectrum for the central flux case does not contain any negative real parts.\r\nConsequently, the solution of the ODE system is unstable in a sense that\r\ndisturbances (e.g. due to round-off or projection errors) will never be damped.\r\nNext, let us have a closer look at the influence of the spectrum of the system matrix\r\non the maximum admissible time step size. The stability can be analyzed by using the so-called stability function~$f(z)$ of an ODE solver.\r\nThat is, the system is stable if all eigenvalues of $dt \\, M$ are\r\nlocated within the stability region $|f(z)| < 1$ of the solver. In the following, we will\r\nnvestigate the stability for the case of the Upwind flux.,");

Markdown("The stability function of Runge-Kutta schemes for the orders 1 to 4 are stored in a **Dictionary**.");

var stabilityFunctions = new Dictionary<string, Func<Complex, Complex>>() {       
    { "Euler (order 1)",       z => 1 + z },       
    { "Heun (order 2)",        z => 1.0 + z + 0.5*z*z },       
    { "Kutta (order 3)",       z => 1.0 + z + 0.5*z*z + 1.0/6.0*z*z*z },       
    { "Runge-Kutta (order 4)", z => 1.0 + z + 0.5*z*z + 1.0/6.0*z*z*z +        
        1.0/24.0*z*z*z*z }       
};

Markdown("We create some sampling nodes for the following plots.");

double[] xNodes = GenericBlas.Linspace(-4.0, 1.0, 50).ToArray();       
double[] yNodes = GenericBlas.Linspace(-4.0, 4.0, 100).ToArray();

Markdown("We plot the boundary of the stability regions for the different schemes and orders, respectively.");

Gnuplot gp3 = new Gnuplot(baseLineFormat: format);       
gp3.SetMultiplot(2, stabilityFunctions.Count / 2);       
gp3.SetXLabel("Real");       
gp3.SetYLabel("Imaginary");       
gp3.Cmd("set grid");       
gp3.Cmd("set size square");       
gp3.SetXRange(-4.0, 4.0);       
gp3.SetYRange(-4.0, 4.0);
CellBreak();

for (int i = 0; i < stabilityFunctions.Count; i++) {       
    string key = stabilityFunctions.ElementAt(i).Key;       
    gp3.SetSubPlot(i / 2, i % 2, title: key);       
 
    /// We plot the iso-contour where $|\code{stabilityFunction}| = 1.0$.
    gp3.PlotContour(       
        xNodes,       
        yNodes,       
        (x, y) => stabilityFunctions[key](new Complex(x, y)).Magnitude,       
        new double[] { 1.0 },       
        title: key);       
 
    gp3.WriteDeferredPlotCommands();       
}
CellBreak();

Display(gp3.PlotNow());

Markdown("# Stability region of the fourth order Runge-Kutta scheme\r\n\r\n We will now focus on the fourth order Runge-Kutta scheme.\r\n  For some obscure reasons, **gnuplot** forces us to write the contour plot data from above into a file in order to\r\n  be able to use it in normal plots.\r\n  \r\n   The syntax is completely irrelevant for our\r\n  purposes, so please do not waste time on trying to understand it.");

string dataFile = "rk4.dat";       
Gnuplot gp4 = new Gnuplot();       
gp4.Cmd("set table '{0}'", dataFile);       
gp4.PlotContour(       
    xNodes,       
    yNodes,       
    (x, y) => stabilityFunctions["Runge-Kutta (order 4)"](       
        new Complex(x, y)).Magnitude, new double[] { 1.0 });       
gp4.Cmd("unset table");       
Display(gp4.PlotNow());

Markdown("Give gnuplot some time to write the file before using it in the next plot.    ");

  
System.Threading.Thread.Sleep(2000);

Markdown("The maximum stable time step, such that the solution is stable for the fourth order Runge-Kutta method is **dtMax=0.14**, see next plot.");

double dtMax = 0.14;
CellBreak();

Gnuplot gp5 = new Gnuplot(baseLineFormat: format);       
gp5.SetXLabel("Real");       
gp5.SetYLabel("Imaginary");       
var realPart = eigenvalues.ExtractSubArrayShallow(0, -1, 0).To1DArray()       
    .Select(x => dtMax * x);       
var imaginaryPart = eigenvalues.ExtractSubArrayShallow(0, -1, 1).To1DArray()       
    .Select(y => dtMax * y);       
gp5.PlotXY(       
    realPart,       
    imaginaryPart,       
    title: "dt = " + dtMax);       
gp5.PlotDataFile(dataFile, title: "Runge-Kutta", format: new PlotFormat(       
    Style: Styles.Lines));       
Display(gp5.PlotNow());

Markdown("# Advanced topics\r\n## Scaling of the step-size w.r.t. grid size and polynomial degree\r\n\r\nHaving found a stable step size for some configuration, we will now study the question how\r\nthe maximum admissible time step size changes when we increase the number of cells and/or increase\r\nthe ansatz order. We will study the following combinations of grid size and polynomial degree.");

int[] numbersOfCells = new int[] { 4, 8, 16, 32 };       
int[] orders = new int[] { 0, 1, 2, 3, 4 };

Markdown("Therefore, we have again to set up a **BatchmodeConnector** to Matlab for calculating the eigenvalues.");

BatchmodeConnector connectorStudy = new BatchmodeConnector();       
MultidimensionalArray[,] eigenvalueStudy = new MultidimensionalArray[       
    orders.Length, numbersOfCells.Length];       
for (int j = 0; j < orders.Length; j++) {       
    for (int i = 0; i < numbersOfCells.Length; i++) {       
        var matrix = GetOperatorMatrix(       
            numbersOfCells[i],       
            orders[j],       
            new LinearTransportFlux(upwindFlux));       
 
        connectorStudy.PutSparseMatrix(matrix, "M" + i + j);       
        connectorStudy.Cmd("eigenvalues{0}{1} = eig(full(M{0}{1}))", i, j);       
        connectorStudy.Cmd("result{0}{1} = [-real(eigenvalues{0}{1}) " +       
           "imag(eigenvalues{0}{1})]", i, j);       
 
        eigenvalueStudy[j, i] = MultidimensionalArray.Create(       
           (int)matrix.NoOfCols, 2);       
        connectorStudy.GetMatrix(eigenvalueStudy[j, i], "result" + i + j);       
    }       
}       
connectorStudy.Execute(false);

Markdown("The time step size~**dt** is selected arbitrarily to get instructive figures.");

double dt = 0.3;       
int numberOfPlotRowsAndCols = 3;

Markdown("Now, the spectrum of the system matrices is plotted for 4, 8 and 16 cells for the\r\norders 0, 1 and 2. You can clearly see that for an increasing order all of the spectra\r\nmostly grow in the negative direction. That is why the most negative eigenvalue is\r\nconsidered as the most critical one in terms of the time step restriction.");

Gnuplot gp6 = new Gnuplot(baseLineFormat: format);       
gp6.SetMultiplot(numberOfPlotRowsAndCols, numberOfPlotRowsAndCols);       
gp6.SetXRange(-10.0, 1.0);       
gp6.SetYRange(-5.0, 5.0);
CellBreak();

for (int i = 0; i < numberOfPlotRowsAndCols; i++) {       
    for (int j = 0; j < numberOfPlotRowsAndCols; j++) {       
        gp6.SetSubPlot(j, i);       
        gp6.SetTitle(String.Format("{0} cells, order {1}", numbersOfCells[i],       
           orders[j]));       
        gp6.PlotXY(       
            eigenvalueStudy[j, i].ExtractSubArrayShallow(-1, 0).To1DArray()       
               .Select(re => dt * re),       
            eigenvalueStudy[j, i].ExtractSubArrayShallow(-1, 1).To1DArray()       
               .Select(im => dt * im));       
        gp6.PlotDataFile(dataFile, format: new PlotFormat(       
           Style: Styles.Lines));       
        gp6.WriteDeferredPlotCommands();       
    }       
}
CellBreak();

Display(gp6.PlotNow());
CellBreak();

MultidimensionalArray criticalValues = MultidimensionalArray.Create(       
   orders.Length, numbersOfCells.Length);

Markdown("For each combination of cells and polynomial order, the magnitude of the\r\ncritical eigenvalue identified above is stored in the respective entry of **criticalValues**.");

for (int j = 0; j < orders.Length; j++) {       
    for (int i = 0; i < numbersOfCells.Length; i++) {       
        criticalValues[j, i] = -eigenvalueStudy[j, i].       
           ExtractSubArrayShallow(-1, 0).To1DArray().Min();       
    }       
}

Markdown("The mesh size is stored in the array~**oneOverMeshSize**.");

double[] oneOverMeshSize = numbersOfCells.Select<int, double>(       
 
   delegate (int n){return n / 2.0 * Math.PI;}).ToArray();

Markdown("The polynomial order is stored in the array~**numberOfBasisPolynomials**. ");

double[] numberOfBasisPolynomials = orders.Select(o => o + 1.0).ToArray();

Markdown("A reference value is set for normalization purposes. It defines the maximum stable step-size on the coarsest\r\ngrid using a zeroth order approximation.");

double minCriticalValue = criticalValues[0, 0];

Markdown("In the following, the decrease of the stable step-size is plotted when varying the grid resolution for a\r\ngiven ansatz order (assuming that the step-size scales with 1/**criticalValues[j, i]**).");

PlotFormat format2 = new PlotFormat(       
    Style: Styles.LinesPoints,       
    pointType: PointTypes.Asterisk,       
    pointSize: 1.0);
CellBreak();

Gnuplot gp7 = new Gnuplot(baseLineFormat: format2);       
gp7.SetTitle("Relative maximum time-step size for various orders");       
gp7.SetXLabel("Log(1/h)");       
gp7.SetYLabel("Log(Relative step-size)");
CellBreak();

for (int j = 0; j < orders.Length; j++) {       
    var stepSizeByGrid = criticalValues.ExtractSubArrayShallow(j, -1).To1DArray()       
       .Select(d => minCriticalValue / d);       
    gp7.PlotLogXLogY(       
        oneOverMeshSize,       
        stepSizeByGrid,       
        title: "Order " + orders[j],       
        format: new PlotFormat(Style: Styles.LinesPoints,       
                               pointType: PointTypes.Asterisk,       
                               pointSize: 1.0,       
                               lineColor: (LineColors)(j+1))       
        );       
}
CellBreak();

Display(gp7.PlotNow());

Markdown("In contrast to what we have done before, the decrease of the stable step-size is \r\nplotted when varying the ansatz order on a given \r\ngrid (assuming that the step-size scales with **1/[criticalValues[j, i]**");

Gnuplot gp8 = new Gnuplot(baseLineFormat: format2);       
gp8.SetTitle("Relative maximum time-step size for various grid sizes");       
gp8.SetXLabel("Log(Number of basis polynomials)");       
gp8.SetYLabel("Log(Relative step-size)");
CellBreak();

for (int i = 0; i < numbersOfCells.Length; i++) {       
    var stepSizeByGrid = criticalValues.ExtractSubArrayShallow(-1, i).To1DArray()       
       .Select(d => minCriticalValue / d);       
    gp8.PlotLogXLogY(       
        numberOfBasisPolynomials,       
        stepSizeByGrid,       
        title: numbersOfCells[i] + " cells per direction",       
        format: new PlotFormat(Style: Styles.LinesPoints,       
                               pointType: PointTypes.Asterisk,       
                               pointSize: 1.0,       
                               lineColor: (LineColors)(i+1))       
    );       
}
CellBreak();

Display(gp8.PlotNow());

Markdown("Having a look at the two previously created plots suggests to define\r\na scaling law for the estimation of stable time step sizes depending on h and n.\r\nThe stable time step size~$dt_0$ for a zeroth order DG approximation ($p=0\\Rightarrow n=1$)\r\nis given on a mesh with the grid size~$h$. To do so, we want to use this ansatz for the scaling law\r\n$$\r\ndt = dt_0 \\frac{h^a}{n^b}\r\n$$\r\nby reusing the method~**slope** from tutorial 5 to find a and b.");

Func<double[], double[], double> slope = delegate(double[] xValues,       
   double[] yValues) {       
    if (xValues.Length != yValues.Length) {       
        throw new ArgumentException();       
    }       
 
    xValues = xValues.Select(s => Math.Log10(s)).ToArray();       
    yValues = yValues.Select(s => Math.Log10(s)).ToArray();       
 
    double xAverage = xValues.Sum() / xValues.Length;       
    double yAverage = yValues.Sum() / yValues.Length;       
 
    double v1 = 0.0;       
    double v2 = 0.0;       
 
    for (int i = 0; i < yValues.Length; i++) {       
        v1 += (xValues[i] - xAverage) * (yValues[i] - yAverage);       
        v2 += Math.Pow(xValues[i] - xAverage, 2);       
    }       
 
    return v1 / v2;       
};
CellBreak();

var stepSize = criticalValues.ExtractSubArrayShallow(0, -1).To1DArray();       
slope(oneOverMeshSize, stepSize);
CellBreak();

Assert.LessOrEqual(Math.Abs(slope(oneOverMeshSize, stepSize)-1),1E-01);
CellBreak();

var stepSizeByOrder = criticalValues.ExtractSubArrayShallow(-1, 0).To1DArray();       
slope(numberOfBasisPolynomials, stepSizeByOrder);
CellBreak();

Assert.LessOrEqual(Math.Abs(slope(numberOfBasisPolynomials, stepSizeByOrder)-1.6),1E-01);

Markdown("The resulting scaling law yields:\r\n$$\r\ndt \\propto \\frac{h^1}{n^{1.63}}\r\n$$");

BoSSSshell.End();

// fba:definition-start cell-15
class LinearTransportFlux : LinearFlux {       
 
    private Func<double, double, double, double, double> numericalFlux;       
 
    public LinearTransportFlux(Func<double, double, double, double,       
        double> numericalFlux) {       
            this.numericalFlux = numericalFlux;       
    }       
 
    public override IList<string> ArgumentOrdering {       
        get {       
            return new string[] { "g" };       
        }       
    }       
 
    /// The volume term is very similar to what we have done before.
    protected override void Flux(ref CommonParamsVol inp, double[] U,       
        double[] output) {       
        output[0] = 1.0 * U[0];       
    }       
 
    /// The \code{InnerEdgeFlux} implementation is the same as in the last tutorials, with a slightly different signature.
    protected override double InnerEdgeFlux(ref CommonParams inp,       
        double[] Uin, double[] Uout) {       
            return numericalFlux(Uin[0], Uout[0], inp.Normal[0], 1.0);       
    }       
 
    /// We are working on periodic grids only, so the \code{BorderEdgeFlux} is irrelevant.
    protected override double BorderEdgeFlux(ref CommonParamsBnd inp,       
        double[] Uin) {       
            throw new NotImplementedException("Should never be called!");       
    }       
}
// fba:definition-end cell-15
