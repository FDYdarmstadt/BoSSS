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

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Weak- vs. Super-Weak formulation");

Markdown("## Whats new?\n\nThis tutorial demonstrates the implementation of the super-weak formulation,\n\n\nHere, the following topics are covered:\n- Implementation of a standard weak formulation for scalar advection \n- Implementation of the same operator as a super-weak formulation");

Markdown("### Note: \n1. This tutorial can be found in the source code repository as as `WeakVsSuperweak.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. First, we need to load the `BoSSSpad.dll` library in order to load BoSSS-specific functions into Jupyter.\n   **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");

//#r "C:\Aktuell_BoSSS_2\experimental\public\src\L4-application\BoSSSpad\bin\Debug\net8.0\BoSSSpad.dll"

Markdown("## Theoretical Background\n\n### The general case\n\nWe assume a generic divergence-form of a spatial derivative operator based on a flux $ \\vec{f} $, i.e,\n$$\n   \\text{Op}(u) := \\text{div}(\\vec{f}(u)) .\n$$\nWe want to solve this operator, i.e., the partial differential equation (PDE) $\\text{Op}(u_\\text{ex}) = 0$; This is called the strong form.\nIn discontinuous Galerkin (DG), the approximate solution $u \\approx u_\\text{ex}$ is the solution of a weak formulation:\n$$\n  \\text{Find } u \\text{ so that } a_\\text{DG}(u,v) = 0 \\text{ for all test functions } v \\text{ in the DG space}.\n$$\n\n#### The weak formulation\n\nThe standard recipe to find the form $a_\\text{DG}(u,v)$ \n(Remark: we deviate from standards textbook notation in the respect that in our example here, $a_\\text{DG}(u,v)$  form is not necessarily bilinear; \nit might be nonlinear in $u$, but it is linear in $v$.)\nfor a DG method goes as follows:\n1. Multiply the strong form with a test function $v$\n2. Integrate over a cell $K_j$\n3. Perform partial integration\n4. Replace the flux on the boundary integral by a Riemann solver $\\hat{F}$\n5. Sum over all cells\n\n(More details can be found in any DG textbook.)\n\nSuch a derivation yields the form\n$$\n   a_\\text{DG}(u,v) = \\sum_{K_j} \\left( \n          \\oint_{\\partial K_j} \\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\partial K_j}) v \\ \\text{dS}  \n        - \\int_{K_j} \\vec{f} \\cdot \\nabla v \\ \\text{dV}\n        \\right) .\n$$\nThis is still a cell-local formulation; one can replace the summation over all cells by an integral over the skeleton of all cell boundaries $\\Gamma$ and the entire domain $\\Omega$,\nto obtain the equivalent formulation \n$$\n   a_\\text{DG}(u,v) = \n         \\oint_{\\Gamma} \\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\Gamma}) (v^{\\text{in}} - v^{\\text{out}}) \\ \\text{dS}  \n       - \\int_{\\Omega} \\vec{f} \\cdot \\nabla v \\ \\text{dV}.\n$$\nThe latter one is used in BoSSS.\n\n#### The super-weak formulation\n\nThe super-weak formulation is obtained by performing a second \nintegration-by-parts on the volume term. One obtains:\n$$\n\\begin{aligned}\n   a_\\text{DG}(u,v) & = \\sum_{K_j} \\left( \n      \\oint_{\\partial K_j} (\\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\partial K_j}) - \\vec{f} \\cdot \\vec{n}_{\\partial K_j} ) v \\ \\text{dS}  \n      + \\int_{K_j} \\text{div}(\\vec{f}) v \\ \\text{dV}.\n      \\right) \\\\\n                    & =\n      \\oint_{\\Gamma} \\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\Gamma}) (v^{\\text{in}} - v^{\\text{out}}) \n             - (\\vec{f}^{\\text{in}} \\cdot \\vec{n}_{\\Gamma} v^{\\text{in}} - \\vec{f}^{\\text{ot}} \\cdot \\vec{n}_{\\Gamma} v^{\\text{ot}} ) \\ \\text{dS}  \n      + \\int_{\\Omega} \\text{div}(\\vec{f}) v  \\ \\text{dV}\n\\end{aligned}\n$$\n\nMathematically, the super-weak formulation is **equivalent** to the weak formulation.\nTherefore, for implementation, one is free to chose between the two.\nTypically, this depends on which form of the volume term, i.e., $\\text{div}(\\vec{f}) v$ (super-weak) or $\\vec{f} \\cdot \\nabla v$ (weak),\ncan be implemented more easily, or more efficiently.\n\n### The super-weak formulation for operators which are **not** in divergence form\n\nOne case, where the super-weak form is advantageous is, if the operator is not \"fully\" in divergence form,\ni.e., it could be written as:\n$$\n   \\text{Op}(u) := \\text{div}(\\vec{f}(u)) + \\text{Rest} .\n$$\nOne example would be an advection term for a non-divergence-free velocity field $\\text{div}(\\vec{V})$, e.g.,\n$$\n   \\text{Op}(u) := \\nabla u \\cdot \\vec{V} = \\text{div}(u \\vec{V}) - u \\text{div}(\\vec{V})  .\n$$\nUsing the weak form for the first part, one would have to add the $\\text{Rest}$ as an explicit source term:\n$$\n   a_\\text{DG}(u,v) = \n         \\oint_{\\Gamma} \\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\Gamma}) (v^{\\text{in}} - v^{\\text{out}}) \\ \\text{dS}  \n       - \\int_{\\Omega} \\vec{f} \\cdot \\nabla v \\ \\text{dV}\n       + \\int_{\\Omega} \\text{Rest} ~ v \\ \\text{dV}.\n$$\nThis can be inconvenient; E.g., in in the example above, one would have to compute $\\text{div}(\\vec{V})$.\n\nIn the super-weak-form, however, the source term for $\\text{Rest}$ can be re-combined with the \nvolume term and the original operator formulation can be used:\n$$\n\\begin{aligned}\n   a_\\text{DG}(u,v) & =\n      \\oint_{\\Gamma} \\ldots \\ \\text{dS}  \n      + \\int_{\\Omega} \\text{div}(\\vec{f}) v  \\ \\text{dV}\n      + \\int_{\\Omega} \\text{Rest} ~ v \\ \\text{dV} \\\\\n                    & =\n         \\oint_{\\Gamma} \\ldots \\ \\text{dS}  \n        + \\int_{\\Omega} \\ \\text{Op}(u) v \\ \\text{dV}\n\\end{aligned}\n$$\n\nIn the case of the above-mentioned convection operator $\\nabla u \\cdot \\vec{V}$, this yields\n$$\na_\\text{DG}(u,v)  =\n    \\oint_{\\Gamma} \\hat{F}(u^{\\text{in}}, u^{\\text{out}}, \\vec{n}_{\\Gamma}) (v^{\\text{in}} - v^{\\text{out}}) \n             - (\\vec{V} \\cdot \\vec{n}_{\\Gamma}) (u^{\\text{in}} v^{\\text{in}} - u^{\\text{ot}} v^{\\text{ot}} ) \\ \\text{dS}  \n      + \\int_{\\Omega} \\nabla u \\cdot \\vec{V} v  \\ \\text{dV} .\n$$\nThis form is still mathematically equivalent, but one can omit the computation of $\\text{div}(\\vec{V})$,\nwhich seems more elegant.");

Markdown("## Implementation of the respective equation components\n\nIn the following, we demonstrate the implementation of:\n- the weak form for $\\text{div}(u \\vec{V})$\n- the super-weak form for $\\nabla u \\cdot \\vec{V}$\n\nFor a divergence-free field $\\vec{V}$, i.e., $\\text{div}(\\vec{V}) = 0$,\nboth implementations should give the same result/residual.\nWe are going to us this to test the implementation.");

Markdown("### Prerequisites\n\nWe define a divergence-free velocity field and a standard upwind-flux,\nwhich will be used for both, the weak and the super-weak formulation.");

Markdown("### Implementation of the weak form\n\nFor sake of simplicity, the upwind flux is also used at the boundary and the outer value is set to 1.0.\nNote: this is for the operator $\\text{div}(u \\vec{V})$.");

// fba:show-definition cell-11

Markdown("### Implementation of the super-weak form\n\nFor sake of simplicity, the upwind flux is also used at the boundary and the outer value is set to 1.0.\nNote: this is for the operator $\\nabla u \\cdot \\vec{V})$.\n");

// fba:show-definition cell-13

Markdown("## Testing\n\nSince $\\text{div}(\\vec{V}) = 0$, we expect the same result for the weak and the super-weak form.\nThe result of both forms will be different if $\\text{div}(\\vec{V}) \\neq 0$.");

Markdown("Definition of a 2D grid:");

var grd = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1, 1, 5), GenericBlas.Linspace(-1, 1, 5));

Markdown("A DG-basis of order 2 on this grid:");

Basis b = new Basis(grd, 2);

Markdown("We define some non-zero DG field for which the operators will be evaluated:");

SinglePhaseField u0 = new SinglePhaseField(b, "u0");
u0.ProjectField((x, y) => (1-x).Pow2()*(1-y).Pow2());
CellBreak();

Display(u0.CoordinateVector.L2Norm());
CellBreak();

NUnit.Framework.Assert.NotZero(u0.CoordinateVector.L2Norm());

Markdown("### Evaluation of the weak form\n\nWe create an operator and evaluate the residual with respect to `u0`:");

var OperatorWeak = (new WeakForm()).Operator();
CellBreak();

SinglePhaseField WeakFlux = new SinglePhaseField(b);
OperatorWeak.Evaluate(u0, WeakFlux);
Display(WeakFlux.L2Norm());

Markdown("### Evaluation of the super weak form\n\nWe create an operator and evaluate the residual with respect to `u0`:");

var OperatorSuperWeak = (new SuperWeakForm()).Operator();
CellBreak();

SinglePhaseField SuperWeakFlux = new SinglePhaseField(b);
OperatorSuperWeak.Evaluate(u0, SuperWeakFlux);
Display(SuperWeakFlux.L2Norm());

Markdown("### Comparison and testing");

Display(WeakFlux.CoordinateVector.L2Distance(SuperWeakFlux.CoordinateVector));
CellBreak();

NUnit.Framework.Assert.Less(WeakFlux.CoordinateVector.L2Distance(SuperWeakFlux.CoordinateVector), 1.0e-10, "Residual difference between weak and super weak form.");
CellBreak();

BoSSSshell.End();

// fba:definition-start shared-flux-helpers
static class WeakFormHelpers {
    public static Vector VelocityField(Vector X) {
        if (X.Dim != 2)
            throw new ArgumentException("expecting 2D input vector");
        return new Vector(X.y, -X.x);
    }

    public static double UpwindFlux(Vector X, Vector N, double uIn, double uOt) {
        var velocity = VelocityField(X);
        return velocity * N > 0 ? (velocity * N) * uIn : (velocity * N) * uOt;
    }
}
// fba:definition-end shared-flux-helpers

// fba:definition-start cell-11
class WeakForm :  IEdgeForm, IVolumeForm {

    public IList<String> ArgumentOrdering {
        get { return new string[] { "u" }; }
    }

    public IList<String> ParameterOrdering => null;

    public TermActivationFlags VolTerms => TermActivationFlags.GradV | TermActivationFlags.UxGradV; 

    public TermActivationFlags InnerEdgeTerms => TermActivationFlags.V | TermActivationFlags.UxV; 

    public TermActivationFlags BoundaryEdgeTerms => TermActivationFlags.V | TermActivationFlags.UxV; 
           
    public double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double V, double[] GradV) {
        double u = U[0];
        var Vel = WeakFormHelpers.VelocityField(cpv.Xglobal);
        return -((Vel*u)*GradV);
    }

    public double InnerEdgeForm(ref CommonParams inp, double[] Uin, double[] Uout, double[,] _Grad_uIN, double[,] _Grad_uOUT, double V_IN, double V_OT, double[] _Grad_vIN, double[] _Grad_vOUT) {
        //return 0;
        return WeakFormHelpers.UpwindFlux(inp.X, inp.Normal, Uin[0], Uout[0])*(V_IN - V_OT);
    }

    public double BoundaryEdgeForm(ref CommonParamsBnd inp, double[] Uin, double[,] GradUin, double vIn, double[] GradVin) {
        return WeakFormHelpers.UpwindFlux(inp.X, inp.Normal, Uin[0], 1.0)*vIn;
    }
}
// fba:definition-end cell-11

// fba:definition-start cell-13
class SuperWeakForm :  IEdgeForm, IVolumeForm {

    public IList<String> ArgumentOrdering {
        get { return new string[] { "u" }; }
    }

    public IList<String> ParameterOrdering => null;

    // **different** to the weak form
    public TermActivationFlags VolTerms => TermActivationFlags.V | TermActivationFlags.GradUxV; 

    // same as for the weak form
    public TermActivationFlags InnerEdgeTerms => TermActivationFlags.V | TermActivationFlags.UxV; 

    // same as for the weak form
    public TermActivationFlags BoundaryEdgeTerms => TermActivationFlags.V | TermActivationFlags.UxV; 
           
    public double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double v, double[] GradV) {
        // equal to div(Vel*u) for div(Vel) = 0
        double u = U[0];
        var Vel = WeakFormHelpers.VelocityField(cpv.Xglobal);
        var Grad_u = GradU.GetRowPt(0);
        return (Vel*Grad_u)*v;
    }

    public double InnerEdgeForm(ref CommonParams inp, double[] Uin, double[] Uout, double[,] _Grad_uIN, double[,] _Grad_uOUT, double V_IN, double V_OT, double[] _Grad_vIN, double[] _Grad_vOUT) {
        var Vel = WeakFormHelpers.VelocityField(inp.X);
        var uIn = Uin[0];
        var uOt = Uout[0];

        double Flux = WeakFormHelpers.UpwindFlux(inp.X, inp.Normal, Uin[0], Uout[0]);
        return (Flux - (Vel*uIn)*inp.Normal)*V_IN - (Flux - (Vel*uOt)*inp.Normal)*V_OT;
    }

    public double BoundaryEdgeForm(ref CommonParamsBnd inp, double[] Uin, double[,] GradUin, double vIn, double[] GradVin) {
        var Vel = WeakFormHelpers.VelocityField(inp.X);
        var uIn = Uin[0];
        
        return (WeakFormHelpers.UpwindFlux(inp.X, inp.Normal, Uin[0], 1.0) - (Vel*uIn)*inp.Normal )*vIn;
    }
}
// fba:definition-end cell-13
