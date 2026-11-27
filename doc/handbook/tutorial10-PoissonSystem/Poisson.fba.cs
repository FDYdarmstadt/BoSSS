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
using BoSSS.Solution.Tecplot;
using ilPSP.Connectors.Matlab;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# What's new?\n\n- implementation of a saddle point problem into *BoSSS* (e.g. the Poisson equation as a system)\n- central-difference-form and strong form\n- comparison of both formulations\n- advanced: algebraic reduction of the poisson problem\n\n# Prerequisites\n\n- implementation of numerical fluxes -> chapter *NumFlux* \n- spatial operator -> chapter *DifferentialOperator* \n\n\n# 1 Problem statement\n\nWithin this exercise, we are going to investigate \nthe discretization of a Poisson equation as a system.\nObviously, it is possible to discretize the Poisson equation as a system of\nfirst-order-PDE's, introducing a vector field $\\vec{\\sigma}$:\n$$\n\\begin{align}\n \\vec{\\sigma}  + \\nabla u & = 0, & & \\text{ in } \\Omega\n \\\\\n \\operatorname{div}(\\vec{\\sigma}) &  = g_{\\Omega}, & & \\text{ in } \\Omega\n \\\\\n  u                                               & = g_D, & & \\text{ on } \\Gamma_D \\\\\n  - \\vec{\\sigma} \\cdot \\vec{n}_{\\partial \\Omega} & = g_N, & & \\text{ on } \\Gamma_N\n\\end{align}\n$$\nresp. in matrix-notation:\n$$\n\\begin{align*}\n  \\begin{bmatrix}\n    1 & \\nabla \\\\\n    \\operatorname{div} & 0 \\\\\n  \\end{bmatrix}\\cdot\n  \\begin{bmatrix}\n    \\vec{\\sigma}\\\\\n    u\n  \\end{bmatrix}=\n  \\begin{bmatrix}\n    0 \\\\\n    g_{\\Omega}\n  \\end{bmatrix}\n\\end{align*}\n$$\nThis exercise, together with the previous one,\nwill form the foundation for an incompressible Stokes- resp. Navier-Stokes solver. \n  \n# 2 Solution within the BoSSS framework");


Markdown("\n# 2.1 Tests on the divergence\n\n## Common base-class for $\\text{div}$-implementations\nWe are going to implement two different formulations of the \ndivergence-operator for which going to show equivalence. \nWe implement a common base-class for both formulations:");

// fba:show-definition cell-5
CellBreak();

// fba:show-definition cell-6

Markdown("## Formulation (i): Central-difference-form of $\\text{div}$\nThe implementation of the central-difference form is as follows:");

// fba:show-definition cell-8

Markdown("## Formulation (ii): 'Strong' form of $\\text{div}$:\nHere, we use the form \n$$\n   b(\\vec{\\sigma},v) = \n   \\oint_{\\Gamma \\backslash \\Gamma_D} \n          M(v) J(\\vec{\\sigma}) \\cdot \\vec{n}_\\Gamma \n   dA \n   -\n   \\int_{\\Omega} \\text{div}(\\vec{\\sigma}) \\cdot v dV\n$$\nwhere M,J denote the mean and jump operator, respectively. This is actually the negative divergence, which will be more useful\nlater on.");

// fba:show-definition cell-10

Markdown("\n# 3 Equality test \nWe are going to test the equivalence of both formulationt \non a 2D grid, using a DG basis of degree 1:");

 var grd2D               = Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1,1,6),                                                    GenericBlas.Linspace(-1,1,7)); 
 var b                   = new Basis(grd2D, 1); 
 SinglePhaseField sigma1 = new SinglePhaseField(b,"sigma1"); 
 SinglePhaseField sigma2 = new SinglePhaseField(b,"sigma2"); 
 CoordinateVector sigma  = new CoordinateVector(sigma1,sigma2); 
 var TrialMapping        = sigma.Mapping; 
 var TestMapping         = new UnsetteledCoordinateMapping(b);
CellBreak();

    /// We create the matrix of the central-difference formulation:
 var OpDiv_cendiff = (new Divergence_cendiff()).Operator(); 
 var MtxDiv_cendiff = OpDiv_cendiff.ComputeMatrix(TrialMapping,  
                                                  null,  
                                                  TestMapping);

Markdown("We create the matrix of the strong formulation and show that the matrices of both formulations are equal.\n\nWe use the \\code{InfNorm(...)}-method to identify whether a matrix is (approximately) zero or not.");

 var OpDiv_strong  = (new Divergence_strong()).Operator(); 
 var MtxDiv_strong = OpDiv_strong.ComputeMatrix(TrialMapping, null, TestMapping); 
 var TestP         = MtxDiv_cendiff + MtxDiv_strong; 
 TestP.InfNorm();

Markdown("\n# 4 The gradient-operator\n\nFor the variational formulation of the gradient operator, a vector-valued\ntest-function is required. Unfourtunately, this is not supported by \n*BoSSS*. Therefore we have to discretize the gradent component-wise,\ni.e. as $\\partial_{x}$ and $\\partial_y$. \n\nA single derivative \ncan obviously be expressed as a divergence by the\nidentity $ \\partial_{x_d} = \\text{div}( \\vec{e}_d u ) $.");

// fba:show-definition cell-17

Markdown("Now, we are ready to assemble the full $\\nabla$ operator\nas $\\left[ \\begin{array}{c} \\partial_x \\\\ \\partial_y \\end{array} \\right]$.");

var OpGrad = new DifferentialOperator(1,2,QuadOrderFunc.Linear(),"u","c1","c2"); 
OpGrad.EquationComponents["c1"].Add(new Gradient_d(0)); 
OpGrad.EquationComponents["c2"].Add(new Gradient_d(1)); 
OpGrad.Commit();

Markdown("As an additional test, we create the gradient-matrix and verify that \nits transpose \nis equal to the negative **MtxDiv**-matrix:");

var MtxGrad = OpGrad.ComputeMatrix(TestMapping, null, TrialMapping); 
var Test2   = MtxGrad.Transpose() - MtxDiv_strong; 
Test2.InfNorm();

Markdown("\n# 5 The complete Poisson-system\n## Assembly of the system\n\nWe also need the identity-matrix in the top-left corner \nof the Poisson-system:");

// fba:show-definition cell-23

Markdown("\nWe are going to implement the linear Poisson-operator\n$$\n    \\left[ \\begin{array}{ccc}\n     1           &  0         & \\partial_x \\\\\n     0           &  1         & \\partial_y \\\\\n     -\\partial_x & -\\partial_y & 0 \n\\end{array} \\right]\n\\cdot \n\\left[ \\begin{array}{c} \\sigma_0 \\\\ \\sigma_1 \\\\ u \\end{array} \\right]\n= \n\\left[ \\begin{array}{c} c_0 \\\\ c_1 \\\\ c_2 \\end{array} \\right]\n$$\nThe variables $c_0$, $c_1$ and $c_2$, which correspond to the \ntest functions are also called co-domain variables of the operator.\nWe are using the negative divergence, since this will lead to a \nsymmetric matrix, instead of a anti-symmetric one.\nBy doing so, we can e.g. use a Cholesky-factorization to determine \nwhether the system is definite or not.");

var OpPoisson = new DifferentialOperator(3, 3,  
                      QuadOrderFunc.Linear(), 
                      "sigma1", "sigma2", "u", // the domain-variables 
                      "c1", "c2", "c3"); //       the co-domain variables  
/// Now we add all required components to \code{OpPoisson}:
OpPoisson.EquationComponents["c1"].Add(new Gradient_d(0)); 
OpPoisson.EquationComponents["c1"].Add(new Identity() { component = "sigma1" }); 
OpPoisson.EquationComponents["c2"].Add(new Gradient_d(1)); 
OpPoisson.EquationComponents["c2"].Add(new Identity() { component = "sigma2" }); 
OpPoisson.EquationComponents["c3"].Add(new Divergence_strong()); 
OpPoisson.Commit();

Markdown("We create mappings $[\\sigma_1, \\sigma_2, u ]$:\nthree different combinations of DG orders will be investigated:\n\n- equal order: the same polynomial degree for $u$ and $\\vec{\\sigma}$\n- mixed order: the degree of $u$ is lower than the degree \n      of $\\vec{\\sigma}$.\n- `strange' order: the degree of $u$ is higher than the degree of \n      $\\vec{\\sigma}$.\n");

var b3         = new Basis(grd2D, 3); 
var b2         = new Basis(grd2D, 2); 
var b4         = new Basis(grd2D, 4); 
var EqualOrder = new UnsetteledCoordinateMapping(b3,b3,b3); 
var MixedOrder = new UnsetteledCoordinateMapping(b4,b4,b3); 
var StrngOrder = new UnsetteledCoordinateMapping(b2,b2,b3);
CellBreak();

var MtxPoisson_Equal = OpPoisson.ComputeMatrix(EqualOrder, null, EqualOrder); 
var MtxPoisson_Mixed = OpPoisson.ComputeMatrix(MixedOrder, null, MixedOrder); 
var MtxPoisson_Strng = OpPoisson.ComputeMatrix(StrngOrder, null, StrngOrder);

Markdown("We show that the matrices are symmetric \n(use e.g. **SymmetryDeviation(...)**), but indefinite\n(use e.g. **IsDefinite(...)**).");

double symDev_Equal = MtxPoisson_Equal.SymmetryDeviation();
Display(symDev_Equal);
CellBreak();

double symDev_Mixed = MtxPoisson_Mixed.SymmetryDeviation();
Display(symDev_Mixed);
CellBreak();

double symDev_Strng = MtxPoisson_Strng.SymmetryDeviation();
Display(symDev_Strng);
CellBreak();

Display(MtxPoisson_Equal.IsDefinite());
CellBreak();

Display(MtxPoisson_Mixed.IsDefinite());
CellBreak();

Display(MtxPoisson_Strng.IsDefinite());
CellBreak();

/// BoSSScmdSilent BoSSSexeSilent
NUnit.Framework.Assert.LessOrEqual(symDev_Equal, 1.0e-8);
NUnit.Framework.Assert.LessOrEqual(symDev_Mixed, 1.0e-8);
NUnit.Framework.Assert.LessOrEqual(symDev_Strng, 1.0e-8);

Markdown("# 6 Advanced topics");

Markdown("## Algebraic reduction\n\nSince the top-left corner of our matrix \n$$\n\\left[ \\begin{array}{cc}\n1   & B \\\\\nB^T & 0 \n\\end{array} \\right]\n$$\nis actually very easy to eliminate the variable $\\vec{\\sigma}$\nfrom our system algebraically. \nThe matrix of the reduces system is obviously $B^T \\cdot B$.");

Markdown("# Extraction of sub-matrices and elimination\nFrom the mapping, we can actually obtain index-lists for each variable,\nwhich can then be used to extract sub-matrices from \n**MtxPoisson\\_Equal**, **MtxPoisson\\_Mixed**, resp. \n**MtxPoisson\\_Strng**.");

long[] SigmaIdx_Equal = EqualOrder.GetSubvectorIndices(true, 0,1); 
long[] uIdx_Equal     = EqualOrder.GetSubvectorIndices(true, 2); 
long[] SigmaIdx_Mixed = MixedOrder.GetSubvectorIndices(true, 0,1); 
long[] uIdx_Mixed     = MixedOrder.GetSubvectorIndices(true, 2); 
long[] SigmaIdx_Strng = StrngOrder.GetSubvectorIndices(true, 0,1); 
long[] uIdx_Strng     = StrngOrder.GetSubvectorIndices(true, 2);

Markdown("The extraction of the sub-matrix and the elimination, for the equal order: ");

var MtxPoissonRed_Equal =  
      MtxPoisson_Equal.GetSubMatrix(uIdx_Equal, SigmaIdx_Equal)  // -Divergence 
    * MtxPoisson_Equal.GetSubMatrix(SigmaIdx_Equal, uIdx_Equal); // Gradient

Markdown("Finally, we also\ncreate the reduced system for the mixed and the strange \norder, test for the definiteness of the reduced system.\n\nEqual and mixed order are positive definite, while the strange order\nis indefinite - a clear indication that something ist wrong:");

var MtxPoissonRed_Mixed =  
      MtxPoisson_Mixed.GetSubMatrix(uIdx_Mixed, SigmaIdx_Mixed)  // -Divergence 
    * MtxPoisson_Mixed.GetSubMatrix(SigmaIdx_Mixed, uIdx_Mixed); // Gradient   
var MtxPoissonRed_Strng =  
      MtxPoisson_Strng.GetSubMatrix(uIdx_Strng, SigmaIdx_Strng)  // -Divergence 
    * MtxPoisson_Strng.GetSubMatrix(SigmaIdx_Strng, uIdx_Strng); // Gradient
CellBreak();

bool isdef_red_Equal = MtxPoissonRed_Equal.IsDefinite();
Display(isdef_red_Equal);
CellBreak();

bool isdef_red_Mixed = MtxPoissonRed_Mixed.IsDefinite();
Display(isdef_red_Mixed);
CellBreak();

bool isdef_red_Strng = MtxPoissonRed_Strng.IsDefinite();
Display(isdef_red_Strng);
CellBreak();

/// BoSSScmdSilent BoSSSexeSilent
NUnit.Framework.Assert.IsTrue(isdef_red_Equal);
NUnit.Framework.Assert.IsTrue(isdef_red_Mixed);
NUnit.Framework.Assert.IsFalse(isdef_red_Strng);

Markdown("We compute the condition number of all three matrices; we observe that\nthe mixed as well as the equal-order discretization result give rather \nmoderate condition numbers. \n\nFor the strange orders, the condition number\nof the system is far to high:");

double condest_Mixed = MtxPoissonRed_Mixed.condest();
Display(condest_Mixed);
CellBreak();

double condest_Equal = MtxPoissonRed_Equal.condest();
Display(condest_Equal);
CellBreak();

double condest_Strng = MtxPoissonRed_Strng.condest();
Display(condest_Strng);
CellBreak();

/// BoSSScmdSilent BoSSSexeSilent
NUnit.Framework.Assert.LessOrEqual(condest_Mixed, 1e5);
NUnit.Framework.Assert.LessOrEqual(condest_Equal, 1e5);
NUnit.Framework.Assert.Greater(condest_Strng, 1e10);
CellBreak();

BoSSSshell.End();

// fba:definition-start cell-5
abstract public class BaseDivergence :  
        BoSSS.Foundation.IEdgeForm, // edge integrals 
        BoSSS.Foundation.IVolumeForm     // volume integrals 
{ 
    /// We don't use parameters (e.g. variable viscosity, ...)
    /// at this point: so the parameter list can be null, resp. empty:
    public IList<string> ParameterOrdering {  
        get { return null; }  
    } 
 
    /// But we have a vector argument variable, 
    /// $ [ \sigma_1, \sigma_2 ] = \vec{\sigma} $
    /// (our trial function):
    public IList<String> ArgumentOrdering {  
        get { return new string[] { "sigma1", "sigma2" }; }  
    } 
 
    public TermActivationFlags VolTerms { 
        get { 
            return TermActivationFlags.AllOn; 
        } 
    } 
 
    public TermActivationFlags InnerEdgeTerms { 
        get { 
            return (TermActivationFlags.AllOn);  
        } 
    } 
 
    public TermActivationFlags BoundaryEdgeTerms { 
       get { 
           return TermActivationFlags.AllOn; 
        } 
    } 
 
    /// The following functions cover the actual math.
    /// For any discretization of the divergence-operator, we have to specify:
    /// \begin{itemize}
    ///    \item a volume integrand,
    ///    \item an edge integrand for inner edges, i.e. on $ \Gamma_i$,
    ///    \item an edge integrand for boundary edges, 
    ///          i.e. on $\partial \Omega$.
    /// \end{itemize}
    /// These functions are declared as \code{abstract}, meaning that one has 
    /// to specify them in classes derived from \code{BaseLaplace}.
 
    abstract public double VolumeForm(ref CommonParamsVol cpv,  
           double[] U, double[,] GradU,  
           double V, double[] GradV);         
 
    abstract public double InnerEdgeForm(ref CommonParams inp,  
        double[] U_IN, double[] U_OT, double[,] GradU_IN, double[,] GradU_OT,  
        double V_IN, double V_OT, double[] GradV_IN, double[] GradV_OT); 
 
    abstract public double BoundaryEdgeForm(ref CommonParamsBnd inp,  
        double[] U_IN, double[,] GradU_IN, double V_IN, double[] GradV_OT); 
}
// fba:definition-end cell-5

// fba:definition-start cell-6
/// We are going to use both, Dirichlet- and Neumann-boundary conditions
/// in this exercise; the function \code{IsDirichletBndy} is used to
/// specify the type of boundary condition at point \code{X}:
static class BndyMap {
static public Func<double[],bool> IsDirichletBndy = delegate(double[] X) { 
    double x = X[0]; 
    double y = X[1]; 
    if(Math.Abs(x - (-1.0)) < 1.0e-8) 
        return true;     
    if(Math.Abs(y - (-1.0)) < 1.0e-8) 
        return true;     
    return false; 
};
}
// fba:definition-end cell-6

// fba:definition-start cell-8
class Divergence_cendiff : BaseDivergence { 
 
 
    /// The volume form is equal to 
    /// $ -\vec{\sigma} \cdot \nabla v$:
    override public double VolumeForm(ref CommonParamsVol cpv,  
        double[] Sigma, double[,] GradSigma,  
        double V, double[] GradV) { 
        double Acc = 0; 
        for(int d = 0; d < cpv.D; d++) { 
            Acc -= Sigma[d]*GradV[d]; 
        } 
        return Acc; 
    } 
 
    /// At the cell boundaries, we use a central-difference-flux,
    /// i.e. $\mean{\vec{\sigma}} \cdot \vec{n}_{\Gamma} \jump{v}$:
    override public double InnerEdgeForm(ref CommonParams inp,  
        double[] Sigma_IN, double[] Sigma_OT, double[,] GradSigma_IN, double[,] GradSigma_OT,  
        double V_IN, double V_OT, double[] GradV_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
        for(int d = 0; d < inp.D; d++) { 
            Acc += 0.5*(Sigma_IN[d] + Sigma_OT[d])*inp.Normal[d]*(V_IN - V_OT); 
        } 
        return Acc; 
    } 
 
    override public double BoundaryEdgeForm(ref CommonParamsBnd inp,  
        double[] Sigma_IN, double[,] GradSigma_IN, double V_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
 
        if(BndyMap.IsDirichletBndy(inp.X)) { 
            /// Dirichlet-boundary: by taking the inner value of $\vec{\sigma}$, 
            /// this is a free boundary with respect to $\vec{\sigma}$.
            for(int d = 0; d < inp.D; d++) { 
                Acc += Sigma_IN[d]*inp.Normal[d]*V_IN; 
            } 
        } else { 
            /// Neumann-boundary
            double gNeu = 0.0; 
            Acc += gNeu*V_IN; 
        } 
        return Acc; 
    } 
}
// fba:definition-end cell-8

// fba:definition-start cell-10
class Divergence_strong : BaseDivergence { 
 
    /// We have to implement \code{VolumeForm},
    /// \emph{InnerEdgeForm} and \code{BoundaryEdgeForm}:
    override public double VolumeForm(ref CommonParamsVol cpv,  
        double[] Sigma, double[,] GradSigma,  
        double V, double[] GradV) { 
        double Acc = 0; 
        for(int d = 0; d < cpv.D; d++) { 
            Acc -= GradSigma[d,d]*V; 
        } 
        return Acc; 
    } 
 
    override public double InnerEdgeForm(ref CommonParams inp,  
        double[] Sigma_IN, double[] Sigma_OT, double[,] GradSigma_IN, double[,] GradSigma_OT,  
        double V_IN, double V_OT, double[] GradV_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
        for(int d = 0; d < inp.D; d++) { 
            Acc += 0.5*(V_IN + V_OT)*(Sigma_IN[d] - Sigma_OT[d])*inp.Normal[d]; 
        } 
        return Acc; 
    } 
 
    override public double BoundaryEdgeForm(ref CommonParamsBnd inp,  
        double[] Sigma_IN, double[,] GradSigma_IN, double V_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
 
        if(BndyMap.IsDirichletBndy(inp.X)) { 
            Acc = 0;
        } else { 
            double gNeu = 0.0; 
            for(int d = 0; d < inp.D; d++) { 
                Acc += Sigma_IN[d]*inp.Normal[d]*V_IN; 
            } 
            Acc -= gNeu*V_IN; 
        } 
        return Acc; 
    } 
}
// fba:definition-end cell-10

// fba:definition-start cell-17
class Gradient_d : 
        BoSSS.Foundation.IEdgeForm, // edge integrals 
        BoSSS.Foundation.IVolumeForm     // volume integrals 
{ 
    public Gradient_d(int _d) { 
        this.d = _d; 
    } 
 
    /// The component index of the gradient:
    int d; 
 
    /// As ususal, we do not use parameters:
    public IList<string> ParameterOrdering {  
        get { return null; }  
    } 
 
    /// We have one argument $u$:
    public IList<String> ArgumentOrdering {  
        get { return new string[] { "u" }; }  
    } 
 
    public TermActivationFlags VolTerms { 
        get { return TermActivationFlags.AllOn; } 
    } 
 
    public TermActivationFlags InnerEdgeTerms { 
        get { return (TermActivationFlags.AllOn); } 
    } 
 
    public TermActivationFlags BoundaryEdgeTerms { 
       get { return TermActivationFlags.AllOn; } 
    } 
 
    /// Now, we implement 
    /// \begin{itemize}
    ///    \item the volume form $u \vec{e}_d \cdot \nabla v$
    ///    \item the boundary form 
    ///       $\mean{u \ \vec{e}_d} \cdot \vec{n}_\Gamma \jump{v}$
    /// \end{itemize}
    public double VolumeForm(ref CommonParamsVol cpv,  
           double[] U, double[,] GradU,  
           double V, double[] GradV) { 
 
        double Acc = 0; 
        Acc -= U[0]*GradV[this.d]; 
        return Acc; 
    }         
 
    public double InnerEdgeForm(ref CommonParams inp,  
        double[] U_IN, double[] U_OT, double[,] GradU_IN, double[,] GradU_OT,  
        double V_IN, double V_OT, double[] GradV_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
        Acc += 0.5*(U_IN[0] + U_OT[0])*inp.Normal[this.d]*(V_IN - V_OT); 
        return Acc;   
     } 
 
    public double BoundaryEdgeForm(ref CommonParamsBnd inp,  
        double[] U_IN, double[,] GradU_IN, double V_IN, double[] GradV_OT) { 
 
        double Acc = 0; 
        if(BndyMap.IsDirichletBndy(inp.X)) { 
            double u_Diri = 0.0; 
            Acc += u_Diri*inp.Normal[this.d]*V_IN; 
        } else { 
            Acc += U_IN[0]*inp.Normal[this.d]*V_IN; 
        } 
        return Acc;               
    } 
}
// fba:definition-end cell-17

// fba:definition-start cell-23
public class Identity :  
        BoSSS.Foundation.IVolumeForm  
{ 
    public IList<string> ParameterOrdering {  
        get { return new string[0]; }  
    } 
 
    public string component;  
 
    public IList<String> ArgumentOrdering {  
        get { return new string[] { component }; }  
    } 
 
    public TermActivationFlags VolTerms { 
        get { 
            return TermActivationFlags.AllOn; 
        } 
    } 
 
    public double VolumeForm(ref CommonParamsVol cpv,  
           double[] U, double[,] GradU,  
           double V, double[] GradV) { 
        return U[0]*V;            
    } 
}
// fba:definition-end cell-23
