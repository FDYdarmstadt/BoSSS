using System;
using System.Collections.Generic;
using System.Text;

namespace BoSSS.Solution.Statistic {
    
    
    /// <summary>
    /// Switch between various norms in which spatial convergence can be measured;
    /// There are two general concepts for computing 
    /// the norm between two DG fields on different meshes:
    /// - Embedded: in a comparison of two DG fields, the one on the coarser mesh is projected onto the finer mesh.
    ///   It is required that the coarser mesh is embedded in the finer one, which makes the projection exact (i.e. an injection).
    ///   Then the norm (of the difference) between the two DG fields is computed on the finer mesh.
    /// - Approximate: if meshes are not embedded, one can still compute the norm w.r.t. quadrature nodes on the fine mesh.
    ///   The DG field on the coarser mesh is evaluated at these points, but one might run into aliasing in-accuracies 
    ///   if the meshes are not perfectly embedded.
    ///   **This approach is recommended for curved cells meshes.**
    /// </summary>
    public enum NormType {

        /// <summary>
        /// Norm by <see cref="DGFieldComparisonEmbedded.ComputeErrors_L2(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]}, bool)"/>; 
        /// very accurate, but requires geometrically embedded meshes
        /// </summary>
        L2_embedded,

        /// <summary>
        /// Norm by <see cref="DGFieldComparisonEmbedded.ComputeErrors_L2noMean(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]})"/>; 
        /// very accurate, but requires geometrically embedded meshes
        /// </summary>
        L2noMean_embedded,

        /// <summary>
        /// Norm by <see cref="DGFieldComparisonEmbedded.ComputeErrors_H1(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]})"/>; 
        /// very accurate, but requires geometrically embedded meshes
        /// </summary>
        H1_embedded,

        /// <summary>
        /// Norm computed by <see cref="DGFieldComparisonNonEmb.ComputeErrors_L2(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]})"/>
        /// less accurate than <see cref="L2_embedded"/>, but provides results on arbitrary meshes
        /// </summary>
        L2_approximate,

        /// <summary>
        /// Approximate comparison, the mean value (average) of the DG fields is ignored.
        /// This is typically used for comparing pressure in incompressible simulations.
        /// 
        /// Norm computed by <see cref="DGFieldComparisonNonEmb.ComputeErrors_L2noMean(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]})"/>.
        /// </summary>
        L2noMean_approximate,


        /// <summary>
        /// Approximate comparison in the H1-Norm (Sobolev-Norm, i.e. L2-norm plus L2-norm of the gradient).
        /// 
        /// Norm computed by <see cref="DGFieldComparisonNonEmb.ComputeErrors_H1(IList{IEnumerable{Foundation.DGField}}, out double[], out Dictionary{string, long[]}, out Dictionary{string, double[]})"/>
        /// </summary>
        H1_approximate,

        /// <summary>
        /// L2 norm, method automatic: <see cref="L2_embedded"/> if the meshes are nested and not curved
        /// (<see cref="MeshNesting.AreNested"/>), else <see cref="L2_approximate"/>.
        /// On nested, non-curved meshes, both methods evaluate the same integral, the embedded one is cheaper (and exact);
        /// "automatic" is therefore a performance/robustness choice, not a choice of a different quantity.
        /// </summary>
        L2,

        /// <summary>
        /// L2 norm without the mean value (for XDG fields: one mean over all species), method automatic,
        /// see <see cref="L2"/>, <see cref="L2noMean_embedded"/>, <see cref="L2noMean_approximate"/>.
        /// </summary>
        L2noMean,

        /// <summary>
        /// H1 norm (L2 norm plus L2 norm of the broken gradient), method automatic,
        /// see <see cref="L2"/>, <see cref="H1_embedded"/>, <see cref="H1_approximate"/>.
        /// </summary>
        H1
    }

    /// <summary>
    /// Utilities for <see cref="NormType"/>: a <see cref="NormType"/> combines a norm (L2, L2 without mean, H1)
    /// and a method (embedded, approximate, or automatic).
    /// </summary>
    public static class NormTypeExtensions {

        /// <summary>
        /// true for the method-automatic members <see cref="NormType.L2"/>, <see cref="NormType.L2noMean"/>, <see cref="NormType.H1"/>
        /// </summary>
        public static bool IsAutomatic(this NormType nt) {
            return nt == NormType.L2 || nt == NormType.L2noMean || nt == NormType.H1;
        }

        /// <summary>
        /// true for the embedded members
        /// </summary>
        public static bool IsEmbedded(this NormType nt) {
            return nt == NormType.L2_embedded || nt == NormType.L2noMean_embedded || nt == NormType.H1_embedded;
        }

        /// <summary>
        /// true for the approximate members
        /// </summary>
        public static bool IsApproximate(this NormType nt) {
            return nt == NormType.L2_approximate || nt == NormType.L2noMean_approximate || nt == NormType.H1_approximate;
        }

        /// <summary>
        /// Resolves the method: explicit members are returned unchanged; automatic members become
        /// embedded if <paramref name="nested"/>, else approximate.
        /// </summary>
        public static NormType Resolve(this NormType nt, bool nested) {
            switch(nt) {
                case NormType.L2: return nested ? NormType.L2_embedded : NormType.L2_approximate;
                case NormType.L2noMean: return nested ? NormType.L2noMean_embedded : NormType.L2noMean_approximate;
                case NormType.H1: return nested ? NormType.H1_embedded : NormType.H1_approximate;
                default: return nt;
            }
        }
    }
}
