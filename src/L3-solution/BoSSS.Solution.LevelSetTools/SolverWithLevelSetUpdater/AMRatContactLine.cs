/* =======================================================================
Copyright 2017 Technische Universitaet Darmstadt, Fachgebiet fuer Stroemungsdynamik (chair of fluid dynamics)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/

using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using ilPSP;
using System;
using System.Collections;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.Serialization;
using System.Text;
using System.Threading.Tasks;

namespace BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater {

    /// <summary>
    /// refinement on cells which contain the Contact-Line 
    /// only taking boundary edges into account, for contactlines between multiple levelsets <see cref="AMRatInnerContactLine"/>
    /// </summary>
    [Serializable]
    public class AMRatContactLine : AMRLevelIndicatorWithLevelset {

        public int[] levelSets; // null all level set intersections, otherwise only between those specified
        public byte[] edgeTags; // null all boundaries, otherwise those specified
        public override int[] DesiredCellChanges() {

            int J = GridData.CellPartitioning.LocalLength;
            int[] levels = new int[J];

            CellMask ccMask = CellMask.GetEmptyMask(GridData);
            // cut cell masks for level sets
            if(levelSets != null) {
                foreach(int ls in levelSets) {
                    ccMask = ccMask.Union(this.LsTrk.Regions.GetCutCellMask4LevSet(ls));
                }
            } else {
                ccMask = ccMask.Union(this.LsTrk.Regions.GetCutCellMask());
            }
            
            CellMask bMask = CellMask.GetEmptyMask(GridData);
            // boundary masks
            if (edgeTags != null) {
                foreach (byte tag in edgeTags) {

                    BitArray boundaryCells = new BitArray(J);

                    var Edges = GridData.BoundaryEdges;
                    int E = Edges.NoOfItemsLocally;
                    // loop over all Edges
                    foreach(Chunk ch in Edges) {
                        foreach(int e in ch.Elements) {
                            int Cel = GridData.Edges.CellIndices[e, 0];
                            if (edgeTags.Contains(GridData.Edges.EdgeTags[e])) {
                                boundaryCells[Cel] = true;
                            }
                        }
                    }
                    bMask = bMask.Union(new CellMask(GridData, boundaryCells));
                }
            } else {
                bMask = bMask.Union(GridData.BoundaryCells.VolumeMask);
            }

            // get the contactline cell
            CellMask clMask = bMask.Intersect(ccMask);

            int cellsToRefine = 0;
            int cellsToCoarse = 0;
            Cell[] cells = GridData.Grid.Cells;
            for (int j = 0; j < J; j++) {
                int currentLevel = cells[j].RefinementLevel;
                if (clMask.Contains(j) && currentLevel < maxRefinementLevel) {
                    levels[j] = 1;
                    cellsToRefine++;
                } else if (!clMask.Contains(j) && currentLevel > 0) {
                    levels[j] = -1;
                    cellsToCoarse++;
                }
            }

            return levels;
        }
    }

    /// <summary>
    /// AMR at levelset/levelset intersections (inner contactlines)
    /// </summary>
    [Serializable]
    [DataContract]
    public class AMRatInnerContactLine : AMRLevelIndicatorWithLevelset {

        [DataMember]
        public int[] levelSets; // null all level set intersections, otherwise only between those specified.
                                // If only one is selected, intersection between this one and other levelsets are taken into account,
                                // but intersections not involving this are not

        [DataMember]
        public int FieldWidth = 0; // also refine cells arround level set intersection

        public override int[] DesiredCellChanges() {

            int J = GridData.CellPartitioning.LocalLength;
            int[] levels = new int[J];

            CellMask clMask = CellMask.GetEmptyMask(GridData);

            if (levelSets == null) {
                levelSets = Enumerable.Range(0, this.LsTrk.LevelSets.Count).ToArray();
            }

            if (levelSets.Length > 1) {
                for (int i = 0; i < levelSets.Length; i++) {
                    CellMask ccMask = this.LsTrk.Regions.GetNearMask4LevSet(levelSets.First(), FieldWidth);
                    foreach (int ls in levelSets.Skip(i + 1)) {
                        clMask = clMask.Union(ccMask.Intersect(this.LsTrk.Regions.GetNearMask4LevSet(ls, FieldWidth)));
                    }
                }
            } else {
                // only one level set specified, refine all intersections, this one has with any other
                CellMask ccMask = this.LsTrk.Regions.GetNearMask4LevSet(levelSets[0], FieldWidth);
                levelSets = Enumerable.Range(0, this.LsTrk.LevelSets.Count).Except(levelSets).ToArray();
                foreach (int ls in levelSets) {
                    clMask = clMask.Union(ccMask.Intersect(this.LsTrk.Regions.GetNearMask4LevSet(ls, FieldWidth)));
                }
            }


            int cellsToRefine = 0;
            int cellsToCoarse = 0;
            Cell[] cells = GridData.Grid.Cells;
            for (int j = 0; j < J; j++) {
                int currentLevel = cells[j].RefinementLevel;
                if (clMask.Contains(j) && currentLevel < maxRefinementLevel) {
                    levels[j] = 1;
                    cellsToRefine++;
                } else if (!clMask.Contains(j) && currentLevel > 0) {
                    levels[j] = -1;
                    cellsToCoarse++;
                }
            }

            return levels;
        }
    }

    /// <summary>
    /// AMR around the inner contact line (intersection of two level sets), based on a geometric distance estimate
    /// and with hysteresis between refinement and coarsening.
    /// The distance of a cell center to the contact line is estimated as d = max_k |phi_k| / |grad phi_k| over the two level sets
    /// (first order; exact for planes, underestimates by up to 1/sin(angle between the interfaces) otherwise).
    /// - refinement (+1): d &lt; <see cref="RefineWidth"/> * h, h the size of the cell, up to <see cref="AMRLevelIndicator.maxRefinementLevel"/>;
    /// - coarsening (-1): d &gt; <see cref="CoarsenWidth"/> * h_parent, h_parent = 2 h the size of the parent cell;
    ///   a group of sibling cells is only coarsened if all of them are marked (see GridRefinementController).
    /// In contrast to <see cref="AMRatInnerContactLine"/>, the criterion does not count cells in the near band of the level set tracker
    /// (which changes when cells are split, so that freshly refined cells may be coarsened in the next time step and refined again, i.e. oscillate);
    /// it is also not limited by the width of the tracker's near band.
    /// The distance is computed from the DG level sets of the solver's <see cref="LevelSetUpdater"/>, which are valid in the whole domain;
    /// the continuous level sets of the tracker are set to +/- 1 outside the near band by the continuity projection
    /// (the tracker's level sets are only used if there is no level-set updater; then, cells without level-set gradient are left unchanged).
    /// </summary>
    [Serializable]
    [DataContract]
    public class AMRnearInnerContactLine : AMRLevelIndicatorWithLevelset {

        /// <summary>
        /// indices of the two level sets whose intersection is the contact line
        /// </summary>
        [DataMember]
        public int[] levelSets = new[] { 0, 1 };

        /// <summary>
        /// cells with d &lt; RefineWidth * h are refined (h: cell size); all cells touched by the contact line have d below about 0.87 h (half diagonal of a cube)
        /// </summary>
        [DataMember]
        public double RefineWidth = 1.5;

        /// <summary>
        /// cells with d &gt; CoarsenWidth * h_parent are coarsened (h_parent: size of the parent cell);
        /// must be at least RefineWidth + 0.45 (half diagonal of a child in units of the parent size), so that freshly refined cells are not coarsened again
        /// </summary>
        [DataMember]
        public double CoarsenWidth = 2.5;

        public override int[] DesiredCellChanges() {
            if(levelSets == null || levelSets.Length != 2)
                throw new NotSupportedException("AMRnearInnerContactLine: exactly two level sets are required.");
            if(CoarsenWidth < RefineWidth + 0.45)
                throw new ArgumentException($"AMRnearInnerContactLine: CoarsenWidth ({CoarsenWidth}) must be at least RefineWidth + 0.45 ({RefineWidth + 0.45}), otherwise freshly refined cells may be coarsened again.");

            int J = GridData.CellPartitioning.LocalLength;
            int D = GridData.SpatialDimension;
            var hMin = GridData.iGeomCells.h_min;
            Cell[] cells = GridData.Grid.Cells;

            // distance estimate of the cell centers to the contact line; NaN: unknown (no level-set gradient)
            double[] dist = new double[J];
            var phiVal = MultidimensionalArray.Create(1, 1);
            var phiGrad = MultidimensionalArray.Create(1, 1, D);
            foreach(int iLs in levelSets) {
                DGField phi = GetDistanceLevelSet(iLs);

                for(int j = 0; j < J; j++) {
                    NodeSet center = GridData.iGeomCells.RefElements[GridData.iGeomCells.GetRefElementIndex(j)].Center;
                    phi.Evaluate(j, 1, center, phiVal);
                    phi.EvaluateGradient(j, 1, center, phiGrad);

                    double gradNorm = 0;
                    for(int d = 0; d < D; d++)
                        gradNorm += phiGrad[0, 0, d] * phiGrad[0, 0, d];
                    gradNorm = Math.Sqrt(gradNorm);

                    double dist_iLs = gradNorm > 1e-12 ? Math.Abs(phiVal[0, 0]) / gradNorm : double.NaN;
                    dist[j] = Math.Max(dist[j], dist_iLs); // NaN if any is NaN
                }
            }

            int[] levels = new int[J];
            for(int j = 0; j < J; j++) {
                int currentLevel = cells[j].RefinementLevel;
                double h = hMin[j];
                if(currentLevel > maxRefinementLevel) {
                    levels[j] = -1;
                } else if(double.IsNaN(dist[j])) {
                    // no information: leave the cell as it is
                } else if(dist[j] < RefineWidth * h) {
                    if(currentLevel < maxRefinementLevel)
                        levels[j] = 1;
                } else if(currentLevel > 0 && dist[j] > CoarsenWidth * 2.0 * h) {
                    levels[j] = -1;
                }
            }

            return levels;
        }

        /// <summary>
        /// the DG level set with index <paramref name="iLs"/> of the solver's <see cref="LevelSetUpdater"/> (valid in the whole domain), if there is one;
        /// otherwise the level set of the tracker
        /// </summary>
        DGField GetDistanceLevelSet(int iLs) {
            // the field LsUpdater is declared in the generic SolverWithLevelSetUpdater<T> (and SimpleSolverWithLevelSetUpdater<T>)
            var updater = this.SolverMain?.GetType().GetField("LsUpdater")?.GetValue(this.SolverMain) as LevelSetUpdater;
            if(updater != null) {
                foreach(DualLevelSet dls in updater.LevelSets.Values) {
                    if(dls.LevelSetIndex == iLs && dls.DGLevelSet != null)
                        return dls.DGLevelSet;
                }
            }

            var phi = this.LsTrk.LevelSets[iLs] as DGField;
            if(phi == null)
                throw new NotSupportedException("AMRnearInnerContactLine: level set " + iLs + " is not a DG field.");
            return phi;
        }

        /// <summary>
        /// comparison
        /// </summary>
        public override bool Equals(object obj) {
            if(!base.Equals(obj))
                return false;
            var other = (AMRnearInnerContactLine)obj;
            return this.RefineWidth == other.RefineWidth
                && this.CoarsenWidth == other.CoarsenWidth
                && (this.levelSets ?? new int[0]).SequenceEqual(other.levelSets ?? new int[0]);
        }

        /// <summary>
        ///
        /// </summary>
        public override int GetHashCode() {
            return base.GetHashCode();
        }
    }
}
