using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Quadrature;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using BoSSS.Solution.Statistic;
using ilPSP;
using MPI.Wrappers;
using System;
using System.Collections;
using System.Collections.Generic;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Re-definition of the fluid level set \f$ \varphi \f$ (level set 0, liquid-gas interface) inside the solid after each level-set step,
    /// see <see cref="ZLS_Control.FluidLevelSetC1ExtensionDepth"/> and <see cref="StokesExtensionEvolver.LevelSetPostProcessing"/>:
    /// a smooth continuation from the solid surface along the normals of the solid level set \f$ \psi \f$ (positive in the solid),
    /// \f[
    ///    \varphi(\mathbf x) := \varphi(\mathbf x_s) + L \tanh\Big(\frac{d}{L}\Big)\, \nabla\varphi(\mathbf x_s) \cdot \mathbf n, \qquad
    ///    \mathbf x_s = \mathbf x - \psi(\mathbf x) \frac{\nabla\psi(\mathbf x)}{|\nabla\psi(\mathbf x)|^2}, \quad
    ///    d = \frac{\psi(\mathbf x)}{|\nabla\psi(\mathbf x)|}, \quad \mathbf n = \frac{\nabla\psi(\mathbf x)}{|\nabla\psi(\mathbf x)|}
    ///    \quad \text{for } \psi(\mathbf x) > 0
    /// \f]
    /// (foot point by one Newton step onto \f$ \psi = 0 \f$, depth \f$ d \f$, \f$ L \f$ = <see cref="ZLS_Control.FluidLevelSetC1ExtensionDepth"/>).
    /// Value and normal derivative are continuous across the solid surface (first-order Taylor continuation for \f$ d \ll L \f$), so the zero
    /// contour continues the liquid-gas interface into the solid, without a kink at the contact line; for \f$ d \gg L \f$ the
    /// change saturates, which keeps new zero contours out of the deep solid. Near the contact line, the normal derivative of the contact line
    /// and a shorter saturation depth are used (see the safeguards below).
    /// </summary>
    /// <remarks>
    /// Reason: inside the solid, the fluid level set has no physical meaning and is only moved by the extension velocity, which is constrained on
    /// the liquid-gas interface only; there it accumulated folds, islands and zero contours along the bottom of the solid layer, which gave
    /// degenerate double-cut cells (singular change-of-basis blocks, `.agent/miao/gnbc-reaction/FINDINGS.md`, sections 5 to 7).
    /// A continuation constant along the normals (tried before) gives a kink of the zero contour at the contact line (the angle jumps from the
    /// contact angle to 90 deg), which the polynomials of the contact-line cells cannot represent.
    ///
    /// Processed: all cells which contain solid (DG solid level set positive at a quadrature node), including the cells in which the liquid-gas
    /// interface crosses the fluid part (contact-line cells).
    /// In cells cut by the solid surface, the polynomial is fitted by weighted least squares: fluid part to its old values (weight
    /// <see cref="FluidWeight"/>), solid part to the continued values (weight 1); the cell is left unchanged if the sign of the fluid part would
    /// change, and, in cells with the liquid-gas interface, if the interface in the fluid part would move (<see cref="InterfaceCellSignTolerance"/>,
    /// <see cref="InterfaceCellChangeTolerance"/>). Including the contact-line cells (since 2026-11-15, c1i) keeps their solid part consistent with
    /// the continuation; when they were skipped, the motion of the contact line sheared their polynomial, and the angle at the contact line seen by
    /// the GNBC deviated from the interface in the direction of the motion, so that the contact line moved on past the equilibrium angle.
    /// Values and gradients at the foot points are taken from the level set before the modification (MPI-parallel point evaluation).
    /// Only affine-linear cells are processed.
    ///
    /// Safeguards (2026-11-14/15, from the failures of the first versions, `.agent/miao/gnbc-reaction/FINDINGS.md`, sections 7 and 8):
    /// - the zero set in the solid is created only by the continuation of the interface from the contact line: on the side on which it
    ///   continues into the solid (sign of the level set opposite to the normal derivative \f$ g \f$ at the contact-line cells, the gas side
    ///   for contact angles below 90 deg) and within the distance \f$ L \f$ from a contact-line cell, the continuation uses the normal derivative
    ///   \f$ g \f$ of the contact-line cells (Gaussian-weighted average, one value per contact line) instead of the local one at the foot point,
    ///   \f$ \varphi(\mathbf x_s) + P(d)\, g\, w(r) \f$, \f$ r = |\varphi(\mathbf x_s)| / (P_{\max} |g|) \f$,
    ///   \f$ w = 1 \f$ for \f$ r \le 1 \f$, smoothly 0 at \f$ r = 2 \f$; its zero set is the single graph \f$ P(d) = P_{\max} r \f$
    ///   over the foot points with \f$ r < 1 \f$ (no islands or strips, which the local normal derivative gave where it changes sign
    ///   along the surface, e.g. for contact angles near 90 deg or behind a moving contact line);
    /// - depth profile \f$ P(d) = d \f$ for \f$ d \le h \f$ and \f$ h + L_{\mathrm{eff}} \tanh((d - h) / L_{\mathrm{eff}}) \f$ below
    ///   (\f$ P_{\max} = h + L_{\mathrm{eff}} \f$; \f$ h \f$: size of the contact-line cell), with the bending length
    ///   \f$ L_{\mathrm{eff}} = \min(L, h \tan\alpha) \f$ (\f$ \alpha \f$: acute angle between the interface and the solid surface): the continued
    ///   contour is the straight continuation of the interface over the depth of one cell and then turns towards the normal (C1) within about
    ///   one more cell (horizontal extent \f$ (h + L_{\mathrm{eff}}) \cot\alpha \le h \cot\alpha + h \f$). With a fixed \f$ L \f$ it ran nearly
    ///   tangential just below the surface for several cells at small angles and along the flank of the wetting ridge, and the continuity
    ///   projection pulled it into the fluid (thin liquid/gas slivers, failed agglomeration, singular change-of-basis blocks); with the bend
    ///   directly below the contact line (no straight part, c1f-c1i), the bend lay in the contact-line cell when the contact line had just
    ///   entered it, the polynomial could not represent it, the contour met the wall steeply and the GNBC saw a too large angle;
    /// - everywhere else, the local normal derivative is used where it increases \f$ |\varphi| \f$ with depth (C1, no zero), otherwise the
    ///   level set is constant along the normal (no zero); near the contact line this is blended with the contact-line continuation
    ///   (weights \f$ w(r) \f$ and a taper from the distance \f$ L/2 \f$ to \f$ L \f$), and both sides of the contact line use the same
    ///   \f$ L_{\mathrm{eff}}\, g \f$ there, so the continued values are continuous below it (a jump there made the per-cell fits overshoot
    ///   next to the zero contour, which gave islands);
    /// - the solid values are relaxed towards the continued ones (<see cref="Relaxation"/>), so the zero set moves less than a cell per step;
    /// - outside the near band of the fluid level set (old tracker state), a cell keeps its sign;
    /// - after the fits, a continuity projection (<see cref="BoSSS.Solution.LevelSetTools.ContinuityProjectionOption.ConstrainedDG"/>) over the
    ///   solid-only cells removes the jumps between the independently fitted cells, so that a zero set close to a cell face lies in a cell.
    /// The level set must be projected onto the continuous one on its whole near band
    /// (<see cref="LevelSetUpdater.SingleLevelSetUpdater.ProjectOnFullNearBand"/>), otherwise its zero set cannot move through solid-only cells.
    /// </remarks>
    class SolidRegionLevelSetC1Extension {

        readonly DGField solidLevelSetDG;
        readonly double saturationDepth;
        int callCount = 0;

        /// <summary>
        /// weight of the fluid part of a cut cell in the least-squares fit, relative to the solid part
        /// </summary>
        public const double FluidWeight = 100.0;

        /// <summary>
        /// Relaxation towards the continued values per level-set step: new = old + <see cref="Relaxation"/> (continued - old) in the solid.
        /// Limits the displacement of the zero set in the solid per time step, which otherwise jumps in the first step from the initial
        /// value (e.g. the circle continued into the solid, at 30 deg about 0.16 away from the contact line at the bottom of the layer) to the
        /// continued contour; after the subsequent mesh adaptation this exceeded the allowed level-set movement of one cell
        /// (LevelSetCFLException in the first step, c1f soft 30). In the quasi-steady state (contact line moving about 1e-4 per step) the lag is
        /// about (1 - Relaxation) / Relaxation of that displacement, far below the cell size; disturbances from the transport decay by the same factor.
        /// </summary>
        public const double Relaxation = 0.2;

        /// <param name="solidLevelSetDG">DG representation of the solid level set (positive in the solid)</param>
        /// <param name="saturationDepth">depth \f$ L \f$ over which the normal derivative is continued</param>
        public SolidRegionLevelSetC1Extension(DGField solidLevelSetDG, double saturationDepth) {
            this.solidLevelSetDG = solidLevelSetDG ?? throw new ArgumentNullException(nameof(solidLevelSetDG));
            if(!(saturationDepth > 0.0))
                throw new ArgumentOutOfRangeException(nameof(saturationDepth), "must be positive");
            this.saturationDepth = saturationDepth;
        }

        class CellWork {
            public int j;
            public QuadRule Rule;
            public MultidimensionalArray PhiOld; // [1, K]
            public bool[] InSolid;              // psi > 0 at the node
            public int[] PointIndex;            // index of the foot point, -1: none
            public double[] Depth;              // d at the node
            public double[][] Normal;           // n at the node
            public double[] FootPointX;         // foot point (flattened: node k at [k * D ... k * D + D - 1])
            public int Sign;                    // sign of the fluid level set on the fluid part; 0: no fluid part
            public bool InNearBand;             // cell in the near band of the fluid level set (old tracker state)
            public bool AllSolid;               // psi > 0 at all nodes (no fluid part)
            public int OldSign;                 // sign of the old level set in the whole cell; 0: changes sign
            public bool InterfaceCell;          // the liquid-gas interface crosses the fluid part (incl. the contact-line cells)
        }

        /// <summary>
        /// Cells in which the liquid-gas interface crosses the fluid part (including the contact-line cells): the fit is accepted only if,
        /// at the fluid nodes, the sign is kept wherever |phi_old| exceeds this fraction of the maximum |phi_old| on the fluid part
        /// (i.e. the interface in the fluid part moves by a small fraction of the cell at most) ...
        /// </summary>
        public const double InterfaceCellSignTolerance = 0.02;

        /// <summary>
        /// ... and if the values at the fluid nodes change by less than this fraction of the maximum |phi_old| on the fluid part.
        /// </summary>
        public const double InterfaceCellChangeTolerance = 0.05;

        int lastInterfaceCells, lastInterfaceCellsModified;

        /// <summary>
        /// MPI-collective; matches <see cref="StokesExtensionEvolver.LevelSetPostProcessing"/>
        /// </summary>
        public void Apply(DualLevelSet levelSet) {
            int modified = Reextend(levelSet);
            callCount++;
            if(levelSet.Tracker.GridDat.MpiRank == 0 && (callCount <= 3 || callCount % 50 == 0)) {
                var sb = new System.Text.StringBuilder();
                int D = levelSet.Tracker.GridDat.SpatialDimension;
                int shown = 0;
                foreach(var c in LastContactLines ?? new List<double[]>()) {
                    if(shown++ >= 4)
                        break;
                    sb.Append(" [x = (");
                    for(int d = 0; d < D; d++)
                        sb.Append((d > 0 ? ", " : "") + c[d].ToString("0.0000", System.Globalization.CultureInfo.InvariantCulture));
                    sb.Append(FormattableString.Invariant($"), dphi/dn = {c[D]:0.000e+00}, alpha = {c[D + 2]:0.0} deg, L_eff = {c[D + 1]:0.0000e+00}]"));
                }
                Console.WriteLine($"Fluid level set: C1 continuation into the solid in {modified} cells (call {callCount}), "
                    + $"of them {lastInterfaceCellsModified} of {lastInterfaceCells} cells with the liquid-gas interface; {LastContactLines?.Count ?? 0} contact-line cells:{sb}");
            }
        }

        /// <summary>
        /// contact-line cells of the last call (all processes): centre, normal derivative of the fluid level set, bending length, angle
        /// </summary>
        List<double[]> LastContactLines;

        /// <summary>
        /// re-definition; returns the global number of modified cells (MPI-collective)
        /// </summary>
        int Reextend(DualLevelSet levelSet) {
            LevelSetTracker tracker = levelSet.Tracker;
            GridData gdat = tracker.GridDat;
            int D = gdat.SpatialDimension;
            DGField phi = levelSet.DGLevelSet;
            DGField psi = solidLevelSetDG;
            int N = phi.Basis.Length;
            int order = 2 * Math.Max(phi.Basis.Degree, psi.Basis.Degree) + 2;
            double L = saturationDepth;

            // cell-local gradient of the fluid level set (before the modification)
            var gradPhi = new DGField[D];
            for(int d = 0; d < D; d++) {
                var g = new SinglePhaseField(phi.Basis, "gradPhi" + d);
                g.Derivative(1.0, phi, d);
                gradPhi[d] = g;
            }

            var cells = new List<CellWork>();
            var footPoints = new List<double[]>();

            // near band of the fluid level set in the old tracker state: only there may the sign change in this step; outside, the continuous
            // level set is set to +/- 1 according to the old sign, so a new zero set there would give a level-set topology error
            BitArray nearBand = tracker.Regions.GetNearMask4LevSet(levelSet.LevelSetIndex, tracker.NearRegionWidth).GetBitMask();
            var contactLineCentresLocal = new List<double>();

            int J = gdat.iLogicalCells.NoOfLocalUpdatedCells;
            for(int j = 0; j < J; j++) {
                if(!gdat.iGeomCells.IsCellAffineLinear(j))
                    continue;
                QuadRule rule = gdat.iGeomCells.GetRefElement(j).GetQuadratureRule(order);
                NodeSet nodes = rule.Nodes;
                int K = nodes.NoOfNodes;

                var phiV = MultidimensionalArray.Create(1, K);
                var psiV = MultidimensionalArray.Create(1, K);
                var psiGrad = MultidimensionalArray.Create(1, K, D);
                var X = MultidimensionalArray.Create(1, K, D);
                phi.Evaluate(j, 1, nodes, phiV);
                psi.Evaluate(j, 1, nodes, psiV);
                psi.EvaluateGradient(j, 1, nodes, psiGrad);
                gdat.TransformLocal2Global(nodes, j, 1, X, 0);

                bool anySolid = false, fluidNeg = false, fluidPos = false;
                for(int k = 0; k < K; k++) {
                    if(psiV[0, k] > 0)
                        anySolid = true;
                    else if(phiV[0, k] < 0)
                        fluidNeg = true;
                    else
                        fluidPos = true;
                }
                if(anySolid && fluidNeg && fluidPos) {
                    // contact-line cell: solid and the liquid-gas interface in the fluid part; at its centre: the normal derivative
                    // g = grad(phi) . n_solid (one value per contact line, used for all foot points near it) and the bending length
                    // L_eff = min(L, h tan(alpha)), alpha = acute angle between the interface and the solid surface (tan(alpha) = |grad_t(phi)| / |g|),
                    // so that the continued zero contour, which leaves the contact line at the contact angle, turns towards the normal within
                    // about one cell (horizontal extent L_eff cot(alpha) <= h) instead of running nearly tangential below the surface
                    NodeSet centre = gdat.iGeomCells.GetRefElement(j).Center;
                    var Xc = MultidimensionalArray.Create(1, 1, D);
                    gdat.TransformLocal2Global(centre, j, 1, Xc, 0);
                    var gPhi = MultidimensionalArray.Create(1, 1, D);
                    var gPsi = MultidimensionalArray.Create(1, 1, D);
                    phi.EvaluateGradient(j, 1, centre, gPhi);
                    psi.EvaluateGradient(j, 1, centre, gPsi);
                    double phiPsi = 0, gPsiNorm2 = 0, gPhiNorm2 = 0;
                    for(int d = 0; d < D; d++) {
                        phiPsi += gPhi[0, 0, d] * gPsi[0, 0, d];
                        gPsiNorm2 += gPsi[0, 0, d] * gPsi[0, 0, d];
                        gPhiNorm2 += gPhi[0, 0, d] * gPhi[0, 0, d];
                    }
                    if(gPsiNorm2 > 0 && gPhiNorm2 > 0) {
                        double g = phiPsi / Math.Sqrt(gPsiNorm2);
                        double gt = Math.Sqrt(Math.Max(0.0, gPhiNorm2 - g * g));
                        double h = gdat.iGeomCells.h_min[j];
                        double Leff = Math.Abs(g) * L > gt * h ? h * gt / Math.Abs(g) : L; // min(L, h tan(alpha))
                        for(int d = 0; d < D; d++)
                            contactLineCentresLocal.Add(Xc[0, 0, d]);
                        contactLineCentresLocal.Add(g);
                        contactLineCentresLocal.Add(Leff);
                        contactLineCentresLocal.Add(Math.Atan2(gt, Math.Abs(g)) * 180.0 / Math.PI); // alpha in degrees, for the log only
                        contactLineCentresLocal.Add(h);
                    }
                }
                if(!anySolid)
                    continue;
                // cells in which the liquid-gas interface crosses the fluid part (including the contact-line cells) are processed as well:
                // their solid part gets the continued values, the fluid part is kept (weighted fit, checked below). Before (up to c1h), they were
                // skipped, so their solid part was only advected with the extension velocity, which decays into the solid; the polynomial of the
                // contact-line cell was then sheared by the motion of the contact line, and the angle at the contact line, from which the GNBC is
                // computed, deviated from the interface in the direction of the motion (spreading: steeper, receding: shallower), so the contact
                // line moved on past the equilibrium angle (FINDINGS.md, section 9)
                bool interfaceCell = fluidNeg && fluidPos;

                var w = new CellWork() {
                    j = j,
                    Rule = rule,
                    PhiOld = phiV,
                    InSolid = new bool[K],
                    PointIndex = new int[K],
                    Depth = new double[K],
                    Normal = new double[K][],
                    Sign = interfaceCell ? 0 : (fluidNeg ? -1 : (fluidPos ? +1 : 0)),
                    InNearBand = nearBand[j],
                    InterfaceCell = interfaceCell,
                    AllSolid = !fluidNeg && !fluidPos
                };
                {
                    bool anyNeg = false, anyPos = false;
                    for(int k = 0; k < K; k++) {
                        if(phiV[0, k] < 0) anyNeg = true; else anyPos = true;
                    }
                    w.OldSign = (anyNeg && anyPos) ? 0 : (anyNeg ? -1 : +1);
                }
                for(int k = 0; k < K; k++) {
                    w.PointIndex[k] = -1;
                    if(psiV[0, k] <= 0)
                        continue;
                    w.InSolid[k] = true;
                    double g2 = 0;
                    for(int d = 0; d < D; d++)
                        g2 += psiGrad[0, k, d] * psiGrad[0, k, d];
                    if(!(g2 > 1e-12))
                        continue; // no usable gradient: keep the old value
                    double gn = Math.Sqrt(g2);
                    var xs = new double[D];
                    var n = new double[D];
                    for(int d = 0; d < D; d++) {
                        xs[d] = X[0, k, d] - psiV[0, k] * psiGrad[0, k, d] / g2;
                        n[d] = psiGrad[0, k, d] / gn;
                    }
                    w.Depth[k] = psiV[0, k] / gn;
                    w.Normal[k] = n;
                    w.PointIndex[k] = footPoints.Count;
                    footPoints.Add(xs);
                    if(w.FootPointX == null)
                        w.FootPointX = new double[K * D];
                    for(int d = 0; d < D; d++)
                        w.FootPointX[k * D + d] = xs[d];
                }
                cells.Add(w);
            }

            // value and gradient of the (old) fluid level set at the foot points; MPI-collective
            var fields = new List<DGField>() { phi };
            fields.AddRange(gradPhi);
            int Lp = footPoints.Count;
            MultidimensionalArray P = null, R = null;
            BitArray unlocated = null;
            if(Lp > 0) {
                P = MultidimensionalArray.Create(Lp, D);
                R = MultidimensionalArray.Create(Lp, 1 + D);
                unlocated = new BitArray(Lp);
                for(int l = 0; l < Lp; l++)
                    for(int d = 0; d < D; d++)
                        P[l, d] = footPoints[l][d];
            }
            new FieldEvaluation(gdat).EvaluateParallel(1.0, fields, P, 0.0, R, unlocated);

            // contact-line cells of all processes (MPI-collective); entries [centre (D), g, L_eff, alpha, h]
            const int Stride = 4;
            var contactLineCentres = new List<double[]>();
            foreach(double[] c in contactLineCentresLocal.ToArray().MPIAllGatherO())
                for(int i = 0; i + D + Stride <= c.Length; i += D + Stride) {
                    var p = new double[D + Stride];
                    Array.Copy(c, i, p, 0, D + Stride);
                    contactLineCentres.Add(p);
                }
            LastContactLines = contactLineCentres;

            // continued value at depth d below the foot point x_s with the value phiS and the local normal derivative dPhiDnLocal:
            //   E = L tanh(d / L) dPhiDnLocal if this increases |phi| (C1), otherwise E = 0 (constant along the normal); no zero either way;
            //   near a contact line (distance dist <= L from a contact-line cell; g, L_eff, h = averages over the contact-line cells with the
            //   weights exp(-(dist / h)^2)): depth profile P(d) = d for d <= h (straight continuation of the interface over the depth of one cell),
            //   h + L_eff tanh((d - h) / L_eff) below (C1, saturating at P_max = h + L_eff); r = |phiS| / (P_max |g|), w(r) = 1 for r <= 1, smoothly 0
            //   at r = 2, taper t(dist) = 1 for dist <= L/2, smoothly 0 at L, W = w t, and
            //   - on the side on which the interface continues into the solid (sign(phiS) = -sign(g)):
            //       phiS + W P(d) g + (1 - t)(1 - w) E,
            //     zero only for r < 1 (there w = 1, no E), at P(d) = P_max r / t: a single contour, a graph over the foot points;
            //   - on the other side: phiS + W P(d) g + (1 - W) E (all terms with the sign of phiS: no zero).
            //   Both sides use the same P(d) g at the contact line (phiS = 0), so the continued values are continuous below it: with L_eff on
            //   one side and L on the other (c1f/c1g), the values jumped there (deep: -L_eff |g| vs. -L |g|), and the per-cell polynomial fits of
            //   the coarse cells deep in the solid overshot next to the zero contour, which gave islands (FINDINGS.md, section 8).
            //   The straight part (c1j): with P(d) = L_eff tanh(d / L_eff) (c1f-c1i) the contour turned to the normal within the depth of the
            //   contact-line cell; when the contact line had just entered a cell, the bend lay in that cell, its polynomial could not represent
            //   it and the contour got a step just above the wall and met the wall steeply (alpha 78 deg instead of 42 deg, decaying over
            //   about 20 ms), so the GNBC saw a too large angle each time the contact line crossed a cell face (FINDINGS.md, section 10).
            double Continued(double[] xs, double phiS, double dPhiDnLocal, double depth) {
                double E = phiS * dPhiDnLocal >= 0 ? L * Math.Tanh(depth / L) * dPhiDnLocal : 0.0;
                double dmin2 = double.MaxValue;
                double sw = 0, swg = 0, swL = 0, swh = 0;
                foreach(var c in contactLineCentres) {
                    double r2 = 0;
                    for(int d = 0; d < D; d++)
                        r2 += (xs[d] - c[d]) * (xs[d] - c[d]);
                    dmin2 = Math.Min(dmin2, r2);
                    double hc = c[D + 3];
                    double wc = Math.Exp(-r2 / (hc * hc));
                    sw += wc;
                    swg += wc * c[D];
                    swL += wc * c[D + 1];
                    swh += wc * hc;
                }
                if(!(dmin2 < L * L) || !(sw > 1e-300))
                    return phiS + E;
                double g = swg / sw, Leff = swL / sw, hcl = swh / sw;
                if(g == 0 || !(Leff > 0) || !(hcl > 0))
                    return phiS + E;

                double P = depth <= hcl ? depth : hcl + Leff * Math.Tanh((depth - hcl) / Leff);
                double Pmax = hcl + Leff;
                double r = Math.Abs(phiS) / (Pmax * Math.Abs(g));
                double wr = 1.0 - SmoothStep(r - 1.0);
                double tp = 1.0 - SmoothStep(2.0 * Math.Sqrt(dmin2) / L - 1.0);
                double W = wr * tp;
                double lineTerm = W * P * g;
                if(Math.Sign(phiS) == -Math.Sign(g))
                    return phiS + lineTerm + (1.0 - tp) * (1.0 - wr) * E; // continuation side
                return phiS + lineTerm + (1.0 - W) * E;
            }

            // weighted least-squares fit per cell
            int modified = 0, interfaceCells = 0, interfaceCellsModified = 0;
            foreach(var w in cells)
                if(w.InterfaceCell)
                    interfaceCells++;
            foreach(var w in cells) {
                int K = w.Rule.Nodes.NoOfNodes;
                MultidimensionalArray basis = phi.Basis.CellEval(w.Rule.Nodes, w.j, 1); // [1, K, N]
                double det = gdat.iGeomCells.JacobiDet[w.j];

                var M = new double[N, N];
                var b = new double[N];
                bool anyExtended = false;
                for(int k = 0; k < K; k++) {
                    double t, W;
                    int pi = w.PointIndex[k];
                    if(pi >= 0 && !unlocated[pi]) {
                        double dPhiDn = 0;
                        for(int d = 0; d < D; d++)
                            dPhiDn += R[pi, 1 + d] * w.Normal[k][d];
                        var xs = new double[D];
                        for(int d = 0; d < D; d++)
                            xs[d] = w.FootPointX[k * D + d];
                        t = Continued(xs, R[pi, 0], dPhiDn, w.Depth[k]);
                        t = w.PhiOld[0, k] + Relaxation * (t - w.PhiOld[0, k]);
                        W = 1.0;
                        anyExtended = true;
                    } else {
                        t = w.PhiOld[0, k]; // fluid part, or solid node without foot point
                        W = w.InSolid[k] ? 1.0 : FluidWeight;
                    }
                    double wk = w.Rule.Weights[k] * det * W;
                    for(int n = 0; n < N; n++) {
                        double bn = basis[0, k, n];
                        b[n] += wk * bn * t;
                        for(int m = 0; m < N; m++)
                            M[n, m] += wk * bn * basis[0, k, m];
                    }
                }
                if(!anyExtended)
                    continue;

                double[] c = SolveSymmetric(M, b);
                if(c == null)
                    continue;

                // the sign of the fluid part must not change (no new liquid-gas interface)
                if(w.Sign != 0) {
                    bool ok = true;
                    for(int k = 0; k < K && ok; k++) {
                        if(w.InSolid[k])
                            continue;
                        double v = 0;
                        for(int n = 0; n < N; n++)
                            v += c[n] * basis[0, k, n];
                        if(v * w.Sign <= 0)
                            ok = false;
                    }
                    if(!ok)
                        continue;
                }

                // cells with the liquid-gas interface in the fluid part: the interface in the fluid part must stay where it is
                if(w.InterfaceCell) {
                    double maxAbs = 0;
                    for(int k = 0; k < K; k++)
                        if(!w.InSolid[k])
                            maxAbs = Math.Max(maxAbs, Math.Abs(w.PhiOld[0, k]));
                    bool ok = maxAbs > 0;
                    for(int k = 0; k < K && ok; k++) {
                        if(w.InSolid[k])
                            continue;
                        double v = 0;
                        for(int n = 0; n < N; n++)
                            v += c[n] * basis[0, k, n];
                        double old = w.PhiOld[0, k];
                        if(v * old <= 0 && Math.Abs(old) > InterfaceCellSignTolerance * maxAbs)
                            ok = false;
                        if(Math.Abs(v - old) > InterfaceCellChangeTolerance * maxAbs)
                            ok = false;
                    }
                    if(!ok)
                        continue;
                    interfaceCellsModified++;
                }

                // outside the old near band, the cell must keep its sign (no new zero set where the tracker cannot follow it)
                if(!w.InNearBand && w.OldSign != 0) {
                    bool ok = true;
                    for(int k = 0; k < K && ok; k++) {
                        double v = 0;
                        for(int n = 0; n < N; n++)
                            v += c[n] * basis[0, k, n];
                        if(v * w.OldSign <= 0)
                            ok = false;
                    }
                    if(!ok)
                        continue;
                }

                for(int n = 0; n < N; n++)
                    phi.Coordinates[w.j, n] = c[n];
                modified++;
            }

            // Continuity across the faces between solid-only cells: the cells are fitted independently, so the result jumps slightly across faces;
            // if the zero set lies close to a face (e.g. the continued contour deep in the solid, nearly parallel to the normals), the two cells can
            // then have opposite signs without either containing a zero, which the tracker reports as a level-set topology error
            // (the projection before the tracker update copies the DG values). Same L2 projection with continuity constraints as the tracker uses.
            var solidOnly = new BitArray(J);
            foreach(var w in cells)
                solidOnly[w.j] = w.AllSolid;
            var solidMask = new CellMask(gdat, solidOnly);
            var cont = new SinglePhaseField(phi.Basis, "phiContinuousInSolid");
            var projector = new BoSSS.Solution.LevelSetTools.ContinuityProjection(phi.Basis, phi.Basis, gdat, BoSSS.Solution.LevelSetTools.ContinuityProjectionOption.ConstrainedDG);
            projector.MakeContinuous((SinglePhaseField)phi, cont, solidMask, null, false);
            foreach(int j in solidMask.ItemEnum) {
                for(int n = 0; n < N; n++)
                    phi.Coordinates[j, n] = cont.Coordinates[j, n];
            }

            lastInterfaceCells = interfaceCells.MPISum();
            lastInterfaceCellsModified = interfaceCellsModified.MPISum();
            return modified.MPISum();
        }

        /// <summary>
        /// 0 for u &lt;= 0, 3u^2 - 2u^3 for 0 &lt; u &lt; 1, 1 for u &gt;= 1
        /// </summary>
        static double SmoothStep(double u) {
            if(u <= 0)
                return 0.0;
            if(u >= 1)
                return 1.0;
            return u * u * (3.0 - 2.0 * u);
        }

        /// <summary>
        /// Gaussian elimination with partial pivoting for the small dense normal equations; null if singular
        /// </summary>
        static double[] SolveSymmetric(double[,] A, double[] b) {
            int n = b.Length;
            var M = (double[,])A.Clone();
            var x = (double[])b.Clone();
            double scale = 0;
            for(int i = 0; i < n; i++)
                scale = Math.Max(scale, Math.Abs(M[i, i]));
            if(!(scale > 0))
                return null;
            for(int k = 0; k < n; k++) {
                int piv = k;
                for(int i = k + 1; i < n; i++)
                    if(Math.Abs(M[i, k]) > Math.Abs(M[piv, k]))
                        piv = i;
                if(Math.Abs(M[piv, k]) < 1e-14 * scale)
                    return null;
                if(piv != k) {
                    for(int jj = 0; jj < n; jj++) {
                        double t = M[k, jj]; M[k, jj] = M[piv, jj]; M[piv, jj] = t;
                    }
                    double tb = x[k]; x[k] = x[piv]; x[piv] = tb;
                }
                for(int i = k + 1; i < n; i++) {
                    double f = M[i, k] / M[k, k];
                    if(f == 0.0)
                        continue;
                    for(int jj = k; jj < n; jj++)
                        M[i, jj] -= f * M[k, jj];
                    x[i] -= f * x[k];
                }
            }
            for(int i = n - 1; i >= 0; i--) {
                double s = x[i];
                for(int jj = i + 1; jj < n; jj++)
                    s -= M[i, jj] * x[jj];
                x[i] = s / M[i, i];
            }
            return x;
        }
    }
}
