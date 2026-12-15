/**
 * editor/sdg/OverlapResolver.js — native overlap resolver.
 *
 * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * Licensed under the Apache License, Version 2.0 - see LICENSE.txt
 *
 * Iterative summed-force overlap resolver. Unlike pairwise sequential
 * pushes (which create secondary overlaps), this computes ALL repulsion
 * + spring forces SIMULTANEOUSLY then applies them in a single
 * integration step per iteration.
 *
 * This module supersedes the inline copy in editor/SDGLayout.js. SDGLayout
 * delegates to SDG.OverlapResolver when both are loaded (full v1.8.x port).
 *
 * Public API:
 *   OverlapResolver.resolveOverlap(mol, atomIds, options) → number iters used
 *
 * Options:
 *   bondLength    : target bond length (default Molecule.BOND_LENGTH)
 *   minDist       : repulsion threshold (default bondLength * 0.6)
 *   maxIters      : iteration cap (default 60)
 *   stepSize      : displacement scale per iteration (default 0.5)
 *   convergeTol   : max-displacement convergence threshold (default 0.05)
 *   springCoeff   : spring-force scaling for bonded pairs (default 1.0)
 *
 * v1.8.12 noted that springCoeff=1.0 was too strong for long polycyclic
 * chains (created secondary overlaps). v1.8.13+ tuning targets:
 *   springCoeff: 0.3–0.5
 *   stepSize: cosine-decay 0.5 → 0.1
 */
(function (global) {
    'use strict';

    var OverlapResolver = {};

    OverlapResolver.resolveOverlap = function (mol, atomIds, opts) {
        opts = opts || {};
        var BL = (typeof Molecule !== 'undefined' && Molecule.BOND_LENGTH) || 30;
        var bondLength = opts.bondLength || BL;
        var minDist    = opts.minDist || (bondLength * 0.6);
        var maxIters   = opts.maxIters || 60;
        var stepSize   = opts.stepSize || 0.5;
        var springC    = (opts.springCoeff !== undefined) ? opts.springCoeff : 1.0;
        var convergeTol = opts.convergeTol || 0.05;

        if (!mol || !atomIds || atomIds.length < 2) return 0;

        // Each atom's place in the molecule (1, 2, ...): the same for the
        // same molecule whatever was drawn or edited before it.
        var place = {};
        for (var fi = 0; fi < mol.atoms.length; fi++) place[mol.atoms[fi].id] = fi + 1;

        var index = {}, n = atomIds.length;
        var atoms = atomIds.map(function(id, i) { index[id] = i; return mol.getAtom(id); });
        var bonded = atomIds.map(function() { return []; });
        for (var bi = 0; bi < mol.bonds.length; bi++) {
            var b = mol.bonds[bi];
            var from = index[b.atom1], to = index[b.atom2];
            if (from === undefined || to === undefined) continue;
            bonded[Math.min(from, to)].push(Math.max(from, to));
        }

        var fx = new Float64Array(n);
        var fy = new Float64Array(n);
        var EPS = 1e-6;

        for (var iter = 0; iter < maxIters; iter++) {
            for (var z = 0; z < n; z++) { fx[z] = 0; fy[z] = 0; }

            for (var i = 0; i < n; i++) {
                var ai = atoms[i];
                if (!ai) continue;
                for (var j = i + 1; j < n; j++) {
                    var aj = atoms[j];
                    if (!aj) continue;
                    var dx = aj.x - ai.x;
                    var dy = aj.y - ai.y;
                    var d2 = dx * dx + dy * dy;
                    var linked = bonded[i].indexOf(j) !== -1;
                    if (!linked && d2 >= minDist * minDist) continue;
                    var d = Math.sqrt(d2);
                    if (d < EPS) {
                        // Push stacked atoms apart along a direction set by
                        // their places in the molecule, not their ids: ids
                        // keep counting across molecules, so the same
                        // molecule would otherwise draw differently each time.
                        var phi = (place[atomIds[i]] + place[atomIds[j]]) * 0.5;
                        dx = Math.cos(phi);
                        dy = Math.sin(phi);
                        d = 1;
                    }
                    var ux = dx / d, uy = dy / d;
                    if (linked) {
                        var spring = springC * (d - bondLength);
                        fx[i] += spring * ux;
                        fy[i] += spring * uy;
                        fx[j] -= spring * ux;
                        fy[j] -= spring * uy;
                    } else if (d < minDist) {
                        var rep = (minDist - d);
                        fx[i] -= rep * ux;
                        fy[i] -= rep * uy;
                        fx[j] += rep * ux;
                        fy[j] += rep * uy;
                    }
                }
            }

            var maxDisp = 0;
            for (var k = 0; k < n; k++) {
                var ak = atoms[k];
                if (!ak) continue;
                var ddx = fx[k] * stepSize;
                var ddy = fy[k] * stepSize;
                ak.x += ddx;
                ak.y += ddy;
                var disp = Math.sqrt(ddx * ddx + ddy * ddy);
                if (disp > maxDisp) maxDisp = disp;
            }
            if (maxDisp < convergeTol) return iter + 1;
        }
        return maxIters;
    };

    global.SDG = global.SDG || {};
    global.SDG.OverlapResolver = OverlapResolver;
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = OverlapResolver;
    }
})(typeof globalThis !== 'undefined' ? globalThis :
   typeof window !== 'undefined' ? window : this);
