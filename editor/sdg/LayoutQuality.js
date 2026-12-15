/**
 * editor/sdg/LayoutQuality.js — shared 2D depiction quality metrics.
 *
 * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * Licensed under the Apache License, Version 2.0 - see LICENSE.txt
 *
 * Scores a drawn molecule using the same failure modes chemists notice on
 * screen: invalid coordinates, impossible bond lengths, atom crowding, acute
 * bond angles, and bond crossings. Lower penalty is better.
 */
(function (global) {
    'use strict';

    var LayoutQuality = {};
    var EPS = 1e-9;

    function bondLengthDefault() {
        return (global.Molecule && global.Molecule.BOND_LENGTH) || 30;
    }

    function dist(a, b) {
        var dx = a.x - b.x;
        var dy = a.y - b.y;
        return Math.sqrt(dx * dx + dy * dy);
    }

    function key(a, b) {
        return a < b ? a + ':' + b : b + ':' + a;
    }

    function finiteAtom(a) {
        return !!a && isFinite(a.x) && isFinite(a.y);
    }

    function orient(a, b, c) {
        return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    }

    function segmentsCross(a, b, c, d) {
        var o1 = orient(a, b, c);
        var o2 = orient(a, b, d);
        var o3 = orient(c, d, a);
        var o4 = orient(c, d, b);
        if (Math.abs(o1) < EPS || Math.abs(o2) < EPS ||
            Math.abs(o3) < EPS || Math.abs(o4) < EPS) {
            return false;
        }
        return (o1 > 0) !== (o2 > 0) && (o3 > 0) !== (o4 > 0);
    }

    function atomIdsFor(mol, atomIds) {
        if (atomIds && atomIds.length) return atomIds.slice();
        if (!mol || !mol.atoms) return [];
        var ids = [];
        for (var i = 0; i < mol.atoms.length; i++) ids.push(mol.atoms[i].id);
        return ids;
    }

    function countComponents(ids, selectedBonds) {
        var adj = {};
        var seen = {};
        var count = 0;
        for (var i = 0; i < ids.length; i++) adj[ids[i]] = [];
        for (var bi = 0; bi < selectedBonds.length; bi++) {
            var bond = selectedBonds[bi].bond;
            if (!adj[bond.atom1] || !adj[bond.atom2]) continue;
            adj[bond.atom1].push(bond.atom2);
            adj[bond.atom2].push(bond.atom1);
        }
        for (var ii = 0; ii < ids.length; ii++) {
            var start = ids[ii];
            if (seen[start]) continue;
            count++;
            var stack = [start];
            seen[start] = true;
            while (stack.length) {
                var current = stack.pop();
                var nbrs = adj[current] || [];
                for (var ni = 0; ni < nbrs.length; ni++) {
                    if (seen[nbrs[ni]]) continue;
                    seen[nbrs[ni]] = true;
                    stack.push(nbrs[ni]);
                }
            }
        }
        return count;
    }

    function isSaturatedCageCrossing(mol, b1, b2, degree, ringRank) {
        if (ringRank < 3 || b1.type !== 1 || b2.type !== 1) return false;
        var atomIds = [b1.atom1, b1.atom2, b2.atom1, b2.atom2];
        var branchAtoms = 0;
        for (var i = 0; i < atomIds.length; i++) {
            var atom = mol.getAtom ? mol.getAtom(atomIds[i]) : null;
            if (!atom || atom.symbol !== 'C' || atom.aromatic) return false;
            var deg = degree[atomIds[i]] || 0;
            if (deg < 2 || deg > 4) return false;
            if (deg >= 3) branchAtoms++;
        }
        return branchAtoms >= 2;
    }

    /**
     * evaluate(mol, atomIds, options)
     *
     * Returns:
     *   {
     *     penalty,
     *     hardFailures,
     *     needsAdaptiveRescue,
     *     duplicateAtoms, severeClashes, closePairs,
     *     invalidBonds, nonFiniteAtoms,
     *     shortBonds, longBonds, crossings, cageCrossings, acuteAngles,
     *     bounds
     *   }
     */
    LayoutQuality.evaluate = function (mol, atomIds, options) {
        options = options || {};
        var ids = atomIdsFor(mol, atomIds);
        var idSet = {};
        var metrics = {
            penalty: 0,
            hardFailures: 0,
            needsAdaptiveRescue: false,
            duplicateAtoms: 0,
            severeClashes: 0,
            closePairs: 0,
            invalidBonds: 0,
            nonFiniteAtoms: 0,
            shortBonds: 0,
            longBonds: 0,
            bondWarnings: 0,
            crossings: 0,
            cageCrossings: 0,
            acuteAngles: 0,
            atoms: ids.length,
            bonds: 0,
            bounds: null
        };

        if (!mol || !mol.atoms) {
            metrics.hardFailures++;
            metrics.penalty += 1000;
            return metrics;
        }

        var bondLength = options.bondLength || bondLengthDefault();
        var duplicateDist = options.duplicateDist || 0.25;
        var severeClashDist = options.severeClashDist || bondLength * 0.35;
        var closePairDist = options.closePairDist || bondLength * 0.45;
        var rescueShort = options.rescueShort || bondLength * 0.55;
        var rescueLong = options.rescueLong || bondLength * 1.45;
        var warnShort = options.warnShort || bondLength * 0.65;
        var warnLong = options.warnLong || bondLength * 1.25;
        var acuteRadians = options.acuteRadians || (Math.PI / 18); // 10 deg

        for (var i = 0; i < ids.length; i++) idSet[ids[i]] = true;

        var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
        for (var ai = 0; ai < ids.length; ai++) {
            var atom = mol.getAtom ? mol.getAtom(ids[ai]) : null;
            if (!finiteAtom(atom)) {
                metrics.nonFiniteAtoms++;
                metrics.hardFailures++;
                metrics.penalty += 1000;
                continue;
            }
            if (atom.x < minX) minX = atom.x;
            if (atom.x > maxX) maxX = atom.x;
            if (atom.y < minY) minY = atom.y;
            if (atom.y > maxY) maxY = atom.y;
        }
        if (minX < Infinity) {
            metrics.bounds = {
                minX: minX,
                minY: minY,
                maxX: maxX,
                maxY: maxY,
                width: maxX - minX,
                height: maxY - minY
            };
        }

        var bonded = {};
        var degree = {};
        var selectedBonds = [];
        for (var bi = 0; bi < mol.bonds.length; bi++) {
            var bond = mol.bonds[bi];
            if (!bond || bond.atom1 === bond.atom2 ||
                !mol.getAtom(bond.atom1) || !mol.getAtom(bond.atom2)) {
                metrics.invalidBonds++;
                metrics.hardFailures++;
                metrics.penalty += 1000;
                continue;
            }
            bonded[key(bond.atom1, bond.atom2)] = true;
            degree[bond.atom1] = (degree[bond.atom1] || 0) + 1;
            degree[bond.atom2] = (degree[bond.atom2] || 0) + 1;
            if (!idSet[bond.atom1] || !idSet[bond.atom2]) continue;

            var ba = mol.getAtom(bond.atom1);
            var bb = mol.getAtom(bond.atom2);
            if (!finiteAtom(ba) || !finiteAtom(bb)) continue;
            var len = dist(ba, bb);
            metrics.bonds++;
            selectedBonds.push({ bond: bond, a: ba, b: bb });

            if (len < rescueShort) {
                metrics.shortBonds++;
                metrics.needsAdaptiveRescue = true;
            }
            if (len > rescueLong) {
                metrics.longBonds++;
                metrics.needsAdaptiveRescue = true;
            }
            if (len < warnShort) {
                metrics.bondWarnings++;
                metrics.penalty += (warnShort - len) / bondLength * 10;
            } else if (len > warnLong) {
                metrics.bondWarnings++;
                metrics.penalty += (len - warnLong) / bondLength * 10;
            }
        }

        for (var pi = 0; pi < ids.length; pi++) {
            var pa = mol.getAtom(ids[pi]);
            if (!finiteAtom(pa)) continue;
            for (var pj = pi + 1; pj < ids.length; pj++) {
                if (bonded[key(ids[pi], ids[pj])]) continue;
                var pb = mol.getAtom(ids[pj]);
                if (!finiteAtom(pb)) continue;
                var d = dist(pa, pb);
                if (d < duplicateDist) {
                    metrics.duplicateAtoms++;
                    metrics.hardFailures++;
                    metrics.needsAdaptiveRescue = true;
                    metrics.penalty += 500;
                } else if (d < severeClashDist) {
                    metrics.severeClashes++;
                    metrics.hardFailures++;
                    metrics.needsAdaptiveRescue = true;
                    metrics.penalty += 200 + (severeClashDist - d) / bondLength * 50;
                } else if (d < closePairDist) {
                    metrics.closePairs++;
                    metrics.penalty += 2 + (closePairDist - d) / bondLength * 20;
                }
            }
        }

        var componentCount = countComponents(ids, selectedBonds);
        var ringRank = Math.max(0, selectedBonds.length - ids.length + componentCount);

        for (var ci = 0; ci < selectedBonds.length; ci++) {
            var b1 = selectedBonds[ci].bond;
            for (var cj = ci + 1; cj < selectedBonds.length; cj++) {
                var b2 = selectedBonds[cj].bond;
                if (b1.atom1 === b2.atom1 || b1.atom1 === b2.atom2 ||
                    b1.atom2 === b2.atom1 || b1.atom2 === b2.atom2) {
                    continue;
                }
                if (segmentsCross(selectedBonds[ci].a, selectedBonds[ci].b,
                                  selectedBonds[cj].a, selectedBonds[cj].b)) {
                    if (isSaturatedCageCrossing(mol, b1, b2, degree, ringRank)) {
                        metrics.cageCrossings++;
                        continue;
                    }
                    metrics.crossings++;
                    metrics.penalty += 6;
                }
            }
        }

        for (var angi = 0; angi < ids.length; angi++) {
            var center = mol.getAtom(ids[angi]);
            if (!finiteAtom(center) || !mol.getNeighbors) continue;
            var nbrs = mol.getNeighbors(ids[angi]) || [];
            var local = [];
            for (var ni = 0; ni < nbrs.length; ni++) {
                if (idSet[nbrs[ni]]) local.push(nbrs[ni]);
            }
            for (var n1 = 0; n1 < local.length; n1++) {
                var a1 = mol.getAtom(local[n1]);
                if (!finiteAtom(a1)) continue;
                var v1x = a1.x - center.x, v1y = a1.y - center.y;
                var l1 = Math.sqrt(v1x * v1x + v1y * v1y);
                if (l1 < EPS) continue;
                for (var n2 = n1 + 1; n2 < local.length; n2++) {
                    var a2 = mol.getAtom(local[n2]);
                    if (!finiteAtom(a2)) continue;
                    var v2x = a2.x - center.x, v2y = a2.y - center.y;
                    var l2 = Math.sqrt(v2x * v2x + v2y * v2y);
                    if (l2 < EPS) continue;
                    var cosang = (v1x * v2x + v1y * v2y) / (l1 * l2);
                    if (cosang > 1) cosang = 1;
                    if (cosang < -1) cosang = -1;
                    var angle = Math.acos(cosang);
                    if (angle < acuteRadians) {
                        metrics.acuteAngles++;
                        metrics.penalty += 4 + (acuteRadians - angle) * 10;
                    }
                }
            }
        }

        return metrics;
    };

    LayoutQuality.penalty = function (mol, atomIds, options) {
        return LayoutQuality.evaluate(mol, atomIds, options).penalty;
    };

    LayoutQuality.needsAdaptiveRescue = function (mol, atomIds, options) {
        return LayoutQuality.evaluate(mol, atomIds, options).needsAdaptiveRescue;
    };

    LayoutQuality.isBetter = function (candidate, incumbent, tolerance) {
        tolerance = tolerance === undefined ? 1e-6 : tolerance;
        if (!incumbent) return true;
        if (!candidate) return false;
        if (candidate.hardFailures !== incumbent.hardFailures) {
            return candidate.hardFailures < incumbent.hardFailures;
        }
        return candidate.penalty < incumbent.penalty - tolerance;
    };

    // -----------------------------------------------------------------
    // Drawing faults: the defects a reader sees in a finished drawing,
    // counted one by one so two drawings of the same molecule can be
    // compared class by class.
    //
    //   crossings     pairs of bonds that cross (sharing no atom)
    //   atomOnBond    atom/bond pairs with the atom on the bond's line,
    //                 closer than 0.2 of the median bond length
    //   closePairs    atom pairs closer than 0.4 of the median bond length
    //   unevenBonds   bonds outside 0.67-1.5 of the median bond length
    //   atomInRing    acyclic atoms drawn inside a ring's polygon
    //   labelOverlaps atom pairs whose labels (element, H count, charge,
    //                 map number) overlap at the editor's default size
    //
    // Labels follow the editor's own placement rules (font sizes, H side,
    // map-number direction), with the drawing scaled so the median bond is
    // the standard 30 px. Everything is a pure function of coordinates and
    // the graph: no randomness, no dependence on other loaded modules.
    // -----------------------------------------------------------------

    var FAULT_KEYS = ['crossings', 'atomOnBond', 'closePairs', 'unevenBonds',
                      'atomInRing', 'labelOverlaps'];
    var LABEL_FONT = 13, LABEL_PAD = 4, MAP_FONT = 12, H_FONT = 10, CHARGE_FONT = 9;

    function textWidth(text) { return text.length * LABEL_FONT * 0.6; }

    // Atoms on a cycle: atoms with a bond that is not a bridge.
    function cyclicBondSet(ids, adj) {
        var disc = {}, low = {}, time = 0, bridges = {};
        for (var s = 0; s < ids.length; s++) {
            var root = ids[s];
            if (disc[root] !== undefined) continue;
            // Iterative DFS: [node, parent, neighbour index]
            var stack = [[root, null, 0]];
            disc[root] = low[root] = time++;
            while (stack.length) {
                var fr = stack[stack.length - 1];
                var u = fr[0], nb = adj[u];
                if (fr[2] < nb.length) {
                    var v = nb[fr[2]++];
                    if (v === fr[1]) { fr[1] = undefined; continue; } // skip parent once
                    if (disc[v] === undefined) {
                        disc[v] = low[v] = time++;
                        stack.push([v, u, 0]);
                    } else if (disc[v] < low[u]) {
                        low[u] = disc[v];
                    }
                } else {
                    stack.pop();
                    if (stack.length) {
                        var p = stack[stack.length - 1][0];
                        if (low[u] < low[p]) low[p] = low[u];
                        if (low[u] > disc[p]) bridges[key(u, p)] = true;
                    }
                }
            }
        }
        return bridges;
    }

    // One shortest cycle through each cyclic bond, deduplicated. These are
    // the small rings a reader sees; their polygons are the ring faces.
    function smallCycles(ids, adj, bridges) {
        var cycles = [], seen = {}, done = {};
        for (var i = 0; i < ids.length; i++) {
            var u = ids[i];
            for (var j = 0; j < adj[u].length; j++) {
                var v = adj[u][j];
                var k = key(u, v);
                if (bridges[k] || done[k]) continue;
                done[k] = true;
                // BFS u -> v without the bond u-v, over cyclic bonds only.
                var prev = {}; prev[u] = u;
                var queue = [u], head = 0, found = false;
                while (head < queue.length && !found) {
                    var w = queue[head++];
                    for (var t = 0; t < adj[w].length; t++) {
                        var x = adj[w][t];
                        if (w === u && x === v) continue;
                        if (bridges[key(w, x)] || prev[x] !== undefined) continue;
                        prev[x] = w;
                        if (x === v) { found = true; break; }
                        queue.push(x);
                    }
                }
                if (!found) continue;
                var cyc = [v];
                while (cyc[cyc.length - 1] !== u) cyc.push(prev[cyc[cyc.length - 1]]);
                var sorted = cyc.slice().sort(function (a, b) { return a - b; });
                var ck = sorted.join(',');
                if (seen[ck]) continue;
                seen[ck] = true;
                cycles.push(cyc);
            }
        }
        return cycles;
    }

    function pointInPolygon(px, py, poly) {
        var inside = false;
        for (var i = 0, j = poly.length - 1; i < poly.length; j = i++) {
            var xi = poly[i].x, yi = poly[i].y, xj = poly[j].x, yj = poly[j].y;
            if (((yi > py) !== (yj > py)) &&
                (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) inside = !inside;
        }
        return inside;
    }

    // Label boxes of one atom in px, drawing scaled by s about the origin.
    function labelBoxes(mol, atom, nbrs, s, opts) {
        var boxes = [];
        var x = atom.x * s, y = atom.y * s;
        var sym = (global.Molecule && global.Molecule.displaySymbol) ?
            global.Molecule.displaySymbol(atom) : atom.symbol;
        var show = atom.symbol !== 'C' || atom.charge !== 0 || atom.isotope > 0 || nbrs.length === 0;
        var hDir = null;
        if (show) {
            var tw = textWidth(sym);
            boxes.push([x - tw / 2 - LABEL_PAD, y - LABEL_FONT / 2 - 2, tw + 2 * LABEL_PAD, LABEL_FONT + 4]);
            if (atom.charge) {
                var cs = Math.abs(atom.charge) === 1 ? '+' : Math.abs(atom.charge) + '+';
                var cw = cs.length * CHARGE_FONT * 0.6;
                var cx = x + tw / 2 + 2;
                boxes.push([cx - cw / 2, y - LABEL_FONT * 0.2 - CHARGE_FONT * 0.8, cw, CHARGE_FONT]);
            }
            var hc = (opts.hydrogens !== false && mol.calcHydrogens) ? mol.calcHydrogens(atom.id) : 0;
            if (hc > 0) {
                var hw = textWidth('H') + (hc > 1 ? textWidth('' + hc) * 0.6 : 0);
                hDir = global.Molecule.hydrogenLabelSide(mol, atom);
                var off = atom.charge !== 0 ? 10 : 2;
                if (hDir === 'right') {
                    boxes.push([x + tw / 2 + off - 1, y - LABEL_FONT / 2 - 2, hw + 2, LABEL_FONT + 4]);
                } else if (hDir === 'left') {
                    boxes.push([x - tw / 2 - off - hw - 1, y - LABEL_FONT / 2 - 2, hw + 2, LABEL_FONT + 4]);
                } else if (hDir === 'up') {
                    boxes.push([x - hw / 2, y - LABEL_FONT * 0.6 - H_FONT * 0.8, hw, H_FONT + 2]);
                } else {
                    boxes.push([x - hw / 2, y + LABEL_FONT * 1.2 - H_FONT * 0.8, hw, H_FONT + 2]);
                }
            }
        }
        if (opts.mapNumbers !== false && atom.mapNumber > 0) {
            var mt = '' + atom.mapNumber;
            var mw = mt.length * MAP_FONT * 0.65 + 6;
            var mx = x, my = y + LABEL_FONT + 6;
            var ang = global.Molecule.mapNumberAngle(mol, atom, show ? hDir : null);
            if (ang !== Math.PI / 2) {
                var down = LABEL_FONT + 6 - MAP_FONT * 0.2 + 2;
                var side = (show ? textWidth(sym) / 2 + LABEL_PAD : 4) + mw / 2 + 2;
                mx = x + Math.cos(ang) * side;
                my = y + Math.sin(ang) * down + (LABEL_FONT + 6 - down);
            }
            boxes.push([mx - mw / 2, my - MAP_FONT * 0.7, mw, MAP_FONT + 4]);
        }
        return boxes;
    }

    function boxesOverlap(a, b) {
        var w = Math.min(a[0] + a[2], b[0] + b[2]) - Math.max(a[0], b[0]);
        var h = Math.min(a[1] + a[3], b[1] + b[3]) - Math.max(a[1], b[1]);
        return w > 1 && h > 1;
    }

    /**
     * faults(mol, atomIds?, options?) -> { crossings, atomOnBond, closePairs,
     *   unevenBonds, atomInRing, labelOverlaps, total, medianBond }
     * options.mapNumbers / options.hydrogens (default true) say which labels
     * the drawing shows.
     */
    LayoutQuality.faults = function (mol, atomIds, options) {
        options = options || {};
        var ids = atomIdsFor(mol, atomIds);
        var out = { crossings: 0, atomOnBond: 0, closePairs: 0, unevenBonds: 0,
                    atomInRing: 0, labelOverlaps: 0, total: 0, medianBond: 0 };
        // options.involved: also list the atoms taking part in any fault.
        var inv = options.involved ? {} : null;
        function mark(x) { if (inv) inv[x.id] = true; }
        if (inv) out.involved = inv;
        if (!mol || ids.length === 0) return out;
        var inSet = {}, atoms = [], adj = {};
        for (var i = 0; i < ids.length; i++) {
            var a = mol.getAtom(ids[i]);
            if (!a) continue;
            inSet[a.id] = true; atoms.push(a); adj[a.id] = [];
        }
        var bonds = [], lengths = [];
        for (var bi = 0; bi < mol.bonds.length; bi++) {
            var b = mol.bonds[bi];
            if (!inSet[b.atom1] || !inSet[b.atom2] || b.atom1 === b.atom2) continue;
            var p = mol.getAtom(b.atom1), q = mol.getAtom(b.atom2);
            bonds.push([p, q]);
            lengths.push(dist(p, q));
            adj[b.atom1].push(b.atom2);
            adj[b.atom2].push(b.atom1);
        }
        var sortedLen = lengths.slice().sort(function (u, v) { return u - v; });
        var L = sortedLen.length ? sortedLen[sortedLen.length >> 1] : bondLengthDefault();
        if (!(L > EPS)) L = bondLengthDefault();
        out.medianBond = L;

        // Uneven bonds.
        for (var li = 0; li < lengths.length; li++) {
            if (lengths[li] < 0.67 * L || lengths[li] > 1.5 * L) {
                out.unevenBonds++; mark(bonds[li][0]); mark(bonds[li][1]);
            }
        }

        // Close or stacked atom pairs (spatial grid, cell = 0.4 L).
        var cell = 0.4 * L, grid = {};
        for (var ai = 0; ai < atoms.length; ai++) {
            var at = atoms[ai];
            var gx = Math.floor(at.x / cell), gy = Math.floor(at.y / cell);
            for (var ox = -1; ox <= 1; ox++) {
                for (var oy = -1; oy <= 1; oy++) {
                    var list = grid[(gx + ox) + ',' + (gy + oy)];
                    if (!list) continue;
                    for (var li2 = 0; li2 < list.length; li2++) {
                        if (dist(at, list[li2]) < cell) { out.closePairs++; mark(at); mark(list[li2]); }
                    }
                }
            }
            var gk = gx + ',' + gy;
            (grid[gk] || (grid[gk] = [])).push(at);
        }

        // Crossings and atoms on bonds.
        var EPS_O = 1e-9 * L * L;
        for (var i1 = 0; i1 < bonds.length; i1++) {
            var A = bonds[i1][0], B = bonds[i1][1];
            var minX = Math.min(A.x, B.x), maxX = Math.max(A.x, B.x);
            var minY = Math.min(A.y, B.y), maxY = Math.max(A.y, B.y);
            for (var i2 = i1 + 1; i2 < bonds.length; i2++) {
                var C = bonds[i2][0], D = bonds[i2][1];
                if (C === A || C === B || D === A || D === B) continue;
                if (Math.max(C.x, D.x) < minX || Math.min(C.x, D.x) > maxX ||
                    Math.max(C.y, D.y) < minY || Math.min(C.y, D.y) > maxY) continue;
                var o1 = orient(A, B, C), o2 = orient(A, B, D);
                var o3 = orient(C, D, A), o4 = orient(C, D, B);
                if (Math.abs(o1) < EPS_O || Math.abs(o2) < EPS_O ||
                    Math.abs(o3) < EPS_O || Math.abs(o4) < EPS_O) continue;
                if ((o1 > 0) !== (o2 > 0) && (o3 > 0) !== (o4 > 0)) {
                    out.crossings++; mark(A); mark(B); mark(C); mark(D);
                }
            }
            var ex = B.x - A.x, ey = B.y - A.y, el = ex * ex + ey * ey;
            if (el < EPS) continue;
            var lim = 0.2 * L;
            for (var ai2 = 0; ai2 < atoms.length; ai2++) {
                var P = atoms[ai2];
                if (P === A || P === B) continue;
                if (P.x < minX - lim || P.x > maxX + lim || P.y < minY - lim || P.y > maxY + lim) continue;
                var t = ((P.x - A.x) * ex + (P.y - A.y) * ey) / el;
                if (t <= 0 || t >= 1) continue;
                var px = A.x + t * ex - P.x, py = A.y + t * ey - P.y;
                if (px * px + py * py < lim * lim) { out.atomOnBond++; mark(P); mark(A); mark(B); }
            }
        }

        // Acyclic atoms inside a ring face.
        var bridges = cyclicBondSet(ids.filter(function (id) { return inSet[id]; }), adj);
        var cyclicAtom = {};
        for (var ui in adj) {
            for (var vi = 0; vi < adj[ui].length; vi++) {
                if (!bridges[key(+ui, adj[ui][vi])]) { cyclicAtom[ui] = true; break; }
            }
        }
        var cycles = smallCycles(atoms.map(function (x) { return x.id; }), adj, bridges);
        if (options.involved) out.cycles = cycles;
        if (cycles.length) {
            var polys = cycles.map(function (c) {
                var poly = c.map(function (id) { return mol.getAtom(id); });
                var bx0 = Infinity, by0 = Infinity, bx1 = -Infinity, by1 = -Infinity;
                for (var k = 0; k < poly.length; k++) {
                    bx0 = Math.min(bx0, poly[k].x); bx1 = Math.max(bx1, poly[k].x);
                    by0 = Math.min(by0, poly[k].y); by1 = Math.max(by1, poly[k].y);
                }
                return { poly: poly, box: [bx0, by0, bx1, by1] };
            });
            for (var ai3 = 0; ai3 < atoms.length; ai3++) {
                var Q = atoms[ai3];
                if (cyclicAtom[Q.id]) continue;
                for (var pi = 0; pi < polys.length; pi++) {
                    var bb = polys[pi].box;
                    if (Q.x <= bb[0] || Q.x >= bb[2] || Q.y <= bb[1] || Q.y >= bb[3]) continue;
                    if (pointInPolygon(Q.x, Q.y, polys[pi].poly)) { out.atomInRing++; mark(Q); break; }
                }
            }
        }

        // Overlapping labels, counted once per atom pair.
        var s = bondLengthDefault() / L;
        var labelled = [], labelAtom = [];
        for (var ai4 = 0; ai4 < atoms.length; ai4++) {
            var lb = labelBoxes(mol, atoms[ai4], adj[atoms[ai4].id], s, options);
            if (lb.length) { labelled.push(lb); labelAtom.push(atoms[ai4]); }
        }
        for (var la = 0; la < labelled.length; la++) {
            for (var lc = la + 1; lc < labelled.length; lc++) {
                var hit = false;
                for (var xa = 0; xa < labelled[la].length && !hit; xa++) {
                    for (var xc = 0; xc < labelled[lc].length; xc++) {
                        if (boxesOverlap(labelled[la][xa], labelled[lc][xc])) { hit = true; break; }
                    }
                }
                if (hit) { out.labelOverlaps++; mark(labelAtom[la]); mark(labelAtom[lc]); }
            }
        }

        for (var fk = 0; fk < FAULT_KEYS.length; fk++) out.total += out[FAULT_KEYS[fk]];
        return out;
    };
    LayoutQuality.FAULT_KEYS = FAULT_KEYS;

    /**
     * acyclicBonds(mol, atomIds?) -> [[atom1, atom2], ...]: the bonds on no
     * ring (bridges of the graph), in mol.bonds order.
     */
    LayoutQuality.acyclicBonds = function (mol, atomIds) {
        var ids = atomIdsFor(mol, atomIds), inSet = {}, adj = {}, list = [];
        for (var i = 0; i < ids.length; i++) { inSet[ids[i]] = true; adj[ids[i]] = []; }
        for (var b = 0; b < mol.bonds.length; b++) {
            var bd = mol.bonds[b];
            if (!inSet[bd.atom1] || !inSet[bd.atom2] || bd.atom1 === bd.atom2) continue;
            adj[bd.atom1].push(bd.atom2); adj[bd.atom2].push(bd.atom1);
        }
        var bridges = cyclicBondSet(ids, adj);
        for (var c = 0; c < mol.bonds.length; c++) {
            var bc = mol.bonds[c];
            if (inSet[bc.atom1] && inSet[bc.atom2] && bridges[key(bc.atom1, bc.atom2)]) list.push([bc.atom1, bc.atom2]);
        }
        return list;
    };

    /** Atoms and bonds on a cycle of any size, excluding inter-ring linkers. */
    LayoutQuality.ringMembership = function(mol) {
        var bridges = {}, atoms = {}, bonds = {};
        LayoutQuality.acyclicBonds(mol).forEach(function(pair) {
            bridges[key(pair[0], pair[1])] = true;
        });
        mol.bonds.forEach(function(bond) {
            if (bridges[key(bond.atom1, bond.atom2)]) return;
            bonds[bond.id] = true;
            atoms[bond.atom1] = atoms[bond.atom2] = true;
        });
        return { atoms: atoms, bonds: bonds };
    };

    global.SDG = global.SDG || {};
    global.SDG.LayoutQuality = LayoutQuality;
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = LayoutQuality;
    }
})(typeof globalThis !== 'undefined' ? globalThis :
   typeof window !== 'undefined' ? window : this);
