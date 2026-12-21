/**
 * Molecule.js — Molecular graph data model
 * * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * All rights reserved. Licensed under the Apache License, Version 2.0 — see LICENSE.txt
 * If you use BIME, please cite: S. A. Rahman, BIME: BioInception Molecular Editor (2026)
 *
 * Represents a chemical structure as a graph of atoms and bonds with 2D coordinates.
 * Supports reactions (multiple components separated by a reaction arrow).
 */
(function(global) {
    'use strict';

    var _nextAtomId = 1;
    var _nextBondId = 1;

    // Element properties: valence, colour, mass
    var ELEMENTS = {
        'C':  { valence: 4, color: '#333333', mass: 12 },
        'N':  { valence: 3, color: '#2563eb', mass: 14 },
        'O':  { valence: 2, color: '#dc2626', mass: 16 },
        'S':  { valence: 2, color: '#ca8a04', mass: 32 },
        'P':  { valence: 3, color: '#ea580c', mass: 31 },
        'F':  { valence: 1, color: '#16a34a', mass: 19 },
        'Cl': { valence: 1, color: '#16a34a', mass: 35 },
        'Br': { valence: 1, color: '#9333ea', mass: 80 },
        'I':  { valence: 1, color: '#7c3aed', mass: 127 },
        'H':  { valence: 1, color: '#333333', mass: 1 },
        'Si': { valence: 4, color: '#64748b', mass: 28 },
        'B':  { valence: 3, color: '#f59e0b', mass: 11 },
        'Se': { valence: 2, color: '#ca8a04', mass: 79 },
        'As': { valence: 3, color: '#bd93f9', mass: 75 },
        'Te': { valence: 2, color: '#ca8a04', mass: 128 },
        'Na': { valence: 1, color: '#ab5cf2', mass: 23 },
        'K':  { valence: 1, color: '#8f40d4', mass: 39 },
        'Ca': { valence: 2, color: '#3dff00', mass: 40 },
        'Mg': { valence: 2, color: '#8aff00', mass: 24 },
        'Fe': { valence: 3, color: '#e06633', mass: 56 },
        'Zn': { valence: 2, color: '#7d80b0', mass: 65 },
        'Cu': { valence: 2, color: '#c88033', mass: 64 },
        'Pt': { valence: 4, color: '#d0d0e0', mass: 195 },
        'Li': { valence: 1, color: '#cc80ff', mass: 7 },
        'Al': { valence: 3, color: '#bfa6a6', mass: 27 },
        'Sn': { valence: 4, color: '#668080', mass: 119 },
        'R':  { valence: 1, color: '#64748b', mass: 0 }
    };

    var BOND_SINGLE = 1;
    var BOND_DOUBLE = 2;
    var BOND_TRIPLE = 3;

    var STEREO_NONE = 0;
    var STEREO_WEDGE = 1;
    var STEREO_DASH = 6;

    function Atom(symbol, x, y) {
        this.id = _nextAtomId++;
        this.symbol = symbol || 'C';
        // FIX: use explicit undefined check instead of || to avoid discarding valid 0 coordinates
        this.x = (x !== undefined && x !== null) ? x : 0;
        this.y = (y !== undefined && y !== null) ? y : 0;
        this.charge = 0;
        this.isotope = 0;
        this.mapNumber = 0;          // atom-atom mapping for reactions
        this.hydrogens = -1;         // -1 = auto-calculate
        this.aromatic = false;
        this.chirality = '';
        this.radical = 0;
        this.cipLabel = '';          // CIP label: 'R' or 'S' (assigned by CIPStereo)
        this.selected = false;
        this.highlighted = false;
        this.bgColor = null;         // background highlight colour
        this.data = null;            // user-attached data
        // R-group label: an atom with symbol 'R#' and rgroup n (1..32) is the
        // generic group Rn. 0 = not an R-group atom.
        this.rgroup = 0;
        // R-group member attachment point: 0 none, 1 first, 2 second,
        // 3 both (the MOL V2000 M  APO values; V3000 writes 3 as -1).
        this.attachPoint = 0;
        // R-group definition membership: the fragment this atom is in is
        // one member of R-group n (an RGfile / V3000 RGROUP member). 0 for
        // the root structure.
        this.rgroupMember = 0;
        // Text a '*' atom is drawn with: a patent's Ar, X, Het or R'. Read
        // and written as a CXSMILES label and a molfile atom alias.
        this.alias = '';
    }

    Atom.prototype.getElement = function() {
        return ELEMENTS[this.symbol] || ELEMENTS['C'];
    };

    Atom.prototype.clone = function() {
        var a = new Atom(this.symbol, this.x, this.y);
        a.charge = this.charge;
        a.isotope = this.isotope;
        a.mapNumber = this.mapNumber;
        a.hydrogens = this.hydrogens;
        a.aromatic = this.aromatic;
        a.chirality = this.chirality;
        a.radical = this.radical;
        a.cipLabel = this.cipLabel;
        a.bgColor = this.bgColor;
        // FIX: previously clone() dropped mapHighlighted and data, so
        // History.toJSON()/fromJSON drifted from the live atom on undo/redo.
        a.mapHighlighted = !!this.mapHighlighted;
        a.data = this.data;
        a.rgroup = this.rgroup || 0;
        a.attachPoint = this.attachPoint || 0;
        a.rgroupMember = this.rgroupMember || 0;
        a.alias = this.alias || '';
        return a;
    };

    function Bond(atom1Id, atom2Id, type) {
        this.id = _nextBondId++;
        this.atom1 = atom1Id;
        this.atom2 = atom2Id;
        this.type = type || BOND_SINGLE;  // 1, 2, 3
        this.stereo = STEREO_NONE;        // 0=none, 1=wedge, 6=dash
        this.stereoKind = '';             // 'wedge' or SMILES 'directional'
        this.cipLabel = '';          // CIP label: 'E' or 'Z' (assigned by CIPStereo)
        this.selected = false;
        this.highlighted = false;
        this.bgColor = null;
        this.data = null;
        // Multi-centre (position-variation) bond: the bond joins a '*' atom
        // to a substituent, and `endpoints` lists the ids of the atoms the
        // substituent may be attached to (V3000 ENDPTS=, ATTACH=ANY).
        this.endpoints = null;
        this.attach = '';
    }

    Bond.prototype.clone = function() {
        var b = new Bond(this.atom1, this.atom2, this.type);
        b.stereo = this.stereo;
        b.stereoKind = this.stereoKind;
        b.cipLabel = this.cipLabel;
        b.bgColor = this.bgColor;
        // FIX: also copy `data` so user-attached metadata survives clone().
        b.data = this.data;
        if (this.endpoints) b.endpoints = this.endpoints.slice();
        b.attach = this.attach || '';
        if (this.depictStereo) {
            b.depictStereo = this.depictStereo;
            b.depictStereoFromAtom = this.depictStereoFromAtom;
            b.depictStereoDrawn = !!this.depictStereoDrawn;
        }
        return b;
    };

    Bond.prototype.otherAtom = function(atomId) {
        return this.atom1 === atomId ? this.atom2 : this.atom1;
    };

    // v2.0.31: curly-arrow endpoint remap helper. Used by Molecule.clone()
    // to chase atom-endpoint refs through the per-clone idMap and
    // bond-endpoint refs through the parallel bondIdMap.
    // v2.0.33: delegate to editor/CurlyArrowEndpoint.js when available so the
    // kind-dispatch lives in one place. Fallback closure keeps Molecule
    // self-sufficient if loaded outside the bundle.
    function remapEndpoint(ep, idMap, bondIdMap) {
        if (typeof CurlyArrowEndpoint !== 'undefined' && CurlyArrowEndpoint.remapEndpoint) {
            return CurlyArrowEndpoint.remapEndpoint(ep, idMap, bondIdMap);
        }
        if (!ep) { return ep; }
        if (ep.kind === 'bond') {
            return { kind: 'bond', bondId: (ep.bondId in bondIdMap) ? bondIdMap[ep.bondId] : ep.bondId };
        }
        return { kind: 'atom', atomId: (ep.atomId in idMap) ? idMap[ep.atomId] : ep.atomId };
    }

    // =========================================================================
    // Molecule
    // =========================================================================
    function Molecule() {
        this.atoms = [];
        this.bonds = [];
        this.name = '';               // molecule name (line 1 of MOL header / SDF > <NAME>)
        this.program = '';             // line 2 of MOL header (program/timestamp stamp)
        this.comment = '';             // line 3 of MOL header (free-text comment) / SDF > <COMMENT>
        this.data = null;              // optional molecule-level metadata
        this.reactionArrow = null;    // { x1, y1, x2, y2 }
        this.rxnNamedAgents = null;   // Headers of atomless RXN agents, independent of the arrow label
        this.reactionPlusSigns = null; // FIX: initialize property read by getBounds() to avoid undefined access
        // v2.0.29: Mechanism curly-arrow annotations — curly electron-flow
        // arrows. Each entry: { id, style: 'pair'|'single',
        //                       from: { kind, atomId }, to: { kind, atomId },
        //                       controlOffset: <number|null> }
        // See editor/CurlyArrows.js for the geometry + SVG factory.
        this.curlyArrows = [];
        // Free-text notes placed on the canvas: { id, x, y, text }. They are
        // drawing annotations, not chemistry, so no structure file carries
        // them; undo/redo and the editor's own JSON keep them.
        this.notes = [];
        // True once the user typed the name: edits then keep it, where a
        // name that came from a file or a lookup is dropped on the first edit.
        this.nameLocked = false;
        // R-group logic per R number: { thenR, restH, occur } (RLOGIC /
        // M  LOG). Absent entries mean the defaults 0, 0, '>0'.
        this.rgroupLogic = {};
        this._atomMap = {};           // id → atom
        this._bondMap = {};           // id → bond
        this._adjacency = {};         // atomId → [bondId, ...]
    }

    // --- Atom operations ---

    Molecule.prototype.addAtom = function(symbol, x, y) {
        var atom = new Atom(symbol, x, y);
        this.atoms.push(atom);
        this._atomMap[atom.id] = atom;
        this._adjacency[atom.id] = [];
        return atom;
    };

    Molecule.prototype.removeAtom = function(atomId) {
        // Remove all bonds connected to this atom
        var bondsToRemove = (this._adjacency[atomId] || []).slice();
        for (var i = 0; i < bondsToRemove.length; i++) {
            this.removeBond(bondsToRemove[i]);
        }
        // v2.0.29: also drop any curly arrows that reference this atom so
        // we never end up rendering an arrow to a deleted endpoint.
        // v2.0.31: cascade covers BOTH endpoint kinds — atom endpoints by
        // direct id match, bond endpoints by checking if the to-be-removed
        // bonds list contains the arrow's bondId.
        if (this.curlyArrows && this.curlyArrows.length) {
            var doomedBondIds = {};
            for (var bi = 0; bi < bondsToRemove.length; bi++) { doomedBondIds[bondsToRemove[bi]] = true; }
            this.curlyArrows = this.curlyArrows.filter(function(ca) {
                if (ca.from.kind === 'atom' && ca.from.atomId === atomId) { return false; }
                if (ca.to.kind   === 'atom' && ca.to.atomId   === atomId) { return false; }
                if (ca.from.kind === 'bond' && doomedBondIds[ca.from.bondId]) { return false; }
                if (ca.to.kind   === 'bond' && doomedBondIds[ca.to.bondId])   { return false; }
                return true;
            });
        }
        // Remove atom
        this.atoms = this.atoms.filter(function(a) { return a.id !== atomId; });
        delete this._atomMap[atomId];
        delete this._adjacency[atomId];
        // A multi-centre bond that listed this atom as a possible
        // attachment loses it; below two endpoints it is no longer a
        // position variation (see _settleMulticentre).
        for (var mb = this.bonds.length - 1; mb >= 0; mb--) {
            var mcb = this.bonds[mb];
            if (!mcb.endpoints) continue;
            var at = mcb.endpoints.indexOf(atomId);
            if (at < 0) continue;
            mcb.endpoints.splice(at, 1);
            this._settleMulticentre(mcb);
        }
    };

    // The '*' end of a multi-centre bond (atom1 by convention, as in V3000).
    Molecule.prototype.multicentreStar = function(bond) {
        if (!bond || !bond.endpoints) return null;
        var a1 = this._atomMap[bond.atom1], a2 = this._atomMap[bond.atom2];
        if (a2 && a2.symbol === '*' && !(a1 && a1.symbol === '*')) return a2;
        return a1 || null;
    };

    // The substituent end of a multi-centre bond.
    Molecule.prototype.multicentreSubstituent = function(bond) {
        var star = this.multicentreStar(bond);
        if (!star) return null;
        return this._atomMap[bond.otherAtom(star.id)] || null;
    };

    Molecule.prototype.multicentreBonds = function() {
        return this.bonds.filter(function(b) { return !!(b.endpoints && b.endpoints.length); });
    };

    // Is this atom the '*' end of a multi-centre bond?
    Molecule.prototype.isMulticentreStar = function(atomId) {
        var adj = this._adjacency[atomId] || [];
        for (var i = 0; i < adj.length; i++) {
            var b = this._bondMap[adj[i]];
            if (b && b.endpoints && b.endpoints.length) {
                var star = this.multicentreStar(b);
                if (star && star.id === atomId) return true;
            }
        }
        return false;
    };

    // Make a multi-centre bond from the substituent atom to the given
    // endpoint atoms (at least two). A '*' atom is added at the centroid of
    // the endpoints and becomes atom1 of the new bond. Returns the bond.
    Molecule.prototype.addMulticentreBond = function(substituentId, endpointIds, type) {
        var ends = [];
        for (var i = 0; i < endpointIds.length; i++) {
            var id = endpointIds[i];
            if (this._atomMap[id] && ends.indexOf(id) < 0 && id !== substituentId) ends.push(id);
        }
        if (ends.length < 2 || !this._atomMap[substituentId]) return null;
        var c = this._centroid(ends);
        var star = this.addAtom('*', c.x, c.y);
        var bond = this.addBond(star.id, substituentId, type || BOND_SINGLE);
        bond.endpoints = ends;
        bond.attach = 'ANY';
        return bond;
    };

    Molecule.prototype._centroid = function(ids) {
        var x = 0, y = 0, n = 0;
        for (var i = 0; i < ids.length; i++) {
            var a = this._atomMap[ids[i]];
            if (!a) continue;
            x += a.x; y += a.y; n++;
        }
        return n ? { x: x / n, y: y / n } : { x: 0, y: 0 };
    };

    // Below two endpoints a multi-centre bond is not a variation: with one
    // left it becomes an ordinary bond to that atom; with none, the '*'
    // atom goes and the substituent stays where it is.
    Molecule.prototype._settleMulticentre = function(bond) {
        if (!bond.endpoints || bond.endpoints.length >= 2) return;
        var star = this.multicentreStar(bond);
        var sub = this.multicentreSubstituent(bond);
        var left = bond.endpoints.slice();
        var type = bond.type;
        bond.endpoints = null;
        bond.attach = '';
        if (star) this.removeAtom(star.id);
        if (sub && left.length === 1 && this._atomMap[left[0]] && !this.getBondBetween(sub.id, left[0])) {
            this.addBond(left[0], sub.id, type);
        }
    };

    // Keep each '*' at the centroid of its endpoints (it is derived data:
    // the endpoints move, the star follows).
    Molecule.prototype.syncMulticentreStars = function() {
        for (var i = 0; i < this.bonds.length; i++) {
            var b = this.bonds[i];
            if (!b.endpoints || !b.endpoints.length) continue;
            var star = this.multicentreStar(b);
            if (!star) continue;
            var c = this._centroid(b.endpoints);
            star.x = c.x; star.y = c.y;
        }
    };

    // After a fresh layout the substituent of a multi-centre bond sits
    // wherever its fragment was placed. Bring it back beside its ring: the
    // star goes to the centroid and the substituent's fragment is moved so
    // the attaching atom is one bond length out from it, pointing away from
    // the ring's own centre.
    Molecule.prototype.placeMulticentreSubstituents = function() {
        this.syncMulticentreStars();
        var mcs = this.multicentreBonds();
        for (var i = 0; i < mcs.length; i++) {
            var b = mcs[i];
            var star = this.multicentreStar(b), sub = this.multicentreSubstituent(b);
            if (!star || !sub) continue;
            // Direction: from the centre of the endpoints' whole fragment out
            // through the endpoints' centroid.
            var frag = this._fragmentOf(b.endpoints[0], star.id);
            var fc = this._centroid(frag);
            var dx = star.x - fc.x, dy = star.y - fc.y;
            var len = Math.sqrt(dx * dx + dy * dy);
            if (len < 1e-6) {
                // Endpoints around the fragment centre (a whole ring): point
                // from the centroid to the middle of the first two endpoints.
                var e0 = this._atomMap[b.endpoints[0]], e1 = this._atomMap[b.endpoints[1]];
                dx = (e0.x + e1.x) / 2 - star.x; dy = (e0.y + e1.y) / 2 - star.y;
                len = Math.sqrt(dx * dx + dy * dy) || 1;
            }
            dx /= len; dy /= len;
            var reach = 0;
            for (var k = 0; k < b.endpoints.length; k++) {
                var e = this._atomMap[b.endpoints[k]];
                var d = Math.sqrt((e.x - star.x) * (e.x - star.x) + (e.y - star.y) * (e.y - star.y));
                if (d > reach) reach = d;
            }
            var tx = star.x + dx * (reach + BOND_LENGTH), ty = star.y + dy * (reach + BOND_LENGTH);
            var subFrag = this._fragmentOf(sub.id, star.id);
            var sx = tx - sub.x, sy = ty - sub.y;
            for (var f = 0; f < subFrag.length; f++) {
                var fa = this._atomMap[subFrag[f]];
                fa.x += sx; fa.y += sy;
            }
        }
    };

    // Atom ids connected to startId, not crossing the excluded atom.
    Molecule.prototype._fragmentOf = function(startId, excludeId) {
        var seen = {}, out = [], stack = [startId];
        seen[excludeId] = true;
        while (stack.length) {
            var id = stack.pop();
            if (seen[id]) continue;
            seen[id] = true;
            out.push(id);
            var nb = this.getNeighbors(id);
            for (var i = 0; i < nb.length; i++) if (!seen[nb[i]]) stack.push(nb[i]);
        }
        return out;
    };

    // Directions (radians, screen y down) with the most room around an atom,
    // for drawing an attachment-point mark: the bisector of the widest gap
    // between its bonds, or two directions when two marks are needed.
    Molecule.prototype.freeAngles = function(atomId, count) {
        var atom = this._atomMap[atomId];
        count = count || 1;
        if (!atom) return [];
        var angles = [];
        var nb = this.getNeighbors(atomId);
        for (var i = 0; i < nb.length; i++) {
            var o = this._atomMap[nb[i]];
            if (o) angles.push(Math.atan2(o.y - atom.y, o.x - atom.x));
        }
        if (!angles.length) return count === 1 ? [0] : [-Math.PI / 6, Math.PI / 6];
        angles.sort(function(a, b) { return a - b; });
        var gaps = [];
        for (var g = 0; g < angles.length; g++) {
            var from = angles[g];
            var to = g + 1 < angles.length ? angles[g + 1] : angles[0] + 2 * Math.PI;
            gaps.push({ from: from, size: to - from });
        }
        gaps.sort(function(a, b) { return b.size - a.size; });
        if (count === 1) return [gaps[0].from + gaps[0].size / 2];
        if (gaps.length === 1 || gaps[0].size > 2 * gaps[1].size) {
            return [gaps[0].from + gaps[0].size / 3, gaps[0].from + 2 * gaps[0].size / 3];
        }
        return [gaps[0].from + gaps[0].size / 2, gaps[1].from + gaps[1].size / 2];
    };

    // --- R-group definitions ---

    // Members of each R-group definition: { n: [[atomId, ...], ...] }, one
    // list per member fragment, ordered left to right.
    Molecule.prototype.rgroupDefinitions = function() {
        var defs = {};
        var self = this;
        var comps = this.getComponents();
        for (var i = 0; i < comps.length; i++) {
            var first = this._atomMap[comps[i][0]];
            var n = first ? (first.rgroupMember || 0) : 0;
            if (!n) continue;
            (defs[n] = defs[n] || []).push(comps[i]);
        }
        Object.keys(defs).forEach(function(n) {
            defs[n].sort(function(a, b) { return self._centroid(a).x - self._centroid(b).x; });
        });
        return defs;
    };

    Molecule.prototype.hasRgroupDefinitions = function() {
        for (var i = 0; i < this.atoms.length; i++) if (this.atoms[i].rgroupMember) return true;
        return false;
    };

    // Atoms of the root structure (not in any R-group member).
    Molecule.prototype.rootAtomIds = function() {
        return this.atoms.filter(function(a) { return !a.rgroupMember; }).map(function(a) { return a.id; });
    };

    // '' when every fragment is wholly root or wholly one member; otherwise
    // why the definitions cannot be written.
    Molecule.prototype.checkRgroupDefinitions = function() {
        var comps = this.getComponents();
        for (var i = 0; i < comps.length; i++) {
            var n0 = null;
            for (var k = 0; k < comps[i].length; k++) {
                var n = this._atomMap[comps[i][k]].rgroupMember || 0;
                if (n0 === null) n0 = n;
                else if (n !== n0) return 'An R-group member fragment is bonded to another structure; separate it before saving';
            }
        }
        var mcs = this.multicentreBonds();
        for (var m = 0; m < mcs.length; m++) {
            var star = this.multicentreStar(mcs[m]);
            var side = star ? (star.rgroupMember || 0) : 0;
            for (var e = 0; e < mcs[m].endpoints.length; e++) {
                if ((this._atomMap[mcs[m].endpoints[e]].rgroupMember || 0) !== side) {
                    return 'A position-variation bond joins an R-group member to another structure';
                }
            }
        }
        return '';
    };

    // A new molecule holding a copy of the given atoms, the bonds among them
    // and the position-variation endpoints that stay inside the subset.
    Molecule.prototype.subMolecule = function(atomIds) {
        var out = new Molecule();
        var idMap = {};
        var self = this;
        out.name = this.name; out.program = this.program; out.comment = this.comment;
        atomIds.forEach(function(id) {
            var a = self._atomMap[id];
            if (!a) return;
            var c = a.clone();
            c.rgroupMember = 0;     // the copy is a standalone CTAB
            out.atoms.push(c);
            out._atomMap[c.id] = c;
            out._adjacency[c.id] = [];
            idMap[id] = c.id;
        });
        this.bonds.forEach(function(b) {
            if (!(b.atom1 in idMap) || !(b.atom2 in idMap)) return;
            var nb = out.addBond(idMap[b.atom1], idMap[b.atom2], b.type);
            nb.stereo = b.stereo; nb.stereoKind = b.stereoKind || ''; nb.cipLabel = b.cipLabel || '';
            if (b.depictStereo) { nb.depictStereo = b.depictStereo; nb.depictStereoFromAtom = idMap[b.depictStereoFromAtom]; nb.depictStereoDrawn = !!b.depictStereoDrawn; }
            if (b.endpoints && b.endpoints.length) {
                nb.endpoints = b.endpoints.filter(function(id) { return id in idMap; })
                    .map(function(id) { return idMap[id]; });
                nb.attach = b.attach || 'ANY';
            }
        });
        return out;
    };

    // --- Canvas notes ---

    var _nextNoteId = 1;
    Molecule.MAX_NOTES = 500;
    Molecule.MAX_NOTE_LENGTH = 500;

    Molecule.prototype.addNote = function(x, y, text) {
        if (this.notes.length >= Molecule.MAX_NOTES) return null;
        var note = { id: _nextNoteId++, x: x, y: y,
                     text: String(text == null ? '' : text).replace(/[\r\n]+/g, ' ').substring(0, Molecule.MAX_NOTE_LENGTH) };
        this.notes.push(note);
        return note;
    };

    Molecule.prototype.getNote = function(noteId) {
        for (var i = 0; i < this.notes.length; i++) if (this.notes[i].id === noteId) return this.notes[i];
        return null;
    };

    Molecule.prototype.removeNote = function(noteId) {
        this.notes = this.notes.filter(function(n) { return n.id !== noteId; });
    };

    Molecule.prototype.getAtom = function(atomId) {
        return this._atomMap[atomId] || null;
    };

    Molecule.prototype.getAtomAt = function(x, y, radius) {
        radius = radius || 15;
        var rSq = radius * radius;
        for (var i = this.atoms.length - 1; i >= 0; i--) {
            var a = this.atoms[i];
            var dx = a.x - x, dy = a.y - y;
            if (dx * dx + dy * dy <= rSq) return a;
        }
        return null;
    };

    // --- Bond operations ---

    Molecule.prototype.addBond = function(atom1Id, atom2Id, type) {
        // Check if bond already exists
        var existing = this.getBondBetween(atom1Id, atom2Id);
        if (existing) return existing;

        var bond = new Bond(atom1Id, atom2Id, type);
        this.bonds.push(bond);
        this._bondMap[bond.id] = bond;
        if (!this._adjacency[atom1Id]) this._adjacency[atom1Id] = [];
        if (!this._adjacency[atom2Id]) this._adjacency[atom2Id] = [];
        this._adjacency[atom1Id].push(bond.id);
        this._adjacency[atom2Id].push(bond.id);
        return bond;
    };

    Molecule.prototype.removeBond = function(bondId) {
        var bond = this._bondMap[bondId];
        if (!bond) return;
        this.bonds = this.bonds.filter(function(b) { return b.id !== bondId; });
        delete this._bondMap[bondId];
        // Remove from adjacency
        var adj1 = this._adjacency[bond.atom1];
        if (adj1) this._adjacency[bond.atom1] = adj1.filter(function(id) { return id !== bondId; });
        var adj2 = this._adjacency[bond.atom2];
        if (adj2) this._adjacency[bond.atom2] = adj2.filter(function(id) { return id !== bondId; });
        // A '*' left behind by a removed multi-centre bond means nothing.
        if (bond.endpoints && bond.endpoints.length) {
            var stars = [this._atomMap[bond.atom1], this._atomMap[bond.atom2]];
            for (var si = 0; si < stars.length; si++) {
                var st = stars[si];
                if (st && st.symbol === '*' && (this._adjacency[st.id] || []).length === 0) {
                    this.atoms = this.atoms.filter(function(a) { return a.id !== st.id; });
                    delete this._atomMap[st.id];
                    delete this._adjacency[st.id];
                }
            }
        }
        // v2.0.31: cascade into bond-endpoint curly arrows so a removed bond
        // doesn't leave an arrow pointing into thin air.
        if (this.curlyArrows && this.curlyArrows.length) {
            this.curlyArrows = this.curlyArrows.filter(function(ca) {
                if (ca.from.kind === 'bond' && ca.from.bondId === bondId) { return false; }
                if (ca.to.kind   === 'bond' && ca.to.bondId   === bondId) { return false; }
                return true;
            });
        }
    };

    Molecule.prototype.getBond = function(bondId) {
        return this._bondMap[bondId] || null;
    };

    Molecule.prototype.getBondBetween = function(atom1Id, atom2Id) {
        var adj = this._adjacency[atom1Id] || [];
        for (var i = 0; i < adj.length; i++) {
            var bond = this._bondMap[adj[i]];
            if (bond && (bond.atom1 === atom2Id || bond.atom2 === atom2Id)) return bond;
        }
        return null;
    };

    Molecule.prototype.getBondAt = function(x, y, radius) {
        radius = radius || 8;
        var best = null, bestDist = radius;
        for (var i = 0; i < this.bonds.length; i++) {
            var b = this.bonds[i];
            var a1 = this._atomMap[b.atom1];
            var a2 = this._atomMap[b.atom2];
            if (!a1 || !a2) continue;
            var dist = pointToSegmentDist(x, y, a1.x, a1.y, a2.x, a2.y);
            if (dist < bestDist) {
                bestDist = dist;
                best = b;
            }
        }
        return best;
    };

    Molecule.prototype.getBondsOfAtom = function(atomId) {
        var bondIds = this._adjacency[atomId] || [];
        var self = this;
        return bondIds.map(function(id) { return self._bondMap[id]; }).filter(Boolean);
    };

    Molecule.prototype.getNeighbors = function(atomId) {
        var bonds = this.getBondsOfAtom(atomId);
        return bonds.map(function(b) { return b.otherAtom(atomId); });
    };

    Molecule.prototype.degree = function(atomId) {
        return (this._adjacency[atomId] || []).length;
    };

    Molecule.prototype.bondOrderSum = function(atomId) {
        var bonds = this.getBondsOfAtom(atomId);
        var sum = 0;
        for (var i = 0; i < bonds.length; i++) sum += bonds[i].type;
        return sum;
    };

    // --- Hydrogen calculation ---

    // Aromatic valences: when an atom is flagged as aromatic and its bonds
    // are stored as single (from aromatic SMILES input), one valence is
    // reserved for the pi-system contribution.  This table gives the
    // effective valence for implicit-H calculation on aromatic atoms.
    // Multi-valence table: lists allowed valences (ascending) for elements
    // that can be hypervalent.  calcHydrogens picks the smallest valence
    // that accommodates the current bond order sum + charge.
    var MULTI_VALENCE = {
        'N': [3, 5], 'P': [3, 5], 'As': [3, 5],
        'S': [2, 4, 6], 'Se': [2, 4, 6], 'Te': [2, 4, 6],
        'B': [3], 'C': [4], 'O': [2], 'F': [1], 'Cl': [1, 3, 5, 7],
        'Br': [1, 3, 5, 7], 'I': [1, 3, 5, 7]
    };

    var AROMATIC_VALENCE = {
        'C': 3,   // 4 - 1 pi electron => 3 sigma bonds
        'N': 2,   // pyridine-type N: donates 1 pi electron, 2 sigma bonds
                  // (pyrrole-type [nH] uses explicit H path, not this table)
        'O': 2,   // furan-type O: contributes lone pair, 2 ring bonds
        'S': 2,   // thiophene-type S: same as O
        'B': 2,   // boron aromatic: 3 - 1 pi = 2 sigma bonds
        'P': 2    // phosphorus aromatic: same pattern as N
    };

    // v1.8.26: STANDARD_VALENCES + getDefaultValence were each defined
    // byte-identically (modulo whitespace) in BOTH SmilesParser.js and
    // SmilesWriter.js. They are the implicit-H valence model used by the
    // SMILES round-trip layer; this is the single canonical home.
    // (Distinct from MULTI_VALENCE above — e.g. Cl is [1] here, [1,3,5,7]
    // there — because the SMILES layer uses the conservative neutral
    // valence set, not the hypervalent set.)
    var STANDARD_VALENCES = {
        'B':  [3],        'C':  [4],        'N':  [3, 5],
        'O':  [2],        'P':  [3, 5],     'S':  [2, 4, 6],
        'F':  [1],        'Cl': [1],        'Br': [1],
        'I':  [1],        'H':  [1],        'Si': [4],
        'Se': [2, 4, 6],  'As': [3, 5],     'Te': [2, 4, 6]
    };

    // getDefaultValence(symbol, bondSum, charge) → the smallest standard
    // valence that covers the atom's current bond order + |charge|, or
    // the largest standard valence if none is large enough. Returns 0
    // for elements not in STANDARD_VALENCES.
    function getDefaultValence(symbol, bondSum, charge) {
        var vList = STANDARD_VALENCES[symbol];
        if (!vList) return 0;
        var target = bondSum + Math.abs(charge || 0);
        for (var i = 0; i < vList.length; i++) {
            if (vList[i] >= target) return vList[i];
        }
        return vList[vList.length - 1];
    }

    // v1.8.26: symbol → atomic-number lookup. Previously duplicated four
    // times (CIPStereo.js as ATOMIC_NUMBER, SMSDGraph.js / SmilesWriter.js
    // / SmartsParser.js as ATOMIC_NUMBERS) with three different coverage
    // levels. This is the canonical superset: H(1)–U(92) plus the
    // R-group placeholder 'R': 0. All four modules now alias this.
    var ATOMIC_NUMBERS = {
        'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8,
        'F': 9, 'Ne': 10, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15,
        'S': 16, 'Cl': 17, 'Ar': 18, 'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22,
        'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26, 'Co': 27, 'Ni': 28, 'Cu': 29,
        'Zn': 30, 'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34, 'Br': 35, 'Kr': 36,
        'Rb': 37, 'Sr': 38, 'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42, 'Tc': 43,
        'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48, 'In': 49, 'Sn': 50,
        'Sb': 51, 'Te': 52, 'I': 53, 'Xe': 54, 'Cs': 55, 'Ba': 56, 'La': 57,
        'Ce': 58, 'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62, 'Eu': 63, 'Gd': 64,
        'Tb': 65, 'Dy': 66, 'Ho': 67, 'Er': 68, 'Tm': 69, 'Yb': 70, 'Lu': 71,
        'Hf': 72, 'Ta': 73, 'W': 74, 'Re': 75, 'Os': 76, 'Ir': 77, 'Pt': 78,
        'Au': 79, 'Hg': 80, 'Tl': 81, 'Pb': 82, 'Bi': 83, 'Po': 84, 'At': 85,
        'Rn': 86, 'Fr': 87, 'Ra': 88, 'Ac': 89, 'Th': 90, 'Pa': 91, 'U': 92,
        'R': 0
    };

    // Exocyclic double-bond partners that take a ring carbon's pi electron.
    var EXO_ACCEPTOR = { N: true, O: true, S: true, Se: true };
    var AROMATIC_RING_LIMIT = 8;

    // In indolizine and azulene the 4n+2 circuit follows the outside of
    // two fused rings. Join the paths opposite their common bond without
    // extending the cycle search to unrelated large rings.
    function addFusedPerimeters(mol, rings, aromaticAtoms) {
        var paths = {};
        var count = rings.length;
        function perceived(id) { return aromaticAtoms[id]; }
        function saturatedCarbon(id) {
            var atom = mol.getAtom(id);
            return atom.symbol === 'C' && !atom.aromatic && !atom.charge &&
                mol.bondOrderSum(id) === mol.degree(id);
        }
        for (var r = 0; r < count; r++) {
            var ring = rings[r].atoms;
            if (ring.some(saturatedCarbon)) continue;
            for (var i = 0; i < ring.length; i++) {
                var a = ring[i], b = ring[(i + 1) % ring.length];
                if (mol.degree(a) !== 3 || mol.degree(b) !== 3) continue;
                var bond = mol.getBondBetween(a, b);
                if (bond.type !== BOND_SINGLE) continue;
                var path = ring.slice(i + 1).concat(ring.slice(0, i + 1));
                var others = paths[bond.id] || (paths[bond.id] = []);
                for (var j = 0; j < others.length; j++) {
                    var other = others[j];
                    if (path.length + other.length - 2 <= AROMATIC_RING_LIMIT) continue;
                    if (path.every(perceived) && other.every(perceived)) continue;
                    var interior = other.slice(1, -1);
                    if (interior.some(function(id) { return path.indexOf(id) !== -1; })) continue;
                    if (other[0] === b) interior.reverse();
                    rings.push({ atoms: path.concat(interior) });
                }
                others.push(path);
            }
        }
        return rings.length > count;
    }

    // Shared Hückel perception for writer and matcher paths.
    // Returns atom id -> true for aromatic atoms. When ringsOut is given, the
    // atom lists of the rings found aromatic are pushed onto it.
    function perceiveAromaticity(mol, ringsOut) {
        var aromaticAtoms = {};
        var aromaticElements = { 'C': true, 'N': true, 'O': true, 'S': true };
        var rings = mol.findRings(AROMATIC_RING_LIMIT);
        var found = {};

        // Rings are checked in passes. In a Kekule fused system a ring may hold
        // only two of its own double bonds: the fusion atoms have theirs into the
        // neighbouring ring (one Kekule form of naphthalene, indole,
        // phenanthrene). Such a double bond is part of the same pi system once
        // that neighbour is found aromatic, so a later pass counts it as one pi
        // electron. A double bond to an atom outside any aromatic ring (a ring
        // ketone C=O, a fulvene C=C) still rules the ring out.
        var changed = true, checkedPerimeters = false;
        while (changed) {
        changed = false;
        for (var r = 0; r < rings.length; r++) {
            if (found[r]) continue;
            var ring = rings[r].atoms;
            if (ring.length < 3) continue;

            // Every ring atom must be a potential aromatic element.
            var allAromatic = true;
            for (var i = 0; i < ring.length; i++) {
                var atom = mol.getAtom(ring[i]);
                if (!atom || !aromaticElements[atom.symbol]) {
                    allAromatic = false;
                    break;
                }
            }
            if (!allAromatic) continue;

            // Count pi electrons, then apply the Hückel 4n+2 rule.
            var piElectrons = 0;
            var valid = true;
            for (var i = 0; i < ring.length; i++) {
                var atomId = ring[i];
                var atom = mol.getAtom(atomId);
                var sym = atom.symbol;

                // Inspect BOTH ring bonds at this atom for a double bond,
                // not just the bond to (i+1) — a Kekulé ring places the
                // double bond on alternating sides, so checking only one
                // direction under-counts. This order-independence is the
                // fix that the divergent copies lacked.
                var prevId = ring[(i - 1 + ring.length) % ring.length];
                var nextId = ring[(i + 1) % ring.length];
                var bondPrev = mol.getBondBetween(atomId, prevId);
                var bondNext = mol.getBondBetween(atomId, nextId);
                var hasDoubleBondInRing =
                    (bondPrev && bondPrev.type === BOND_DOUBLE) ||
                    (bondNext && bondNext.type === BOND_DOUBLE);

                if (sym === 'C') {
                    if (hasDoubleBondInRing) {
                        piElectrons += 1;            // one electron from the ring double bond
                    } else {
                        // Exocyclic double bond. To N, O, S or Se outside
                        // every ring (a ring C=O, C=N or C=S) the
                        // electronegative partner holds the pi pair and this
                        // C gives the ring none: 2-pyridone, uracil, coumarin
                        // and pterin rings count 6 electrons and are aromatic,
                        // as in the standard model and in the SMILES most data
                        // is written in. Into a ring already found aromatic it
                        // is one shared electron (fused Kekule systems). Any
                        // other (a fulvene C=C, or a C=N into a neighbouring
                        // ring not yet found aromatic) rules the ring out for
                        // this pass, so the result does not depend on which
                        // Kekule form was drawn.
                        var exoBonds = mol.getBondsOfAtom(atomId);
                        var hasExoDouble = false, fusedDouble = false, exoHetero = false;
                        for (var j = 0; j < exoBonds.length; j++) {
                            var other = exoBonds[j].otherAtom(atomId);
                            if (ring.indexOf(other) < 0 &&
                                exoBonds[j].type === BOND_DOUBLE) {
                                if (aromaticAtoms[other]) { fusedDouble = true; }
                                else if (EXO_ACCEPTOR[(mol.getAtom(other) || {}).symbol] &&
                                         !Molecule.inRingSmallerThan(mol, exoBonds[j], 9)) { exoHetero = true; }
                                else { hasExoDouble = true; }
                                break;
                            }
                        }
                        if (hasExoDouble) { valid = false; break; }
                        if (fusedDouble) { piElectrons += 1; continue; }
                        if (exoHetero) { continue; }        // 0 electrons
                        // Charged carbon with no in-ring double bond: the
                        // cyclopentadienyl anion [cH-] donates its lone pair
                        // (2 e-); tropylium [c+] has an empty p-orbital (0 e-).
                        var cCharge = atom.charge || 0;
                        if (cCharge === -1) {
                            piElectrons += 2;
                        } else if (cCharge === 1) {
                            piElectrons += 0;
                        } else if (atom.aromatic) {
                            piElectrons += 1;        // aromatic-flagged 'c'
                        } else {
                            // Neutral sp3 C, no in-ring and no exocyclic
                            // double bond → not part of any pi system.
                            valid = false; break;
                        }
                    }
                } else if (sym === 'N') {
                    if (hasDoubleBondInRing) {
                        piElectrons += 1;            // pyridine-type imine N
                    } else if (atom.charge === -1 && mol.degree(atomId) === 2 &&
                               atom.hydrogens <= 0 && mol.bondOrderSum(atomId) === 2) {
                        piElectrons += 2;            // deprotonated pyrrole
                    } else {
                        // Distinguish pyrrole-N (lone pair, 2 e-) from
                        // pyridine-N (1 e-) when ring bonds are all single
                        // (aromatic SMILES input or fully Kekulé-free ring).
                        var explH = atom.hydrogens;  // >=0 for bracket atoms, -1 for organic
                        if (atom.aromatic) {
                            // A neutral aromatic N donates its lone pair to the
                            // pi system (pyrrole-type, 2 e-) when it is sigma-
                            // saturated with 3 bonds (2 ring + H OR a C/N
                            // substituent) and has no in-ring double bond. This
                            // covers pyrrole '[nH]' AND N-alkyl / N-aryl
                            // pyrroles & imidazoles (organic 'n' with a
                            // substituent and no H, e.g. N-methylimidazole,
                            // caffeine, 1-methylindole). A degree-2 aromatic N
                            // keeps its lone pair in-plane (pyridine-type, 1 e-).
                            // A positively-charged N (pyridinium '[nH+]') is
                            // pyridine-type regardless — the lone pair is
                            // protonated / consumed.
                            var nCharge = atom.charge || 0;
                            var nSigma = mol.getNeighbors(atomId).length +
                                (explH > 0 ? explH : 0);
                            piElectrons += (nCharge <= 0 && nSigma >= 3) ? 2 : 1;
                        } else {
                            // Non-aromatic (Kekule) input with no in-ring double
                            // bond. Pyrrole-type (2 e-) when: bracket '[nH]';
                            // OR a neutral N that is sigma-saturated with 3
                            // all-single bonds (e.g. Kekule N-methylpyrrole
                            // 'CN1C=CC=C1'); OR the organic 2-neighbour all-
                            // single heuristic (implicit-H pyrrole). Otherwise
                            // pyridine-type (1 e-).
                            var bondSum = mol.bondOrderSum(atomId);
                            var totalNeighbors = mol.getNeighbors(atomId).length;
                            var nCharge2 = atom.charge || 0;
                            var nSigma2 = totalNeighbors + (explH > 0 ? explH : 0);
                            if (explH > 0 ||
                                (nCharge2 <= 0 && nSigma2 >= 3 && bondSum === totalNeighbors) ||
                                (explH < 0 && totalNeighbors === 2 && bondSum === 2)) {
                                piElectrons += 2;
                            } else {
                                piElectrons += 1;
                            }
                        }
                    }
                } else if (sym === 'O' || sym === 'S') {
                    // Pyrylium and thiopyrylium contribute one electron,
                    // unlike the lone-pair donors in furan and thiophene.
                    var pyrylium = atom.charge === 1 && atom.hydrogens <= 0 && mol.degree(atomId) === 2 &&
                        (hasDoubleBondInRing || atom.aromatic);
                    piElectrons += pyrylium ? 1 : 2;
                }
            }
            if (!valid) continue;

            var isHueckel = false;
            for (var n = 0; n <= 5; n++) {
                if (piElectrons === 4 * n + 2) { isHueckel = true; break; }
            }
            if (isHueckel) {
                for (var i = 0; i < ring.length; i++) {
                    aromaticAtoms[ring[i]] = true;
                }
                found[r] = true;
                changed = true;
                if (ringsOut) ringsOut.push(ring.slice());
            }
        }
        if (!changed && !checkedPerimeters && rings.length > 1 && Object.keys(found).length < rings.length) {
            checkedPerimeters = true;
            changed = addFusedPerimeters(mol, rings, aromaticAtoms);
        }
        }

        return aromaticAtoms;
    }

    function attachPointValence(atom) {
        var ap = atom.attachPoint || 0;
        return ap === 3 ? 2 : (ap === 1 || ap === 2 ? 1 : 0);
    }

    Molecule.prototype.calcHydrogens = function(atomId) {
        var atom = this._atomMap[atomId];
        if (!atom) return 0;
        if (atom.hydrogens >= 0) return atom.hydrogens;
        var elem = ELEMENTS[atom.symbol];
        if (!elem) return 0;
        // An R-group attachment point stands for the bond to the core, so it
        // takes a valence like a bond does (one each for the first and the
        // second point).
        var bondSum = this.bondOrderSum(atomId) + attachPointValence(atom);

        // For aromatic atoms whose bonds are stored as single (from aromatic
        // SMILES input like c1ccccc1), use the aromatic valence which accounts
        // for the pi electron donated to the aromatic system.
        if (atom.aromatic && AROMATIC_VALENCE[atom.symbol] !== undefined) {
            // Only apply aromatic valence when the atom has no explicit
            // double/triple bonds (i.e. aromatic SMILES input, not Kekule).
            var bonds = this.getBondsOfAtom(atomId);
            var hasMultipleBond = false;
            for (var i = 0; i < bonds.length; i++) {
                if (bonds[i].type > BOND_SINGLE) { hasMultipleBond = true; break; }
            }
            if (!hasMultipleBond) {
                // A charged ring carbon still has three sigma positions.
                // Protonation gives pyridine nitrogen a third one as well.
                var arVal = AROMATIC_VALENCE[atom.symbol] - Math.abs(atom.charge);
                if (atom.symbol === 'C' && Math.abs(atom.charge) === 1) arVal = 3;
                if (atom.symbol === 'N' && atom.charge === 1) arVal = 3;
                return Math.max(0, arVal - bondSum);
            }
        }

        var hCount = 0;
        var shifted = chargedValences(atom.symbol, atom.charge);
        if (shifted) {
            // A charged main-group atom takes the valences of the element it
            // is isoelectronic with (MDL / CTfile convention): N+ and O+ gain
            // a bond (NH4+, H3O+), B- gains one (BH4-), C+/C-, N-, O- lose one.
            // "Valence - |charge|" was right for the losses but turned a
            // molfile's ammonium C[NH3+] into C[NH+].
            for (var si = 0; si < shifted.length; si++) {
                if (shifted[si] >= bondSum) { hCount = shifted[si] - bondSum; break; }
            }
        } else if (atom.charge && !MULTI_VALENCE[atom.symbol]) {
            // A charged metal or proton (Fe2+, Cu+, Na+, H+) has no implicit
            // hydrogens; the neutral rule gave a molfile's Fe2+ one.
            hCount = 0;
        } else {
            // Use multi-valence table: pick the smallest standard valence that
            // accommodates the current bond order sum + absolute charge.
            var valences = MULTI_VALENCE[atom.symbol] || [elem.valence];
            var adjBondSum = bondSum + Math.abs(atom.charge);
            for (var vi = 0; vi < valences.length; vi++) {
                if (valences[vi] >= adjBondSum) {
                    hCount = valences[vi] - adjBondSum;
                    break;
                }
            }
        }
        // A radical centre has fewer hydrogens: one for a doublet (M  RAD 2),
        // two for a singlet or triplet carbene/nitrene (M  RAD 1 or 3).
        var radical = atom.radical || 0;
        if (radical > 0) hCount = Math.max(0, hCount - (radical === 2 ? 1 : 2));
        return hCount;
    };

    // Valences of the element a charged main-group atom is isoelectronic with
    // (atomic number minus charge), or null when the shift does not apply and
    // the neutral rule stays in force (metals, halide anions, unknown symbols).
    var ISOELECTRONIC_VALENCES = {
        5: [3], 6: [4], 7: [3, 5], 8: [2], 9: [1],
        13: [3], 14: [4], 15: [3, 5], 16: [2, 4, 6], 17: [1],
        32: [4], 33: [3, 5], 34: [2, 4, 6], 35: [1],
        51: [3, 5], 52: [2, 4, 6], 53: [1]
    };
    var CHARGE_SHIFT_ELEMENTS = {
        'B': true, 'C': true, 'N': true, 'O': true, 'Si': true, 'P': true, 'S': true,
        'As': true, 'Se': true, 'Te': true
    };
    function chargedValences(symbol, charge) {
        if (!charge || !CHARGE_SHIFT_ELEMENTS[symbol]) return null;
        var z = ATOMIC_NUMBERS[symbol];
        return ISOELECTRONIC_VALENCES[z - charge] || null;
    }

    // --- Molecule operations ---

    Molecule.prototype.clear = function() {
        this.atoms = [];
        this.bonds = [];
        this.name = '';
        this.program = '';      // FIX: also clear MOL header program line on reset
        this.comment = '';      // FIX: also clear MOL header comment line on reset
        this.data = null;
        this._atomMap = {};
        this._bondMap = {};
        this._adjacency = {};
        this.reactionArrow = null;
        this.rxnNamedAgents = null;
        this.reactionPlusSigns = null; // FIX: clear plus signs to avoid stale data after reset
        this.curlyArrows = [];         // v2.0.29: also clear mechanism arrows on reset
        this.notes = [];
        this.nameLocked = false;
        this.rgroupLogic = {};
    };

    Molecule.prototype.isEmpty = function() {
        return this.atoms.length === 0;
    };

    function copyNamedAgents(agents) {
        return agents && agents.map(function(agent) {
            return { index: agent.index, name: agent.name, program: agent.program, comment: agent.comment };
        });
    }

    Molecule.prototype.clone = function(options) {
        // Display copies share the source drawing's atom and bond overlay keys.
        var keepIds = options && options.preserveIds === true;
        var mol = new Molecule();
        mol.name = this.name;
        mol.program = this.program; // FIX: clone preserves MOL header program/comment
        mol.comment = this.comment;
        mol.data = this.data;
        mol.rxnNamedAgents = copyNamedAgents(this.rxnNamedAgents);
        mol.nameLocked = !!this.nameLocked;
        mol.rgroupLogic = JSON.parse(JSON.stringify(this.rgroupLogic || {}));
        mol.notes = (this.notes || []).map(function(n) { return { id: n.id, x: n.x, y: n.y, text: n.text }; });
        var idMap = {};
        for (var i = 0; i < this.atoms.length; i++) {
            var a = this.atoms[i].clone();
            var oldId = this.atoms[i].id;
            if (keepIds) a.id = oldId;
            mol.atoms.push(a);
            mol._atomMap[a.id] = a;
            mol._adjacency[a.id] = [];
            idMap[oldId] = a.id;
        }
        // v2.0.31: keep a bond-id remap so bond-endpoint curly arrows
        // (cloned below) can chase their new bond ids in the new molecule.
        var bondIdMap = {};
        for (var i = 0; i < this.bonds.length; i++) {
            var b = this.bonds[i].clone();
            if (keepIds) b.id = this.bonds[i].id;
            // FIX: use 'in' check instead of || to handle idMap value of 0 (theoretically possible)
            b.atom1 = (this.bonds[i].atom1 in idMap) ? idMap[this.bonds[i].atom1] : b.atom1;
            b.atom2 = (this.bonds[i].atom2 in idMap) ? idMap[this.bonds[i].atom2] : b.atom2;
            if (b.depictStereo && (b.depictStereoFromAtom in idMap)) b.depictStereoFromAtom = idMap[b.depictStereoFromAtom];
            bondIdMap[this.bonds[i].id] = b.id;
            if (b.endpoints) {
                b.endpoints = b.endpoints.map(function(id) { return (id in idMap) ? idMap[id] : id; });
            }
            mol.bonds.push(b);
            mol._bondMap[b.id] = b;
            if (mol._adjacency[b.atom1]) mol._adjacency[b.atom1].push(b.id);
            if (mol._adjacency[b.atom2]) mol._adjacency[b.atom2].push(b.id);
        }
        if (this.reactionArrow) {
            mol.reactionArrow = { x1: this.reactionArrow.x1, y1: this.reactionArrow.y1,
                                  x2: this.reactionArrow.x2, y2: this.reactionArrow.y2,
                                  type: this.reactionArrow.type,
                                  conditions: this.reactionArrow.conditions };
            if (this.reactionArrow.labelParts) {
                mol.reactionArrow.labelParts = {
                    conditions: this.reactionArrow.labelParts.conditions || '',
                    yield: this.reactionArrow.labelParts.yield || '',
                    note: this.reactionArrow.labelParts.note || ''
                };
            }
        }
        // FIX: also copy plus signs; previously clone() dropped them silently
        if (this.reactionPlusSigns) {
            mol.reactionPlusSigns = this.reactionPlusSigns.map(function(p) {
                return { x: p.x, y: p.y };
            });
        }
        // v2.0.29 + v2.0.31: clone mechanism curly arrows, remapping endpoint
        // refs through the idMap (atom endpoints) or bondIdMap (bond
        // endpoints) so they stay valid in the cloned molecule.
        if (this.curlyArrows && this.curlyArrows.length) {
            mol.curlyArrows = this.curlyArrows.map(function(ca) {
                return {
                    id: ca.id,
                    style: ca.style,
                    from: remapEndpoint(ca.from, idMap, bondIdMap),
                    to:   remapEndpoint(ca.to,   idMap, bondIdMap),
                    controlOffset: ca.controlOffset
                };
            });
        }
        return mol;
    };

    // --- v2.0.29: Curly-arrow (mechanism) operations ---
    // These are wrappers around CurlyArrows.createArrow that enforce
    // referential integrity (the addressed atoms must exist on this
    // molecule) and keep removeAtom from leaving orphaned arrows behind.

    // v2.0.34: soft cap on the per-molecule curly-arrow count. Tied to the
    // v2.0.31 security panel deferral (#3) — a malicious JSON import that
    // tried to push hundreds of thousands of arrows would otherwise consume
    // browser memory linearly. 10k is well above any realistic mechanism
    // diagram (e.g. a full enzyme reaction usually has 4-8 arrows).
    Molecule.MAX_CURLY_ARROWS = 10000;

    Molecule.prototype.addCurlyArrow = function(spec) {
        if (typeof CurlyArrows === 'undefined' || !CurlyArrows.createArrow) {
            throw new Error('CurlyArrows module not loaded; cannot add curly arrow');
        }
        if (this.curlyArrows.length >= Molecule.MAX_CURLY_ARROWS) {
            throw new Error('addCurlyArrow: per-molecule cap of ' + Molecule.MAX_CURLY_ARROWS + ' arrows reached');
        }
        this._assertEndpointResolves(spec.from, 'from');
        this._assertEndpointResolves(spec.to,   'to');
        var arrow = CurlyArrows.createArrow(spec);
        this.curlyArrows.push(arrow);
        return arrow;
    };

    // v2.0.31: endpoint validator. Accepts {kind:'atom', atomId} or
    // {kind:'bond', bondId}; for either kind, the referenced object must
    // already exist on this molecule.
    Molecule.prototype._assertEndpointResolves = function(ref, label) {
        if (!ref || !ref.kind) {
            throw new Error('addCurlyArrow: ' + label + '.kind required');
        }
        if (ref.kind === 'atom') {
            if (!this.getAtom(ref.atomId)) {
                throw new Error('addCurlyArrow: ' + label + ' atom not found: ' + ref.atomId);
            }
        } else if (ref.kind === 'bond') {
            if (!this.getBond(ref.bondId)) {
                throw new Error('addCurlyArrow: ' + label + ' bond not found: ' + ref.bondId);
            }
        } else {
            throw new Error('addCurlyArrow: ' + label + '.kind must be "atom" or "bond"');
        }
    };

    Molecule.prototype.removeCurlyArrow = function(arrowId) {
        this.curlyArrows = this.curlyArrows.filter(function(a) { return a.id !== arrowId; });
    };

    Molecule.prototype.clearCurlyArrows = function() {
        this.curlyArrows = [];
    };

    Molecule.prototype.getCurlyArrow = function(arrowId) {
        for (var i = 0; i < this.curlyArrows.length; i++) {
            if (this.curlyArrows[i].id === arrowId) { return this.curlyArrows[i]; }
        }
        return null;
    };

    Molecule.prototype.getBounds = function() {
        if (this.atoms.length === 0) return { x: 0, y: 0, w: 0, h: 0 };
        var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
        for (var i = 0; i < this.atoms.length; i++) {
            var a = this.atoms[i];
            if (a.x < minX) minX = a.x;
            if (a.y < minY) minY = a.y;
            if (a.x > maxX) maxX = a.x;
            if (a.y > maxY) maxY = a.y;
        }
        // Include reaction arrow endpoints in bounds so zoom-to-fit
        // keeps the arrow visible in the viewport
        if (this.reactionArrow) {
            var arr = this.reactionArrow;
            if (arr.x1 < minX) minX = arr.x1;
            if (arr.x2 < minX) minX = arr.x2;
            if (arr.y1 < minY) minY = arr.y1;
            if (arr.y2 < minY) minY = arr.y2;
            if (arr.x1 > maxX) maxX = arr.x1;
            if (arr.x2 > maxX) maxX = arr.x2;
            if (arr.y1 > maxY) maxY = arr.y1;
            if (arr.y2 > maxY) maxY = arr.y2;
        }
        // Include plus sign positions in bounds
        if (this.reactionPlusSigns) {
            for (var pi = 0; pi < this.reactionPlusSigns.length; pi++) {
                var ps = this.reactionPlusSigns[pi];
                if (ps.x < minX) minX = ps.x;
                if (ps.y < minY) minY = ps.y;
                if (ps.x > maxX) maxX = ps.x;
                if (ps.y > maxY) maxY = ps.y;
            }
        }
        return { x: minX, y: minY, w: maxX - minX, h: maxY - minY };
    };

    // Get connected components (for reaction support)
    // v1.4.1 (bug-fix #5): replaced recursive DFS with an iterative stack so
    // long-chain SMILES (>10k atoms — polymers, peptides) no longer overflow
    // the JS call stack. RDT.splitReactionSides, Layout.layout and Renderer
    // all sit on this hot path; a stack overflow here crashes Auto-map.
    Molecule.prototype.getComponents = function() {
        var visited = {};
        var components = [];
        for (var i = 0; i < this.atoms.length; i++) {
            var startId = this.atoms[i].id;
            if (visited[startId]) { continue; }
            var comp = [];
            var stack = [startId];
            while (stack.length > 0) {
                var id = stack.pop();
                if (visited[id]) { continue; }
                visited[id] = true;
                comp.push(id);
                var neighbors = this.getNeighbors(id);
                for (var k = 0; k < neighbors.length; k++) {
                    if (!visited[neighbors[k]]) { stack.push(neighbors[k]); }
                }
            }
            components.push(comp);
        }
        return components;
    };

    // =====================================================================
    // v2.0.16: reaction-equation helpers
    //
    // These are pure (no DOM, no mutation of `this`) so the bundle and the
    // headless test-suite can exercise them directly. The workbench page
    // controller calls them to render the "+ between fragments" glyphs and
    // the coefficient-collapsed equation in the Editor Output.
    // =====================================================================

    // Hill-system element counts for this molecule, including implicit H
    // (via calcHydrogens). Single home for formula counting in the editor
    // layer; the workbench delegates to this.
    // A position-variation bond's '*' is a placeholder and the substituent
    // takes the place of one hydrogen on the ring, so neither is counted.
    Molecule.prototype.elementCounts = function() {
        var counts = {}, stars = {};
        var mcs = this.multicentreBonds();
        for (var s = 0; s < mcs.length; s++) {
            var st = this.multicentreStar(mcs[s]);
            if (st) stars[st.id] = true;
        }
        for (var i = 0; i < this.atoms.length; i++) {
            var atom = this.atoms[i];
            if (stars[atom.id]) continue;
            counts[atom.symbol] = (counts[atom.symbol] || 0) + 1;
            var h = 0;
            try { h = this.calcHydrogens(atom.id); } catch (e) { h = 0; }
            if (h > 0) { counts.H = (counts.H || 0) + h; }
        }
        if (mcs.length && counts.H) {
            counts.H = Math.max(0, counts.H - mcs.length);
            if (!counts.H) delete counts.H;
        }
        return counts;
    };

    // Counterions, acids and water that salt forms and hydrates carry, as
    // SMILES. They are compared after the same normalisation as a record's
    // molecules (saltKey): no stereo, and a negative O or S given its H, so
    // an acid and its anions (citric acid, citrate) share one entry.
    var SALT_SMILES = [
        '[Li+]', '[Na+]', '[K+]', '[Rb+]', '[Cs+]', '[Ag+]', '[H+]', '[NH4+]', '[OH3+]',
        '[Mg+2]', '[Ca+2]', '[Sr+2]', '[Ba+2]', '[Zn+2]', '[Cu+]', '[Cu+2]', '[Fe+2]', '[Fe+3]',
        '[Al+3]', '[Mn+2]', '[Co+2]', '[Ni+2]', '[Bi+3]',
        '[F-]', '[Cl-]', '[Br-]', '[I-]', 'F', 'Cl', 'Br', 'I', 'O', 'S', '[C-]#N', 'C#N',
        '[O-][N+](=O)[O-]', 'OS(=O)(=O)O', 'OS(=O)O', 'OP(=O)(O)O', 'OCl(=O)(=O)=O',
        'F[B-](F)(F)F', 'F[P-](F)(F)(F)(F)F', 'OC(=O)O', 'NS(=O)(=O)O',
        'OC(=O)C(F)(F)F', 'OS(=O)(=O)C(F)(F)F', 'CS(=O)(=O)O', 'CCS(=O)(=O)O',
        'OS(=O)(=O)CCS(=O)(=O)O', 'Cc1ccc(cc1)S(=O)(=O)O', 'OS(=O)(=O)c1ccccc1',
        'OS(=O)(=O)c1ccc2ccccc2c1', 'OS(=O)(=O)c1cccc2c1cccc2S(=O)(=O)O',
        'CC1(C)C2CCC1(CS(=O)(=O)O)C(=O)C2',
        'CC(=O)O', 'OC=O', 'OC(=O)C(=O)O', 'OC(=O)CC(=O)O', 'OC(=O)C=CC(=O)O', 'OC(=O)CCC(=O)O',
        'OC(=O)CCCCC(=O)O', 'OC(=O)C(O)C(O)C(=O)O', 'OC(=O)CC(O)C(=O)O', 'OC(=O)CC(O)(CC(=O)O)C(=O)O',
        'CC(O)C(=O)O', 'OC(=O)c1ccccc1O', 'OC(=O)c1ccccc1', 'OCC(O)C(O)C(O)C(O)C(=O)O',
        'OC(=O)c1cc2ccccc2c(Cc2c(O)c(C(=O)O)cc3ccccc23)c1O',
        'CNCC(O)C(O)C(O)C(O)CO', 'NC(CO)(CO)CO'
    ];
    var saltSet = null;

    // A molecule's SMILES with no stereo, and each negative O or S given its
    // hydrogen back.
    function saltKey(mol, ids) {
        var sub = mol.subMolecule(ids);
        sub.atoms.forEach(function(a) {
            a.chirality = '';
            a.cipLabel = '';
            if ((a.symbol === 'O' || a.symbol === 'S') && a.charge < 0) { a.charge = 0; a.hydrogens = -1; }
        });
        sub.bonds.forEach(function(b) { b.stereo = 0; b.stereoKind = ''; });
        return global.SmilesWriter.write(sub);
    }

    // The parent compound of a record and the salt parts it carries: each
    // molecule that is a common counterion, acid or water (SALT_SMILES) is a
    // salt part. A record made only of salt parts (sodium chloride, acetic
    // acid, calcium lactate) is returned whole as the parent.
    // Returns { parent: [[atomId...]...], salts: [[atomId...]...] }.
    Molecule.prototype.saltParts = function() {
        var self = this;
        var comps = this.getMolecules();
        if (!global.SmilesParser || !global.SmilesWriter) return { parent: comps, salts: [] };
        if (!saltSet) {
            saltSet = {};
            SALT_SMILES.forEach(function(s) {
                var m = global.SmilesParser.parse(s);
                saltSet[saltKey(m, m.atoms.map(function(a) { return a.id; }))] = true;
            });
        }
        var parent = [], salts = [];
        comps.forEach(function(ids) { (saltSet[saltKey(self, ids)] ? salts : parent).push(ids); });
        if (!parent.length) return { parent: comps, salts: [] };
        return { parent: parent, salts: salts };
    };

    // Hill-notation formula string from an element-count map: carbon first,
    // hydrogen second, then the remaining elements alphabetically. Counts of
    // 1 are written without a trailing digit (H2O, not H2O1).
    Molecule.formulaString = function(counts) {
        counts = counts || {};
        var keys = Object.keys(counts).sort();
        if (counts.C) {
            keys = ['C'].concat(counts.H ? ['H'] : [],
                keys.filter(function(k) { return k !== 'C' && k !== 'H'; }));
        }
        return keys.map(function(k) {
            return k + (counts[k] === 1 ? '' : counts[k]);
        }).join('');
    };

    // The molecules of the drawing: connected components, where a
    // position-variation (multi-centre) bond joins its substituent to the
    // ring atoms it may sit on, so the two stay one molecule.
    Molecule.prototype.getMolecules = function() {
        var comps = this.getComponents();
        var mcs = this.multicentreBonds();
        if (!mcs.length) return comps;
        var of = {}, parent = [];
        comps.forEach(function(c, i) { parent.push(i); c.forEach(function(id) { of[id] = i; }); });
        function find(i) { while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; }
        mcs.forEach(function(b) {
            var root = find(of[b.atom1]);
            b.endpoints.forEach(function(e) {
                if (of[e] === undefined) return;
                var r = find(of[e]);
                if (r !== root) parent[r] = root;
            });
        });
        var groups = {}, order = [];
        comps.forEach(function(c, i) {
            var r = find(i);
            if (!groups[r]) { groups[r] = []; order.push(r); }
            groups[r].push.apply(groups[r], c);
        });
        return order.map(function(r) { return groups[r]; });
    };

    // The roles of a drawn reaction's components, read from where they sit
    // relative to the arrow. One rule for every reader and writer:
    //   agent     its centre lies over the arrow's span and off the shaft
    //             (above or below it), where reagents and catalysts are drawn
    //   reactant  otherwise, before the arrow's midpoint
    //   product   otherwise, after it
    // Each role lists components (arrays of atom ids) in order along the arrow.
    Molecule.prototype.reactionSides = function(arrow) {
        arrow = arrow || this.reactionArrow;
        var out = { reactants: [], agents: [], products: [] };
        if (!arrow) return out;
        var ax = (arrow.x2 || 0) - (arrow.x1 || 0), ay = (arrow.y2 || 0) - (arrow.y1 || 0);
        var len = Math.sqrt(ax * ax + ay * ay) || 1;
        ax /= len; ay /= len;
        var self = this, keyed = { reactants: [], agents: [], products: [] };
        this.getMolecules().forEach(function(ids) {
            var cx = 0, cy = 0, n = 0;
            for (var i = 0; i < ids.length; i++) {
                var a = self.getAtom(ids[i]);
                if (a) { cx += a.x; cy += a.y; n++; }
            }
            if (!n) return;
            cx /= n; cy /= n;
            var along = (cx - (arrow.x1 || 0)) * ax + (cy - (arrow.y1 || 0)) * ay;
            var across = (cx - (arrow.x1 || 0)) * -ay + (cy - (arrow.y1 || 0)) * ax;
            var role = (along > 0 && along < len && Math.abs(across) > BOND_LENGTH * 0.5) ? 'agents'
                : (along < len / 2 ? 'reactants' : 'products');
            keyed[role].push({ ids: ids, along: along });
        });
        ['reactants', 'agents', 'products'].forEach(function(role) {
            keyed[role].sort(function(p, q) { return p.along - q.along; });
            out[role] = keyed[role].map(function(c) { return c.ids; });
        });
        return out;
    };

    // Lay a reaction out as a scheme: reactants, the arrow with any agents
    // drawn above it, then products, all on one centre line, with "+" signs
    // between molecules on the same side. groups holds the atom-id lists of
    // each role in order. opts may set, in bond lengths, fragGap (between
    // molecules), plusWidth (extra room for a "+"), padBefore (last reactant
    // to arrow), padAfter (arrow to first product) and padEmpty (arrow start
    // when there are no reactants), and the arrow's type and conditions.
    Molecule.prototype.packReaction = function(groups, opts) {
        opts = opts || {};
        var self = this;
        function opt(name, dflt) { return BOND_LENGTH * (opts[name] !== undefined ? opts[name] : dflt); }
        var FRAG_GAP = opt('fragGap', 1.5), PLUS_WIDTH = opt('plusWidth', 0.6);
        var PAD_BEFORE = opt('padBefore', 2.7), PAD_AFTER = opt('padAfter', 1.2), PAD_EMPTY = opt('padEmpty', 1.2);
        var AGENT_LIFT = BOND_LENGTH * 0.6;
        function bounds(ids) {
            var b = { minX: Infinity, minY: Infinity, maxX: -Infinity, maxY: -Infinity };
            for (var i = 0; i < ids.length; i++) {
                var a = self.getAtom(ids[i]);
                if (!a) continue;
                if (a.x < b.minX) b.minX = a.x;
                if (a.y < b.minY) b.minY = a.y;
                if (a.x > b.maxX) b.maxX = a.x;
                if (a.y > b.maxY) b.maxY = a.y;
            }
            if (b.minX > b.maxX) { b.minX = b.maxX = b.minY = b.maxY = 0; }
            return b;
        }
        function shift(ids, dx, dy) {
            for (var i = 0; i < ids.length; i++) {
                var a = self.getAtom(ids[i]);
                if (a) { a.x += dx; a.y += dy; }
            }
        }
        var reactants = groups.reactants || [], agents = groups.agents || [], products = groups.products || [];
        var minY = Infinity, maxY = -Infinity;
        reactants.concat(products).forEach(function(ids) {
            var b = bounds(ids);
            if (b.minY < minY) minY = b.minY;
            if (b.maxY > maxY) maxY = b.maxY;
        });
        var centreY = minY <= maxY ? (minY + maxY) / 2 : 0;
        var cursorX = 0, plus = [];
        function placeSide(list) {
            for (var i = 0; i < list.length; i++) {
                var b = bounds(list[i]);
                shift(list[i], cursorX - b.minX, centreY - (b.minY + b.maxY) / 2);
                cursorX += (b.maxX - b.minX) + FRAG_GAP;
                if (i < list.length - 1) {
                    plus.push({ x: cursorX - FRAG_GAP / 2, y: centreY });
                    cursorX += PLUS_WIDTH;
                }
            }
        }
        placeSide(reactants);
        // The arrow is long enough to carry its agents side by side.
        var agentWidth = 0;
        var agentBounds = agents.map(function(ids) { return bounds(ids); });
        agentBounds.forEach(function(b, i) { agentWidth += (b.maxX - b.minX) + (i ? FRAG_GAP : 0); });
        var arrowLen = Math.max(BOND_LENGTH * 3, agentWidth + BOND_LENGTH);
        var x1 = reactants.length ? cursorX - FRAG_GAP + PAD_BEFORE : PAD_EMPTY;
        var x2 = x1 + arrowLen;
        var ax = (x1 + x2) / 2 - agentWidth / 2;
        agents.forEach(function(ids, i) {
            var b = agentBounds[i];
            shift(ids, ax - b.minX, centreY - AGENT_LIFT - b.maxY);
            ax += (b.maxX - b.minX) + FRAG_GAP;
        });
        cursorX = x2 + PAD_AFTER;
        placeSide(products);
        this.reactionArrow = {
            x1: x1, y1: centreY, x2: x2, y2: centreY,
            type: opts.type || 'forward',
            conditions: opts.conditions || ''
        };
        this.reactionPlusSigns = plus;
        return this.reactionArrow;
    };

    // Compute "+" glyph positions between same-side disconnected fragments of
    // a drawn reaction (reactionSides gives the sides; agents get none): each
    // side is ordered along the arrow and a "+" is placed in the horizontal
    // gap between consecutive same-side fragments. Returns [] when there is
    // no arrow or no side has two fragments.
    Molecule.prototype.computeReactionPlusSigns = function(arrow) {
        arrow = arrow || this.reactionArrow;
        if (!arrow || this.atoms.length === 0) { return []; }
        var sides = this.reactionSides(arrow);
        var self = this;
        function frag(ids) {
            var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
            for (var i = 0; i < ids.length; i++) {
                var a = self.getAtom(ids[i]);
                if (!a) { continue; }
                if (a.x < minX) { minX = a.x; }
                if (a.y < minY) { minY = a.y; }
                if (a.x > maxX) { maxX = a.x; }
                if (a.y > maxY) { maxY = a.y; }
            }
            return { minX: minX, maxX: maxX, cy: (minY + maxY) / 2 };
        }
        var plus = [];
        [sides.reactants, sides.products].forEach(function(side) {
            var f = side.map(frag);
            for (var i = 0; i + 1 < f.length; i++) {
                plus.push({ x: (f[i].maxX + f[i + 1].minX) / 2, y: (f[i].cy + f[i + 1].cy) / 2 });
            }
        });
        return plus;
    };

    // Assemble a human-readable, coefficient-collapsed reaction equation from
    // arrays of reactant/product Molecule objects. Identical species (same
    // keyFn(mol)) collapse into one term with a stoichiometric coefficient,
    // e.g. "2 H2 + O2 -> 2 H2O" (rendered with a Unicode arrow). `balanced`
    // compares summed element counts across both sides. keyFn defaults to the
    // molecular formula (so structural isomers merge); callers that can
    // canonicalise (the workbench) pass canonical SMILES for exact grouping.
    Molecule.reactionEquation = function(reactantMols, productMols, keyFn) {
        reactantMols = reactantMols || [];
        productMols = productMols || [];
        keyFn = keyFn || function(m) { return Molecule.formulaString(m.elementCounts()); };
        var ARROW = '→';

        function groupSide(mols, totalCounts) {
            var order = [];
            var byKey = {};
            for (var i = 0; i < mols.length; i++) {
                var m = mols[i];
                var counts = m.elementCounts();
                Object.keys(counts).forEach(function(k) {
                    totalCounts[k] = (totalCounts[k] || 0) + counts[k];
                });
                var key;
                try { key = keyFn(m); } catch (e) { key = ''; }
                if (!key) { key = Molecule.formulaString(counts); }
                if (byKey[key]) {
                    byKey[key].coeff += 1;
                } else {
                    byKey[key] = { coeff: 1, formula: Molecule.formulaString(counts), key: key };
                    order.push(key);
                }
            }
            return order.map(function(k) { return byKey[k]; });
        }

        function sideText(groups) {
            return groups.map(function(g) {
                return g.coeff > 1 ? (g.coeff + ' ' + g.formula) : g.formula;
            }).join(' + ');
        }

        function sideCharge(mols) {
            var total = 0;
            for (var i = 0; i < mols.length; i++) {
                var atoms = mols[i].atoms;
                for (var j = 0; j < atoms.length; j++) { total += (atoms[j].charge || 0); }
            }
            return total;
        }

        var rCounts = {}, pCounts = {};
        var rGroups = groupSide(reactantMols, rCounts);
        var pGroups = groupSide(productMols, pCounts);

        var allKeys = {};
        Object.keys(rCounts).forEach(function(k) { allKeys[k] = true; });
        Object.keys(pCounts).forEach(function(k) { allKeys[k] = true; });
        var elementsBalanced = Object.keys(allKeys).every(function(k) {
            return (rCounts[k] || 0) === (pCounts[k] || 0);
        });
        // A complete chemical balance conserves both mass (element counts) AND
        // formal charge, so a redox half-reaction (e.g. [Fe+2] -> [Fe+3]) reads
        // as unbalanced rather than mass-balanced-only "Balanced". Scope note:
        // this intentionally checks mass + charge only, not radical/spin count
        // (homolysis like Cl2 -> 2 Cl* is not flagged) — the SMILES parser does
        // not auto-perceive radicals, so that conservation law is unmodelled.
        var rCharge = sideCharge(reactantMols), pCharge = sideCharge(productMols);
        var chargeBalanced = rCharge === pCharge;
        var balanced = elementsBalanced && chargeBalanced;

        var rText = sideText(rGroups);
        var pText = sideText(pGroups);
        return {
            reactants: rGroups,
            products: pGroups,
            reactantText: rText,
            productText: pText,
            equation: (rText || '?') + ' ' + ARROW + ' ' + (pText || '?'),
            balanced: balanced,
            elementsBalanced: elementsBalanced,
            chargeBalanced: chargeBalanced,
            netCharge: { reactants: rCharge, products: pCharge }
        };
    };

    /** Number of independent cycles, including rings beyond the drawing size limit. */
    Molecule.prototype.ringCount = function() {
        return this.bonds.length - this.atoms.length + this.getComponents().length;
    };

    /** Element or labelled placeholder used to compare reaction participants. */
    Molecule.atomIdentity = function(atom) {
        if (atom.rgroup) return 'R#' + atom.rgroup;
        if (atom.alias) return atom.symbol + ':' + atom.alias;
        return atom.symbol;
    };

    // Enumerate simple cycles for depiction, including dependent perimeters.
    Molecule.prototype.findRings = function(maxSize) {
        maxSize = maxSize || 8;
        var rings = [];
        var seenKeys = {};
        var self = this;

        // DFS-based ring detection: for each atom, do a depth-limited DFS
        // looking for paths that return to the start atom.
        var visitCount = 0;
        var MAX_VISITS = 50000;

        for (var i = 0; i < this.atoms.length; i++) {
            var startId = this.atoms[i].id;
            // DFS stack: [currentAtomId, path, visitedSet]
            var stack = [[startId, [startId], {}]];
            stack[0][2][startId] = true;

            while (stack.length > 0) {
                if (++visitCount > MAX_VISITS) break;
                var frame = stack.pop();
                var current = frame[0];
                var path = frame[1];
                var visited = frame[2];

                if (path.length > maxSize + 1) continue;

                var neighbors = self.getNeighbors(current);
                for (var j = 0; j < neighbors.length; j++) {
                    var n = neighbors[j];

                    // Ring closure: reached start atom via 3+ atoms
                    if (n === startId && path.length >= 3) {
                        var ring = path.slice();
                        // Normalise: start from smallest id, consistent winding
                        var minIdx = 0;
                        for (var k = 1; k < ring.length; k++) {
                            if (ring[k] < ring[minIdx]) minIdx = k;
                        }
                        var norm = ring.slice(minIdx).concat(ring.slice(0, minIdx));
                        // Also check reverse direction
                        var rev = [norm[0]].concat(norm.slice(1).reverse());
                        var key1 = norm.join(',');
                        var key2 = rev.join(',');
                        var key = key1 < key2 ? key1 : key2;
                        if (!seenKeys[key]) {
                            seenKeys[key] = true;
                            rings.push({ atoms: norm, key: key, size: ring.length });
                        }
                        continue;
                    }

                    // Don't revisit atoms already in this path (except startId handled above)
                    if (visited[n]) continue;
                    if (path.length >= maxSize) continue;

                    // Extend path
                    var newVisited = {};
                    for (var vk in visited) newVisited[vk] = true;
                    newVisited[n] = true;
                    stack.push([n, path.concat(n), newVisited]);
                }
            }
        }
        return rings;
    };

    // --- Ring templates ---

    var BOND_LENGTH = 30; // default bond length in pixels

    Molecule.prototype.addRing = function(size, cx, cy, fuseAtomId) {
        var angle = 2 * Math.PI / size;
        var radius = BOND_LENGTH / (2 * Math.sin(Math.PI / size));
        var atoms = [];
        var startAngle = -Math.PI / 2; // start at top

        if (fuseAtomId) {
            // Fuse ring onto existing atom
            var fuseAtom = this._atomMap[fuseAtomId];
            if (!fuseAtom) return;
            cx = fuseAtom.x;
            cy = fuseAtom.y - radius;
            atoms.push(fuseAtomId);
            startAngle = Math.PI / 2 - angle; // start from fused atom position
        }

        for (var i = (fuseAtomId ? 1 : 0); i < size; i++) {
            var a = startAngle + i * angle;
            var x = cx + radius * Math.cos(a);
            var y = cy + radius * Math.sin(a);
            var atom = this.addAtom('C', x, y);
            atoms.push(atom.id);
        }

        // Add bonds in ring
        for (var i = 0; i < atoms.length; i++) {
            var next = (i + 1) % atoms.length;
            this.addBond(atoms[i], atoms[next], BOND_SINGLE);
        }

        return atoms;
    };

    // --- Serialisation helpers ---

    Molecule.prototype.toJSON = function() {
        return {
            name: this.name,
            // FIX: include MOL header program/comment so undo/redo doesn't
            // strip header metadata after a MOL load.
            program: this.program || '',
            comment: this.comment || '',
            atoms: this.atoms.map(function(a) {
                // FIX: persist `aromatic` so undo/redo doesn't drop SMILES-derived
                // aromatic flags (which the renderer uses for the inner-circle style).
                // FIX: also persist `chirality` (otherwise stereo `@` / `@@` is silently
                // dropped on undo/redo), `mapHighlighted` + `bgColor` (so AAM
                // cross-highlight pins survive undo/redo), and `cipLabel` (so
                // R/S labels stick after undo).
                // FIX: also persist `radical` so undo/redo preserves radical
                // multiplicity. Radicals are read from MOL `M  RAD` / V3000 `RAD=`
                // and would otherwise be silently dropped on the first history op.
                var out = { id: a.id, symbol: a.symbol, x: a.x, y: a.y, charge: a.charge,
                         isotope: a.isotope, mapNumber: a.mapNumber, hydrogens: a.hydrogens,
                         aromatic: !!a.aromatic,
                         chirality: a.chirality || '',
                         cipLabel: a.cipLabel || '',
                         radical: a.radical || 0,
                         mapHighlighted: !!a.mapHighlighted,
                         bgColor: a.bgColor || null };
                // R-group and attachment-point fields only when set, so the
                // snapshot of an ordinary molecule is unchanged.
                if (a.rgroup) out.rgroup = a.rgroup;
                if (a.attachPoint) out.attachPoint = a.attachPoint;
                if (a.rgroupMember) out.rgroupMember = a.rgroupMember;
                if (a.alias) out.alias = a.alias;
                return out;
            }),
            bonds: this.bonds.map(function(b) {
                // FIX: persist `bgColor` (SMARTS / map highlight halo) and
                // `cipLabel` (E/Z) so undo/redo doesn't strip them.
                var out = { id: b.id, atom1: b.atom1, atom2: b.atom2, type: b.type,
                         stereo: b.stereo, stereoKind: b.stereoKind || '',
                         cipLabel: b.cipLabel || '',
                         bgColor: b.bgColor || null };
                if (b.endpoints && b.endpoints.length) {
                    out.endpoints = b.endpoints.slice();
                    out.attach = b.attach || 'ANY';
                }
                if (b.depictStereoDrawn && b.depictStereo) {
                    out.depictStereo = b.depictStereo;
                    out.depictStereoFromAtom = b.depictStereoFromAtom;
                    out.depictStereoDrawn = true;
                }
                return out;
            }),
            reactionArrow: this.reactionArrow,
            rxnNamedAgents: copyNamedAgents(this.rxnNamedAgents),
            // FIX: include plus signs so undo/redo round-trips reactions correctly
            reactionPlusSigns: this.reactionPlusSigns
                ? this.reactionPlusSigns.map(function(p) { return { x: p.x, y: p.y }; })
                : null,
            notes: (this.notes || []).map(function(n) { return { id: n.id, x: n.x, y: n.y, text: n.text }; }),
            nameLocked: !!this.nameLocked,
            rgroupLogic: JSON.parse(JSON.stringify(this.rgroupLogic || {}))
        };
    };

    // --- Utility ---

    function pointToSegmentDist(px, py, x1, y1, x2, y2) {
        var dx = x2 - x1, dy = y2 - y1;
        var lenSq = dx * dx + dy * dy;
        if (lenSq === 0) return Math.sqrt((px - x1) * (px - x1) + (py - y1) * (py - y1));
        var t = Math.max(0, Math.min(1, ((px - x1) * dx + (py - y1) * dy) / lenSq));
        var projX = x1 + t * dx, projY = y1 + t * dy;
        return Math.sqrt((px - projX) * (px - projX) + (py - projY) * (py - projY));
    }

    // --- Exports ---

    Molecule.Atom = Atom;
    Molecule.Bond = Bond;
    Molecule.ELEMENTS = ELEMENTS;
    Molecule.attachPointValence = attachPointValence;
    Molecule.MAX_RGROUP = 32;
    // Generic atoms a molfile may hold: any atom (A), any heteroatom (Q), any
    // halogen (X), any metal (M), and each of them with hydrogen allowed.
    // SMILES writes them as '*' with these CXSMILES labels ('A' is a bare
    // '*'); a bare label such as X stays a plain label.
    Molecule.QUERY_SYMBOLS = { A: '', AH: 'AH_p', Q: 'Q_e', QH: 'QH_p', X: 'X_p', XH: 'XH_p', M: 'M_p', MH: 'MH_p' };
    Molecule.QUERY_LABELS = { AH_p: 'AH', Q_e: 'Q', QH_p: 'QH', X_p: 'X', XH_p: 'XH', M_p: 'M', MH_p: 'MH' };
    // The label an atom is drawn with: 'R1' for an R-group atom, the alias
    // of a labelled '*' atom, the symbol otherwise.
    // The colours and text the editor canvas and image export draw with: one
    // table for both, so a drawing and its image match. Give any subset as
    // overrides to Renderer.setStyle, MolEditor.setStyle (or the editor's
    // `style` parameter), ImageExport's `style` option or the CLI's --style.
    //   atoms      element -> label colour, e.g. { O: '#c00000', N: '#0000c0' }
    //   bond       bond and plain-label colour ('' = the page text colour on
    //              screen, #333333 in images)
    //   cleaved, formed, order, stereo   bond changes from atom mapping
    //   reactionCentre, mappedAtom       rings and halos for mapped atoms
    //   pairs, pairNeutral               halos of mapped molecule pairs
    //   fontFamily; fontSize, mapFontSize, noteFontSize, titleFontSize in px
    //   (0 keeps each view's own size)
    Molecule.DRAW_STYLE = {
        atoms: {},
        bond: '',
        selection: '#0d9488',
        highlight: '#99f6e4',
        searchMatch: '#0d9488',
        mapNumber: '#0d9488',
        cip: '#888888',
        rgroup: '#7c3aed',
        plus: '#555555',
        mappedAtom: '#a5f3fc',
        cleaved: '#dc2626',
        formed: '#16a34a',
        order: '#d97706',
        stereo: '#7c3aed',
        reactionCentre: '#d97706',
        pairs: ['#a5d8d2', '#c7e8b9', '#fbd5a5', '#d8c5e7', '#a8d8e8',
                '#fbc4c1', '#e8d8a5', '#c5e2c7', '#e5b8d8', '#b8c5e5'],
        pairNeutral: '#cccccc',
        fontFamily: '-apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif',
        fontSize: 0,
        mapFontSize: 0,
        noteFontSize: 0,
        titleFontSize: 0
    };

    // A colour safe to put in an SVG attribute: #hex, a colour name, rgb(),
    // hsl() or currentColor; anything else is refused.
    function safeColor(v) {
        var s = (v === null || v === undefined) ? '' : String(v).trim();
        if (/^(#[0-9a-fA-F]{3,8}|[a-zA-Z]+|(rgb|rgba|hsl|hsla)\(\s*[-+0-9.,%\s]+\))$/.test(s)) return s;
        return '';
    }
    Molecule.safeColor = safeColor;

    // The drawing style: DRAW_STYLE with the given overrides on top. Unknown
    // keys, unsafe colours and sizes outside 1-200 px are ignored.
    Molecule.drawStyle = function(overrides) {
        var base = Molecule.DRAW_STYLE, out = {}, k;
        var own = function(o, key) { return Object.prototype.hasOwnProperty.call(o, key); };
        for (k in base) if (base.hasOwnProperty(k)) out[k] = base[k];
        out.atoms = {};
        for (k in base.atoms) if (base.atoms.hasOwnProperty(k)) out.atoms[k] = base.atoms[k];
        out.pairs = base.pairs.slice();
        if (!overrides || typeof overrides !== 'object') return out;
        for (k in overrides) {
            if (!own(overrides, k) || !own(base, k)) continue;
            var v = overrides[k];
            if (k === 'atoms') {
                if (v && typeof v === 'object') {
                    for (var el in v) if (own(v, el) && safeColor(v[el])) out.atoms[el] = safeColor(v[el]);
                }
            } else if (k === 'pairs') {
                var list = Array.isArray(v) ? v.filter(safeColor).map(safeColor) : [];
                if (list.length) out.pairs = list;
            } else if (k === 'fontFamily') {
                var f = String(v || '').replace(/[<>&"]/g, '').trim();
                if (f) out.fontFamily = f;
            } else if (typeof base[k] === 'number') {
                var n = +v;
                if (n > 0 && n <= 200) out[k] = n;
            } else if (k === 'bond' && (v === '' || v === null)) {
                out.bond = '';
            } else if (safeColor(v)) {
                out[k] = safeColor(v);
            }
        }
        return out;
    };

    Molecule.displaySymbol = function(atom) {
        if (atom && atom.symbol === 'R#') return atom.rgroup > 0 ? 'R' + atom.rgroup : 'R#';
        if (atom && atom.alias && atom.symbol === '*') return atom.alias;
        return atom ? atom.symbol : '';
    };
    // Side an atom's H label is drawn on: away from the mean direction of
    // its bonds, snapped to 'right', 'down', 'up' or 'left'. The editor,
    // image export and the layout's label-overlap count all use this rule.
    Molecule.hydrogenLabelSide = function(mol, atom) {
        var neighbors = mol.getNeighbors(atom.id);
        if (neighbors.length === 0) return 'right';
        var sumX = 0, sumY = 0;
        for (var i = 0; i < neighbors.length; i++) {
            var n = mol.getAtom(neighbors[i]);
            if (!n) continue;
            var dx = n.x - atom.x, dy = n.y - atom.y;
            var len = Math.sqrt(dx * dx + dy * dy);
            if (len > 0) { sumX += dx / len; sumY += dy / len; }
        }
        var angle = Math.atan2(-sumY, -sumX);
        if (angle > -Math.PI / 4 && angle <= Math.PI / 4) return 'right';
        if (angle > Math.PI / 4 && angle <= 3 * Math.PI / 4) return 'down';
        if (angle > -3 * Math.PI / 4 && angle <= -Math.PI / 4) return 'up';
        return 'left';
    };

    /**
     * Direction (radians, screen axes: y down) for an atom's map number.
     * Below the atom (pi/2) unless its H label, a bond, or a charge or
     * isotope mark is within 50 degrees of that; then the free direction
     * furthest from all of them, preferring below, then the lower sides.
     * hLabelDir is 'left' | 'right' | 'up' | 'down' | null.
     */
    Molecule.mapNumberAngle = function(mol, atom, hLabelDir) {
        var taken = [];
        var bonds = mol.getBondsOfAtom(atom.id);
        for (var i = 0; i < bonds.length; i++) {
            var n = mol.getAtom(bonds[i].otherAtom(atom.id));
            if (n && (n.x !== atom.x || n.y !== atom.y)) taken.push(Math.atan2(n.y - atom.y, n.x - atom.x));
        }
        var H_ANGLE = { right: 0, down: Math.PI / 2, left: Math.PI, up: -Math.PI / 2 };
        if (hLabelDir && H_ANGLE[hLabelDir] !== undefined) taken.push(H_ANGLE[hLabelDir]);
        if (atom.charge) taken.push(-Math.PI / 6);                // charge: upper right
        if (atom.isotope > 0) taken.push(-5 * Math.PI / 6);       // isotope: upper left
        function clearance(angle) {
            var best = Math.PI;
            for (var t = 0; t < taken.length; t++) {
                var d = Math.abs(angle - taken[t]) % (2 * Math.PI);
                if (d > Math.PI) d = 2 * Math.PI - d;
                if (d < best) best = d;
            }
            return best;
        }
        var down = Math.PI / 2;
        if (clearance(down) >= 50 * Math.PI / 180) return down;
        var candidates = [down, Math.PI / 4, 3 * Math.PI / 4, 0, Math.PI,
                          -Math.PI / 4, -3 * Math.PI / 4, -Math.PI / 2];
        var pick = down, pickClear = -1;
        for (var c = 0; c < candidates.length; c++) {
            var cl = clearance(candidates[c]);
            if (cl > pickClear + 1e-9) { pick = candidates[c]; pickClear = cl; }
        }
        return pick;
    };
    Molecule.STANDARD_VALENCES = STANDARD_VALENCES;
    Molecule.getDefaultValence = getDefaultValence;
    Molecule.ATOMIC_NUMBERS = ATOMIC_NUMBERS;
    Molecule.perceiveAromaticity = perceiveAromaticity;
    Molecule.BOND_SINGLE = BOND_SINGLE;
    Molecule.BOND_DOUBLE = BOND_DOUBLE;
    Molecule.BOND_TRIPLE = BOND_TRIPLE;
    Molecule.STEREO_NONE = STEREO_NONE;
    Molecule.STEREO_WEDGE = STEREO_WEDGE;
    Molecule.STEREO_DASH = STEREO_DASH;
    Molecule.BOND_LENGTH = BOND_LENGTH;

    // =====================================================================
    // Stereochemistry in a 2D drawing
    // =====================================================================
    //
    // A drawing (and a molfile) carries stereo as wedges at tetrahedral
    // centres and as 2D geometry at double bonds. The editor's own model is
    // the SMILES one: atom.chirality in the getNeighbors() frame with the
    // implicit H (or lone pair) last, and / \ marks on single bonds. These
    // helpers translate one into the other. The molfile reader and writer,
    // the layout's wedges and the wedge tool all use them, so all four agree.

    // Signed volume of a drawn centre: the neighbours as unit vectors in the
    // plane (y flipped to point up, as in a molfile) lifted by z, +1 for a
    // wedge towards the viewer and -1 for a hash. zOf(neighbourId) gives z;
    // by default it reads the atom's own wedges (stereoKind 'wedge' with the
    // narrow end, atom1, at this atom). 0 when the atom cannot be a drawn
    // centre or the drawing does not fix a configuration.
    Molecule.wedgeVolume = function(mol, atom, zOf) {
        var nbrs = mol.getNeighbors(atom.id);
        var h = mol.calcHydrogens(atom.id);
        if (nbrs.length < 3 || nbrs.length > 4 || nbrs.length + h > 4 || h > 1) return 0;
        var p = [];
        for (var i = 0; i < nbrs.length; i++) {
            var n = mol.getAtom(nbrs[i]);
            var dx = n.x - atom.x, dy = atom.y - n.y;
            var len = Math.sqrt(dx * dx + dy * dy);
            if (len < 1e-6) return 0;
            var z = 0;
            z = zOf ? (zOf(nbrs[i]) || 0) : Molecule.drawnWedgeZ(mol.getBondBetween(atom.id, nbrs[i]), atom.id);
            p.push([dx / len, dy / len, z]);
        }
        if (p.length === 3) {
            // The implicit H (or lone pair) points away from the other three.
            p.push([-(p[0][0] + p[1][0] + p[2][0]), -(p[0][1] + p[1][1] + p[2][1]),
                    -(p[0][2] + p[1][2] + p[2][2])]);
        }
        var a = [p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]];
        var b = [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]];
        var c = [p[3][0] - p[0][0], p[3][1] - p[0][1], p[3][2] - p[0][2]];
        return a[0] * (b[1] * c[2] - b[2] * c[1]) -
               a[1] * (b[0] * c[2] - b[2] * c[0]) +
               a[2] * (b[0] * c[1] - b[1] * c[0]);
    };

    // +1 / -1 when the bond is a wedge / hash drawn (by hand or in a file)
    // with its narrow end at atomId, else 0. A wedge drawn on a bond that also
    // carries a / \ mark for a double bond is held in depictStereo, flagged
    // depictStereoDrawn, so the mark is kept.
    Molecule.drawnWedgeZ = function(bond, atomId) {
        if (!bond || bond.type !== BOND_SINGLE) return 0;
        var stereo = 0;
        if (bond.stereoKind === 'wedge' && bond.atom1 === atomId) stereo = bond.stereo;
        else if (bond.depictStereoDrawn && bond.depictStereoFromAtom === atomId) stereo = bond.depictStereo;
        return stereo === STEREO_WEDGE ? 1 : (stereo === STEREO_DASH ? -1 : 0);
    };

    // @ or @@ for a drawn centre ('' when the drawing does not fix one).
    // Seen from the first neighbour, the rest run anticlockwise for '@'.
    Molecule.wedgeChirality = function(mol, atom, zOf) {
        var volume = Molecule.wedgeVolume(mol, atom, zOf);
        if (Math.abs(volume) < 1e-3) return '';
        return volume < 0 ? '@' : '@@';
    };

    // Constitutional atom classes (colour refinement), used to tell whether
    // the two substituents on one end of a double bond differ.
    Molecule.constitutionalClasses = function(mol) {
        var cls = {}, k;
        var atoms = mol.atoms;
        var keys = atoms.map(function(a) {
            return [a.symbol, a.charge || 0, a.isotope || 0, a.radical || 0,
                    mol.degree(a.id), mol.calcHydrogens(a.id)].join(',');
        });
        function compress(list) {
            var sorted = list.slice().sort();
            var rank = {}, n = 0;
            for (k = 0; k < sorted.length; k++) if (!(sorted[k] in rank)) rank[sorted[k]] = n++;
            for (k = 0; k < atoms.length; k++) cls[atoms[k].id] = rank[list[k]];
            return n;
        }
        var count = compress(keys);
        for (var round = 0; round < atoms.length; round++) {
            var next = atoms.map(function(a) {
                var around = mol.getBondsOfAtom(a.id).map(function(b) {
                    return b.type + ':' + cls[b.otherAtom(a.id)];
                }).sort();
                return cls[a.id] + '|' + around.join(';');
            });
            var nextCount = compress(next);
            if (nextCount === count) break;
            count = nextCount;
        }
        return cls;
    };

    // True when the bond lies in a ring of fewer than maxSize atoms.
    Molecule.inRingSmallerThan = function(mol, bond, maxSize) {
        var target = bond.atom2;
        var depth = {};
        depth[bond.atom1] = 0;
        var queue = [bond.atom1];
        while (queue.length) {
            var id = queue.shift();
            if (depth[id] >= maxSize - 2) continue;
            var bonds = mol.getBondsOfAtom(id);
            for (var i = 0; i < bonds.length; i++) {
                if (bonds[i] === bond) continue;
                var next = bonds[i].otherAtom(id);
                if (next === target) return true;
                if (!(next in depth)) { depth[next] = depth[id] + 1; queue.push(next); }
            }
        }
        return false;
    };

    // How a double bond is drawn, as a molfile reader sees it.
    //   { stereo: true, ends: [a1, a2], subs: [[sub...], [sub...]] } when the
    //     2D geometry fixes cis/trans; each sub is { id, bond, side, heavy }
    //     and side (+1 or -1) says which side of the bond axis it is drawn.
    //   { stereo: false } when the bond cannot be cis/trans: in a ring of
    //     fewer than 8 atoms, a cumulene, two identical substituents on one
    //     end, or marked unspecified (crossed, or a wavy substituent).
    //   { stereo: false, straight: true } when it could be, but is drawn
    //     with a substituent on the bond axis, so the drawing fixes nothing.
    // ctx carries the atom classes between calls; unspecified maps bond ids
    // drawn crossed or wavy.
    Molecule.drawnDoubleBond = function(mol, db, ctx) {
        ctx = ctx || {};
        var unspecified = ctx.unspecified || {};
        var none = { stereo: false };
        if (db.type !== BOND_DOUBLE || unspecified[db.id]) return none;
        var ends = [db.atom1, db.atom2];
        var d1 = mol.getAtom(db.atom1), d2 = mol.getAtom(db.atom2);
        var ax = d2.x - d1.x, ay = d2.y - d1.y;
        var subs = [[], []];
        var j, k;
        for (j = 0; j < 2; j++) {
            var d = ends[j];
            var dAtom = mol.getAtom(d);
            var bonds = mol.getBondsOfAtom(d);
            var h = mol.calcHydrogens(d);
            for (k = 0; k < bonds.length; k++) {
                var sb = bonds[k];
                if (sb === db) continue;
                if (sb.type !== BOND_SINGLE) return none;      // cumulene, conjugated triple
                if (unspecified[sb.id]) return none;           // wavy
                var x = mol.getAtom(sb.otherAtom(d));
                var cross = ax * (x.y - dAtom.y) - ay * (x.x - dAtom.x);
                var norm = Math.sqrt(ax * ax + ay * ay) *
                    Math.sqrt((x.x - dAtom.x) * (x.x - dAtom.x) + (x.y - dAtom.y) * (x.y - dAtom.y));
                var side = (norm > 0 && Math.abs(cross) / norm > 0.09) ? (cross > 0 ? 1 : -1) : 0;
                subs[j].push({ id: x.id, bond: sb, side: side, heavy: x.symbol !== 'H' });
            }
            if (subs[j].length === 0 || subs[j].length + h > 2) return none;
            if (subs[j].length === 1 && h === 0 && dAtom.symbol !== 'N') return none;
            if (subs[j].length === 2) {
                if (!ctx.cls) ctx.cls = Molecule.constitutionalClasses(mol);
                if (ctx.cls[subs[j][0].id] === ctx.cls[subs[j][1].id]) return none;
            }
        }
        if (Molecule.inRingSmallerThan(mol, db, 8)) return none;
        for (j = 0; j < 2; j++) {
            var s = subs[j];
            if (s.length === 2) {
                // The two substituents sit on opposite sides of the axis.
                if (!s[0].side && s[1].side) s[0].side = -s[1].side;
                if (!s[1].side && s[0].side) s[1].side = -s[0].side;
                if (s[0].side === s[1].side) return { stereo: false, straight: true };
            }
            if (!s[0].side) return { stereo: false, straight: true };
        }
        return { stereo: true, bond: db, ends: ends, subs: subs };
    };

    // What the / \ marks say about two substituents of a double bond, one on
    // each end: 'cis', 'trans', or '' when an end carries no mark. A mark is
    // read from the double-bond atom out to its substituent; two substituents
    // whose marks match in that sense are cis (F/C=C\F).
    Molecule.markedRelation = function(mol, db, sub1, sub2) {
        function outward(end, sub) {
            var bonds = mol.getBondsOfAtom(end);
            for (var i = 0; i < bonds.length; i++) {
                var b = bonds[i];
                if (b === db || b.stereoKind !== 'directional' ||
                    (b.stereo !== 1 && b.stereo !== 6)) continue;
                var up = (b.stereo === 1) === (b.atom1 === end);    // '/' read outwards
                return b.otherAtom(end) === sub ? up : !up;
            }
            return null;
        }
        var m1 = outward(db.atom1, sub1), m2 = outward(db.atom2, sub2);
        if (m1 === null || m2 === null) return '';
        return m1 === m2 ? 'cis' : 'trans';
    };

    /** Visit interior intersections once, in either drawing or screen coordinates. */
    function eachStrokeCrossing(strokes, visit) {
        function intersect(a, b) {
            var p = a.bond, q = b.bond;
            if (p.atom1 === q.atom1 || p.atom1 === q.atom2 || p.atom2 === q.atom1 || p.atom2 === q.atom2) return;
            var sin = a.nx * b.ny - a.ny * b.nx;
            if (Math.abs(sin) < 1e-8) return;
            var dx = b.x - a.x, dy = b.y - a.y;
            var ta = (dx * b.ny - dy * b.nx) / sin;
            var tb = (dx * a.ny - dy * a.nx) / sin;
            var roomA = Math.min(ta, a.len - ta), roomB = Math.min(tb, b.len - tb);
            if (roomA <= 1e-6 || roomB <= 1e-6) return;

            visit(a, b, ta, tb, roomA, roomB, Math.abs(sin));
        }

        // Midpoints of crossing strokes are at most one bond length apart. Bin them
        // locally so moving an atom does not require an all-pairs scan.
        var size = 1, cells = Object.create(null);
        for (var i = 0; i < strokes.length; i++) size = Math.max(size, strokes[i].len);
        strokes.forEach(function(s) {
            var x = Math.floor((s.x + s.nx * s.len / 2) / size);
            var y = Math.floor((s.y + s.ny * s.len / 2) / size);
            for (var col = -1; col <= 1; col++) {
                for (var row = -1; row <= 1; row++) {
                    var nearby = cells[(x + col) + ',' + (y + row)];
                    if (nearby) for (var j = 0; j < nearby.length; j++) intersect(nearby[j], s);
                }
            }
            var key = x + ',' + y;
            (cells[key] || (cells[key] = [])).push(s);
        });
    }

    /** Crossed bonds are poor candidates for an automatic stereo wedge. */
    Molecule.crossedBonds = function(mol) {
        var strokes = [], crossed = new Set();
        mol.bonds.forEach(function(bond) {
            var a = mol.getAtom(bond.atom1), b = mol.getAtom(bond.atom2);
            var dx = b.x - a.x, dy = b.y - a.y, len = Math.hypot(dx, dy);
            if (len > 0) strokes.push({ bond: bond, x: a.x, y: a.y, nx: dx / len, ny: dy / len, len: len });
        });
        eachStrokeCrossing(strokes, function(a, b) {
            crossed.add(a.bond);
            crossed.add(b.bond);
        });
        return crossed;
    };

    /** Project the label onto the hashed bond, including space for the round caps. */
    Molecule.hashLabelInset = function(nx, ny, wideTrim, fontSize, inkLength) {
        if (!wideTrim) return 0;
        var halfHeight = fontSize / 2 + 2;
        var inset = Math.max(0, Math.abs(nx) * wideTrim + Math.abs(ny) * halfHeight + 1 - wideTrim);
        return inkLength - inset < 0.5 ? 0 : inset;
    };

    /** Interrupt only a plain single stroke, leaving both hit targets continuous. */
    Molecule.gapCrossingBonds = function(strokes, setDashes) {
        eachStrokeCrossing(strokes, function(a, b, ta, tb, roomA, roomB, sin) {
            if (a.line == null && b.line == null) return;
            var cutA = b.line == null || (a.line != null && roomA >= roomB);
            var under = cutA ? a : b, over = cutA ? b : a;
            var centre = cutA ? ta : tb;
            var radius = over.width / 2;
            if (over.wedge) radius += over.wedge * (cutA ? tb : ta) / over.len;
            // Leave clear paper on either side even when the export is scaled down.
            var margin = Math.max(1.5, Math.min(a.len, b.len) * 0.065);
            var half = under.width / 2 + (radius + margin) / Math.max(0.5, sin);
            half = Math.min(half, under.len / 4, (cutA ? roomA : roomB) - 1);
            if (half <= under.width / 2) return;
            if (!under.gaps) under.gaps = [];
            under.gaps.push([centre - half, centre + half]);
        });

        strokes.forEach(function(s) {
            if (!s.gaps) return;
            var dash = [], end = 0;
            s.gaps.sort(function(a, b) { return a[0] - b[0]; });
            s.gaps.forEach(function(gap) {
                if (gap[0] > end) dash.push(gap[0] - end, gap[1] - gap[0]);
                else dash[dash.length - 1] += Math.max(0, gap[1] - end);
                end = Math.max(end, gap[1]);
            });
            dash.push(s.len - end);
            setDashes(s, dash.map(function(n) { return Math.round(n * 100) / 100; }).join(' '));
        });
    };

    global.Molecule = Molecule;

})(typeof window !== 'undefined' ? window : this);
