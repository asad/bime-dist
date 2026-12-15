/**
 * Renderer.js — SVG renderer for molecular structures
 * * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * All rights reserved. Licensed under the Apache License, Version 2.0 — see LICENSE.txt
 * If you use BIME, please cite: S. A. Rahman, BIME: BioInception Molecular Editor (2026)
 *
 * Renders a Molecule graph as SVG elements: atom labels, bonds, reaction arrows,
 * atom-atom mapping numbers, selection highlights, and hover effects.
 */
(function(global) {
    'use strict';

    var ELEMENTS = Molecule.ELEMENTS;
    var BOND_LENGTH = Molecule.BOND_LENGTH;

    // Rendering constants
    var FONT_SIZE = 13;
    var FONT_FAMILY = '-apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif';
    var FONT_MONO = 'SFMono-Regular, Consolas, "Liberation Mono", Menlo, monospace';
    var LABEL_PAD = 4;
    var DOUBLE_BOND_GAP = 3;
    var TRIPLE_BOND_GAP = 4;
    var WEDGE_WIDTH = 5;
    var SELECT_COLOR = '#0d9488';
    var HIGHLIGHT_COLOR = '#99f6e4';
    var MAP_FONT_SIZE = 12;
    var MAP_COLOR = '#0d9488';
    var HYDROGEN_FONT_SIZE = 10;
    var ARROW_HEAD_SIZE = 12;
    var ARROW_STROKE_WIDTH = 2.2;
    var PLUS_FONT_SIZE = 18;
    var PLUS_COLOR = '#555';
    var CIP_FONT_SIZE = 9;
    var CIP_COLOR = '#888';
    var R_GROUP_COLOR = '#7c3aed';
    var NOTE_FONT_SIZE = 12;

    // v2.4.10: TRUE DARK drawing canvas. The editor inks its bonds, default
    // labels and arrows with `currentColor` so the dark-canvas CSS re-themes the
    // whole depiction with a single `color` swap — no re-render. Near-black atom
    // labels (Carbon / Hydrogen / the secondary grey) route through currentColor
    // too; saturated CPK heteroatom colours keep their hue (they read on dark).
    var _NEAR_BLACK = { '#333333': 1, '#666666': 1, '#333': 1, '#666': 1, '#000': 1, '#000000': 1 };
    // A text size or font from a style, or this renderer's own default.
    function styleSize(st, key) {
        var v = st ? +st[key] : 0;
        if (v > 0 && v <= 200) return v;
        if (key === 'mapFontSize') return MAP_FONT_SIZE;
        if (key === 'noteFontSize') return NOTE_FONT_SIZE;
        if (key === 'titleFontSize') return MOL_NAME_FONT_SIZE;
        return FONT_SIZE;
    }
    function styleFont(st) { return (st && st.fontFamily) || FONT_FAMILY; }

    /** Shrink ink with short bonds, but keep labels readable and hit areas full size. */
    function detailScale(renderer) {
        return Math.max(0.72, Math.min(1, renderer.scale));
    }

    function _rLabelColor(c) {
        return (typeof c === 'string' && _NEAR_BLACK[c.toLowerCase()]) ? 'currentColor' : c;
    }

    // v1.4.0: default palette for mol-mol component pair highlighting.
    // Pair 1 reuses the BIME teal brand colour; remaining seven cycle through
    // colour-blind-friendly hues. Rotates if a reaction has more pairs.
    var PAIR_PALETTE = [
        '#0d9488', // teal (BIME brand)
        '#a855f7', // purple
        '#f97316', // orange
        '#06b6d4', // cyan
        '#84cc16', // lime
        '#ec4899', // pink
        '#eab308', // yellow
        '#3b82f6'  // blue
    ];

    // v1.4.0: RDT-style per-atom soft halo palette. Ten distinct pale
    // tints suitable as background halos behind atom symbols (CPK colours
    // remain intact, halo is purely additive). Cycled by paletteIndex when
    // a reaction has more component pairs than the palette length.
    var COMPONENT_PAIR_PALETTE = [
        '#a5d8d2',  // pale teal
        '#c7e8b9',  // pale green
        '#fbd5a5',  // pale orange
        '#d8c5e7',  // pale purple
        '#a8d8e8',  // pale cyan
        '#fbc4c1',  // pale pink
        '#e8d8a5',  // pale yellow
        '#c5e2c7',  // pale mint
        '#e5b8d8',  // pale rose
        '#b8c5e5'   // pale lavender
    ];
    // Neutral grey halo for unpaired components (paletteIndex === -1).
    var COMPONENT_PAIR_NEUTRAL = '#cccccc';

    function Renderer(container, width, height) {
        this.container = typeof container === 'string' ? document.getElementById(container) : container;
        this.width = parseInt(width) || 500;
        this.height = parseInt(height) || 400;
        this.molecule = null;
        this.showHydrogens = true;
        this.showMapNumbers = true;
        this.showMolName = false;    // only show name when explicitly set
        this.depictMode = false;
        this.showCipLabels = false;  // legacy: show both R/S and E/Z
        this.showCipRS = false;     // show R/S at stereocentres
        this.showCipEZ = false;     // show E/Z at double bonds
        this.aromaticStyle = 'circle'; // 'circle' or 'kekule'
        // v1.4.0: optional component-pair highlight overlay. When non-empty,
        // each entry { reactantAtomIds, productAtomIds, color, pairIndex,
        // paletteIndex } is rendered as RDT-style soft per-atom halos
        // behind atoms/bonds. Populated by MolEditor after RDT.mapReaction.
        // Cleared on user "Clear" or new molecule load.
        this.componentPairs = [];
        this.showComponentPairs = true;
        // v1.4.0: master switch for per-atom halo rendering ("Color atoms"
        // checkbox). Default ON: halos paint when componentPairs is set.
        // Setting to false suppresses halos but leaves componentPairs and
        // map numbers intact.
        this.colorAtoms = true;

        // v2.0.63: reaction-centre + bond-change overlay. `bondChanges`
        // is an array of `{ kind, atom1, atom2, oldOrder?, newOrder? }`
        // records (the same shape `RDT.annotateBondChanges` returns,
        // forwarded by `MolEditor.setBondChanges`). When non-empty AND
        // the corresponding toggles are on, the renderer:
        //   - showReactionCenter — paints a dashed amber halo behind
        //     every atom that participates in any bondChanges entry.
        //   - showBondChanges     — overrides the bond stroke colour
        //     for changed bonds (red = cleaved, green = formed, amber
        //     = order change).
        // Both default OFF so legacy renders are unaffected; MolEditor
        // flips them on when an AAM result arrives.
        this.bondChanges = [];
        this.showReactionCenter = false;
        this.showBondChanges = false;
        // v2.0.63: explicit user-customisable palette overrides. Empty
        // object means "use the built-in palette". Set entries by
        // element symbol (`{ C: '#ff0000' }`) or by mapNumber
        // (`{ '1': '#ff00ff' }`). Drawn at `_drawAtom` / `_drawBond`.
        this.colorOverrides = {};
        // The colours and text this renderer draws with (Molecule.DRAW_STYLE
        // with setStyle's overrides on top).
        this.style = Molecule.drawStyle();
        this.styleOverrides = null;
        // v2.0.63: master toggle for "show mapped atoms" — when true,
        // every atom with mapNumber > 0 also picks up a soft halo even
        // when component-pair halos are disabled. Useful when the user
        // wants to see "which atoms got mapped at all" without the full
        // sub-fragment colouring noise.
        this.showMappedAtoms = false;

        // Viewport transform (pan + zoom)
        this.offsetX = 0;
        this.offsetY = 0;
        this.scale = 1;

        // Create SVG element
        this.svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
        this.svg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
        this.svg.setAttribute('width', '100%');
        this.svg.setAttribute('height', '100%');
        this.svg.setAttribute('viewBox', '0 0 ' + this.width + ' ' + this.height);
        this.svg.style.display = 'block';
        this.svg.style.background = 'var(--color-bg, white)';
        // v2.4.10: ink colour for `currentColor` bonds / labels / arrows comes
        // from --mol-ink (themed by the dark-canvas CSS via a custom property,
        // which applies reliably regardless of the background cascade). Light
        // pins #333 (unchanged); dark uses a light ink on the dark surface.
        this.svg.style.color = 'var(--mol-ink, #333)';
        this.svg.style.cursor = 'crosshair';
        this.svg.style.userSelect = 'none';

        // Accessibility: expose this SVG as an image to assistive technology
        // and provide a <title>/<desc> updated on every render(). WCAG 1.1.1.
        this.svg.setAttribute('role', 'img');
        this.svg.setAttribute('aria-labelledby', 'bime-svg-title bime-svg-desc');
        this._a11yTitle = document.createElementNS('http://www.w3.org/2000/svg', 'title');
        this._a11yTitle.setAttribute('id', 'bime-svg-title');
        this._a11yTitle.textContent = 'Empty molecule canvas';
        this._a11yDesc = document.createElementNS('http://www.w3.org/2000/svg', 'desc');
        this._a11yDesc.setAttribute('id', 'bime-svg-desc');
        this._a11yDesc.textContent = 'Use the toolbar above to draw a molecule.';
        this.svg.appendChild(this._a11yTitle);
        this.svg.appendChild(this._a11yDesc);

        // Layers (back to front)
        this.bgLayer = this._createGroup('bg-layer');
        this.bondLayer = this._createGroup('bond-layer');
        this.atomLayer = this._createGroup('atom-layer');
        this.overlayLayer = this._createGroup('overlay-layer');
        this.previewLayer = this._createGroup('preview-layer');

        this.svg.appendChild(this.bgLayer);
        this.svg.appendChild(this.bondLayer);
        this.svg.appendChild(this.atomLayer);
        this.svg.appendChild(this.overlayLayer);
        this.svg.appendChild(this.previewLayer);

        if (this.container) {
            this.container.appendChild(this.svg);
        }
    }

    Renderer.prototype._createGroup = function(id) {
        var g = document.createElementNS('http://www.w3.org/2000/svg', 'g');
        g.setAttribute('id', id);
        return g;
    };

    // Set the colours and text to draw with: any subset of Molecule.DRAW_STYLE
    // (null for the defaults). Returns the style in use; call render() after.
    Renderer.prototype.setStyle = function(overrides) {
        // A copy: later changes to the caller's object change neither the
        // canvas nor the images saved from it.
        this.styleOverrides = (overrides && typeof overrides === 'object') ? JSON.parse(JSON.stringify(overrides)) : null;
        this.style = Molecule.drawStyle(overrides);
        return this.style;
    };

    Renderer.prototype.setMolecule = function(mol) {
        if (this.molecule !== mol) this._fittedView = null;
        this.molecule = mol;
    };

    Renderer.prototype.setSize = function(w, h) {
        var fit = this._fittedView;
        this.width = parseInt(w) || this.width;
        this.height = parseInt(h) || this.height;
        this.svg.setAttribute('viewBox', '0 0 ' + this.width + ' ' + this.height);
        // Keep a fitted view responsive until the user pans or zooms.
        if (fit && fit.scale === this.scale && fit.x === this.offsetX && fit.y === this.offsetY) {
            this.centerMolecule(fit.limit);
        }
    };

    // =========================================================================
    // Main render
    // =========================================================================
    Renderer.prototype.render = function() {
        this._clear(this.bgLayer);
        this._clear(this.bondLayer);
        this._clear(this.atomLayer);
        this._clear(this.overlayLayer);
        this._clear(this.previewLayer);

        if (!this.molecule) return;

        var mol = this.molecule;

        // A position-variation '*' sits at the centroid of its endpoints;
        // keep it there as the endpoints move.
        if (mol.syncMulticentreStars) mol.syncMulticentreStars();
        this._mcEndpoints = {};
        this._mcStars = {};
        for (var mi = 0; mi < mol.bonds.length; mi++) {
            var mcb = mol.bonds[mi];
            if (!mcb.endpoints || !mcb.endpoints.length || !mol.multicentreStar) continue;
            var mcs = mol.multicentreStar(mcb);
            if (mcs) this._mcStars[mcs.id] = true;
            for (var me = 0; me < mcb.endpoints.length; me++) this._mcEndpoints[mcb.endpoints[me]] = true;
        }

        this._bcIndex = (this.showBondChanges || this.showReactionCenter) ? this._indexBondChanges() : null;

        // Cache ring info for bond rendering decisions. Pan/zoom and preview
        // renders no longer pay SSSR/template-centre costs unless the graph or
        // coordinates actually changed.
        this._ringInfo = this._getCachedRingInfo(mol);

        // v1.4.0: draw mol-mol soft per-atom halos BEHIND bonds (in bgLayer)
        // when set by MolEditor after Auto-map. The "Color atoms" UI toggle
        // sets `colorAtoms` to false to suppress without losing pair data.
        if (this.colorAtoms !== false && this.showComponentPairs &&
            this.componentPairs && this.componentPairs.length > 0) {
            this._drawComponentPairs();
        }
        // v2.0.63: reaction-centre + mapped-atom overlays. Painted in
        // bgLayer so they sit behind bonds + atom labels.
        if (this.showReactionCenter && this._bcIndex) {
            this._drawReactionCenter();
        }
        if (this.showMappedAtoms) {
            this._drawMappedAtomHalos();
        }

        // Draw aromatic ring circles (behind bonds) — only in 'circle' style
        if (this.aromaticStyle !== 'kekule') {
            for (var ri = 0; ri < this._ringInfo.length; ri++) {
                var ring = this._ringInfo[ri];
                if (ring.aromatic) {
                    this._drawAromaticCircle(ring);
                }
            }
        }

        // Draw bonds (behind atoms)
        var strokes = [];
        for (var i = 0; i < mol.bonds.length; i++) {
            this._drawBond(mol.bonds[i], strokes);
        }
        Molecule.gapCrossingBonds(strokes, function(s, dash) {
            s.line.setAttribute('stroke-dasharray', dash);
        });

        // Draw atoms
        for (var i = 0; i < mol.atoms.length; i++) {
            this._drawAtom(mol.atoms[i]);
        }

        // Draw CIP stereochemistry labels
        var showRS = this.showCipRS || this.showCipLabels;
        var showEZ = this.showCipEZ || this.showCipLabels;
        if ((showRS || showEZ) && typeof CIPStereo !== 'undefined') {
            if (showRS) CIPStereo.assignRS(mol);
            if (showEZ) CIPStereo.assignEZ(mol);
            this._drawCipLabels(mol, showRS, showEZ);
        }

        // Draw reaction arrow
        if (mol.reactionArrow) {
            this._drawReactionArrow(mol.reactionArrow);
        }

        // Draw "+" signs between reaction components
        if (mol.reactionPlusSigns && mol.reactionPlusSigns.length > 0) {
            for (var pi = 0; pi < mol.reactionPlusSigns.length; pi++) {
                this._drawPlusSign(mol.reactionPlusSigns[pi]);
            }
        }

        // Draw atom-atom mapping connection lines between highlighted map partners
        this._drawMapConnections(mol);

        // v2.0.29: Curly electron-flow arrows for mechanism annotations.
        if (mol.curlyArrows && mol.curlyArrows.length > 0) {
            this._drawCurlyArrows(mol);
        }

        // R-group definitions: each member fragment boxed and labelled "Rn =".
        if (mol.hasRgroupDefinitions && mol.hasRgroupDefinitions()) {
            this._drawRgroupMembers(mol);
        }

        // Free-text notes placed with the Text tool.
        if (mol.notes && mol.notes.length) {
            this._drawNotes(mol);
        }

        // Draw molecule name below structure
        if (this.showMolName && mol.name) {
            this._drawMolName(mol);
        }

        // Update accessible name/description for screen readers (WCAG 1.1.1).
        this._updateA11yLabels(mol);
    };

    /**
     * Update the SVG <title> and <desc> so screen-reader users get a
     * meaningful summary of the current molecule. Called from render().
     */
    Renderer.prototype._updateA11yLabels = function(mol) {
        if (!this._a11yTitle || !this._a11yDesc) return;
        var atomCount = mol.atoms ? mol.atoms.length : 0;
        var bondCount = mol.bonds ? mol.bonds.length : 0;
        var name = (mol.name || '').trim();
        var isReaction = !!(mol.reactionArrow);
        var titleStr;
        if (atomCount === 0) {
            titleStr = 'Empty molecule canvas';
        } else if (name) {
            titleStr = (isReaction ? 'Reaction: ' : 'Molecule: ') + name;
        } else {
            titleStr = isReaction
                ? 'Drawn reaction with ' + atomCount + ' atoms'
                : 'Drawn molecule with ' + atomCount + ' atoms';
        }
        var descStr = atomCount === 0
            ? 'Use the toolbar above to draw a molecule, or load one from the library.'
            : ('Structure has ' + atomCount + ' atom' + (atomCount === 1 ? '' : 's') +
               ' and ' + bondCount + ' bond' + (bondCount === 1 ? '' : 's') + '.');
        this._a11yTitle.textContent = titleStr;
        this._a11yDesc.textContent = descStr;
    };

    /**
     * Draw a dashed inner circle to represent aromaticity inside a ring.
     */
    Renderer.prototype._drawAromaticCircle = function(ringInfo) {
        var cx = this._tx(ringInfo.center.x);
        var cy = this._ty(ringInfo.center.y);

        // Compute average distance from center to ring atoms (= polygon radius)
        var mol = this.molecule;
        // FIX: ringInfo may carry stale atom IDs after a delete; guard against
        // a missing atom rather than NPE-ing on a.x / a.y.
        var totalDist = 0;
        var counted = 0;
        for (var i = 0; i < ringInfo.atoms.length; i++) {
            var a = mol.getAtom(ringInfo.atoms[i]);
            if (!a) continue;
            var dx = this._tx(a.x) - cx;
            var dy = this._ty(a.y) - cy;
            totalDist += Math.sqrt(dx * dx + dy * dy);
            counted++;
        }
        if (counted === 0) return; // nothing to render
        var avgRadius = totalDist / counted;
        // Inner circle at ~60% of radius
        var innerRadius = avgRadius * 0.6;

        var circle = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
        circle.setAttribute('cx', cx);
        circle.setAttribute('cy', cy);
        circle.setAttribute('r', innerRadius);
        circle.setAttribute('fill', 'none');
        circle.setAttribute('stroke', '#999');
        circle.setAttribute('stroke-width', '1');
        circle.setAttribute('stroke-dasharray', '3,2');
        this.bondLayer.appendChild(circle);
    };

    // =========================================================================
    // v1.4.0: Mol-mol (component-component) per-atom halo highlight
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    //
    // RDT-inspired per-atom soft halos: every atom in a paired reactant
    // component gets a light coloured circular halo behind its symbol, and
    // every atom in the matching product component gets a halo in the same
    // colour. Atoms in unpaired components (paletteIndex === -1) get a
    // neutral grey halo. The halos sit on bgLayer so they render BENEATH
    // bonds/atom labels and survive ImageExport.toSVG/toPNG/toPDF
    // (export paths serialise the live DOM).
    // =========================================================================
    /**
     * Draw soft circular halos behind every atom in every component pair.
     * Each entry of `this.componentPairs` is:
     *   { reactantAtomIds: [..], productAtomIds: [..], color: '#...',
     *     pairIndex: N, paletteIndex: N }
     * paletteIndex === -1 marks unpaired components (neutral grey halo).
     */
    Renderer.prototype._drawComponentPairs = function() {
        var mol = this.molecule;
        if (!mol) return;
        var HALO_RADIUS = 14;
        var HALO_OPACITY = 0.5;
        for (var pi = 0; pi < this.componentPairs.length; pi++) {
            var pair = this.componentPairs[pi];
            if (!pair) continue;
            var color = this._haloColorForPair(pair, pi);
            this._drawAtomHalos(pair.reactantAtomIds, color, HALO_RADIUS, HALO_OPACITY, pair.paletteIndex);
            this._drawAtomHalos(pair.productAtomIds,  color, HALO_RADIUS, HALO_OPACITY, pair.paletteIndex);
        }
    };

    /**
     * Resolve the halo fill colour for a component-pair entry. Honours an
     * explicit `pair.color` override, then falls back to the palette indexed
     * by paletteIndex. paletteIndex === -1 (unpaired components) yields the
     * neutral grey halo. paletteIndex >= palette.length wraps modulo.
     */
    Renderer.prototype._haloColorForPair = function(pair, fallbackIdx) {
        var st = this.style || Molecule.DRAW_STYLE;
        if (pair && pair.color) return pair.color;
        var idx = (pair && typeof pair.paletteIndex === 'number') ? pair.paletteIndex : fallbackIdx;
        if (idx === undefined || idx === null) idx = fallbackIdx;
        if (idx < 0) return st.pairNeutral;
        return st.pairs[idx % st.pairs.length];
    };

    /**
     * Append one halo <circle> per atom id behind the atom symbol.
     * Halos go in bgLayer so bonds and labels render on top.
     */
    Renderer.prototype._drawAtomHalos = function(atomIds, color, radius, opacity, paletteIndex) {
        if (!atomIds || atomIds.length === 0) return;
        var mol = this.molecule;
        for (var i = 0; i < atomIds.length; i++) {
            var atom = mol.getAtom(atomIds[i]);
            if (!atom) continue;
            var cx = this._tx(atom.x);
            var cy = this._ty(atom.y);
            var halo = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
            halo.setAttribute('cx', cx);
            halo.setAttribute('cy', cy);
            halo.setAttribute('r', radius);
            halo.setAttribute('fill', color);
            halo.setAttribute('opacity', String(opacity));
            halo.setAttribute('class', 'bime-pair-halo');
            halo.setAttribute('data-atom-id', String(atom.id));
            if (paletteIndex !== undefined && paletteIndex !== null) {
                halo.setAttribute('data-palette-index', String(paletteIndex));
            }
            this.bgLayer.appendChild(halo);
        }
    };

    // A bond change as the mapper gives it ({type, reactantBond,
    // productBond, atoms}) or in the older {kind, atom1, atom2} form: its
    // colour key, the bond ids it names and the atoms it touches.
    function bondChangeParts(mol, bc) {
        var bondIds = [], atoms = [];
        if (!bc) { return { kind: '', bondIds: bondIds, atoms: atoms }; }
        [bc.reactantBond, bc.productBond].forEach(function(id) {
            if (id === undefined || id === null) { return; }
            bondIds.push(id);
            var b = mol.getBond ? mol.getBond(id) : null;
            if (b) { atoms.push(b.atom1, b.atom2); }
        });
        (bc.atoms || []).concat([bc.atom1, bc.atom2, bc.atom, bc.productAtom]).forEach(function(id) {
            if (id !== undefined && id !== null) { atoms.push(id); }
        });
        return { kind: bc.type || bc.kind || '', bondIds: bondIds, atoms: atoms };
    }

    // A fingerprint of the bonds, taken when bond changes are set, so changes
    // from an atom mapping are not drawn on a structure edited since.
    Renderer.bondKey = function(mol) {
        var parts = [];
        for (var i = 0; mol && i < mol.bonds.length; i++) {
            var b = mol.bonds[i];
            parts.push(b.id + ':' + b.atom1 + '-' + b.atom2 + ':' + b.type);
        }
        return parts.join(',');
    };

    // The bond changes that still fit the structure: [] once it was edited.
    Renderer.prototype.liveBondChanges = function() {
        if (!this.bondChanges || !this.bondChanges.length || !this.molecule) { return []; }
        if (this.bondChangesKey && Renderer.bondKey(this.molecule) !== this.bondChangesKey) { return []; }
        return this.bondChanges;
    };

    // Bond kind by bond id and by atom pair, and the reaction-centre atoms,
    // built once per render.
    Renderer.prototype._indexBondChanges = function() {
        var live = this.liveBondChanges();
        if (!live.length) { return null; }
        var idx = { byBond: {}, byPair: {}, atoms: {} };
        for (var i = 0; i < live.length; i++) {
            var bc = live[i];
            var parts = bondChangeParts(this.molecule, bc);
            for (var j = 0; j < parts.bondIds.length; j++) { idx.byBond[parts.bondIds[j]] = parts.kind; }
            if (bc && bc.atom1 !== undefined && bc.atom2 !== undefined) {
                idx.byPair[Math.min(bc.atom1, bc.atom2) + '-' + Math.max(bc.atom1, bc.atom2)] = parts.kind;
            }
            for (var k = 0; k < parts.atoms.length; k++) { idx.atoms[parts.atoms[k]] = true; }
        }
        return idx;
    };

    // v2.0.63: reaction-centre overlay: the atoms that take part in a bond
    // change (the reaction centre) get a dashed amber ring (8px stroke,
    // 12px radius) so the user can see at a glance which atoms got moved,
    // added, or whose connectivity changed.
    Renderer.prototype._drawReactionCenter = function() {
        var st = this.style || Molecule.DRAW_STYLE;
        if (!this._bcIndex || !this.molecule) { return; }
        var mol = this.molecule;
        var ids = this._bcIndex ? this._bcIndex.atoms : {};
        for (var aid in ids) {
            if (!ids.hasOwnProperty(aid)) { continue; }
            var atom = mol.getAtom(+aid);
            if (!atom) { continue; }
            var ring = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
            ring.setAttribute('cx', this._tx(atom.x));
            ring.setAttribute('cy', this._ty(atom.y));
            ring.setAttribute('r', 12 * this.scale);
            ring.setAttribute('fill', 'none');
            ring.setAttribute('stroke', st.reactionCentre);
            ring.setAttribute('stroke-width', 2);
            ring.setAttribute('stroke-dasharray', '4 2');
            ring.setAttribute('opacity', '0.85');
            ring.setAttribute('class', 'bime-rc-halo');
            ring.setAttribute('data-atom-id', String(atom.id));
            this.bgLayer.appendChild(ring);
        }
    };

    // v2.0.63: mapped-atom halos. Pale teal disc behind every atom
    // with mapNumber > 0. Independent of the component-pair halos
    // (which require the AAM result's componentPairs to be populated);
    // useful when the user wants to see "which atoms got mapped" via
    // a single toggle even without the full sub-fragment view.
    Renderer.prototype._drawMappedAtomHalos = function() {
        var st = this.style || Molecule.DRAW_STYLE;
        if (!this.molecule) { return; }
        var atoms = this.molecule.atoms;
        for (var i = 0; i < atoms.length; i++) {
            var atom = atoms[i];
            if (!(atom.mapNumber > 0)) { continue; }
            // colorOverrides may target this atom by mapNumber.
            var col = (this.colorOverrides && this.colorOverrides[String(atom.mapNumber)]) ||
                      (this.colorOverrides && this.colorOverrides[atom.symbol]) ||
                      st.mappedAtom;
            var halo = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
            halo.setAttribute('cx', this._tx(atom.x));
            halo.setAttribute('cy', this._ty(atom.y));
            halo.setAttribute('r', 10 * this.scale);
            halo.setAttribute('fill', col);
            halo.setAttribute('opacity', '0.55');
            halo.setAttribute('class', 'bime-mapped-atom-halo');
            halo.setAttribute('data-atom-id', String(atom.id));
            halo.setAttribute('data-map-number', String(atom.mapNumber));
            this.bgLayer.appendChild(halo);
        }
    };

    // =========================================================================
    // v1.5.2: Search-match halo (library Search panel hit click)
    // -------------------------------------------------------------------------
    // The Search panel calls MolEditor.highlightSearchMatch(mode, querySmiles)
    // which flags every matched atom/bond with `searchMatchKind` plus a
    // timestamp `searchMatchTs`. The renderer turns those flags into a
    // polished two-tier halo:
    //
    //   - outer soft pale-teal disc/underlay (r=11 / line w=7, ~0.32 opacity)
    //   - inner brand-teal ring outline / inner stroke (~0.85 opacity)
    //
    // On first paint we also fire a one-shot SMIL reveal animation that
    // brightens both layers from the resting state to a "find result"-style
    // flash (#5eead4) and settles back over ~1.0 s. The animation is gated
    // on `prefers-reduced-motion: reduce`: when a user has that preference
    // set, we skip the <animate> children and paint the resting state.
    //
    // BRAND_COLOR `#0d9488` is intentionally re-used as the inner stroke
    // for WCAG 2.1 AA against `#fff` (~4.96:1) and against `#0f172a` dark
    // canvas (~5.36:1). The pale fill `#99f6e4` is purely decorative —
    // atom symbols are still rendered on top in their CPK colour.
    // =========================================================================
    var SEARCH_MATCH_FILL = '#99f6e4';     // pale teal halo fill (decorative)
    var SEARCH_MATCH_RING = '#0d9488';     // BIME brand teal — WCAG-AA stroke
    var SEARCH_MATCH_FLASH = '#5eead4';    // brighter teal for reveal flash
    var SEARCH_MATCH_REVEAL_MS = 1000;     // total reveal duration
    var SEARCH_MATCH_REVEAL_WINDOW_MS = 250; // only animate hits painted within
                                              //  this window of the flag ts so
                                              //  pan/zoom redraws don't replay

    /**
     * Detect `prefers-reduced-motion: reduce`. Cached per-renderer; safe in
     * non-browser test environments (returns false).
     */
    Renderer.prototype._prefersReducedMotion = function() {
        if (typeof window === 'undefined' || !window.matchMedia) return false;
        try {
            return window.matchMedia('(prefers-reduced-motion: reduce)').matches === true;
        } catch (e) { return false; }
    };

    /**
     * True when a freshly-flagged hit (matchTs within REVEAL_WINDOW_MS of
     * Date.now()) should play the reveal animation. Returns false in tests
     * (no Date.now branch) so unit tests don't depend on timing.
     */
    Renderer.prototype._shouldAnimateSearchMatch = function(matchTs) {
        if (this._prefersReducedMotion()) return false;
        if (!matchTs) return false;
        if (typeof Date === 'undefined' || !Date.now) return false;
        var dt = Date.now() - matchTs;
        return dt >= 0 && dt <= SEARCH_MATCH_REVEAL_WINDOW_MS;
    };

    /**
     * Append a SMIL <animate> child that brightens `attrName` from
     * `flashValue` to `restValue` over SEARCH_MATCH_REVEAL_MS, using
     * fill="freeze" so the resting state is what stays after the reveal.
     */
    Renderer.prototype._appendRevealAnim = function(parent, attrName, flashValue, restValue) {
        var anim = document.createElementNS('http://www.w3.org/2000/svg', 'animate');
        anim.setAttribute('attributeName', attrName);
        anim.setAttribute('from', flashValue);
        anim.setAttribute('to', restValue);
        anim.setAttribute('dur', (SEARCH_MATCH_REVEAL_MS / 1000) + 's');
        anim.setAttribute('begin', '0s');
        anim.setAttribute('fill', 'freeze');
        anim.setAttribute('calcMode', 'spline');
        anim.setAttribute('keyTimes', '0;1');
        anim.setAttribute('keySplines', '0.16 1 0.3 1'); // ease-out (cubic)
        parent.appendChild(anim);
    };

    /**
     * Append a SVG <title> child so screen readers announce matched
     * atoms/bonds as "Search match (substructure)" etc.
     */
    Renderer.prototype._appendMatchA11yTitle = function(parent, kind) {
        var t = document.createElementNS('http://www.w3.org/2000/svg', 'title');
        t.textContent = 'Search match' + (kind ? ' (' + kind + ')' : '');
        parent.appendChild(t);
    };

    /**
     * Paint the polished v1.5.2 atom search-match halo at (cx, cy).
     * Layers (back→front, all in bgLayer):
     *   1. r=11 disc filled SEARCH_MATCH_FILL @ ~0.32 opacity
     *   2. r=12 ring stroked SEARCH_MATCH_RING @ ~0.85 opacity, width 1.6
     * If first-paint, both layers also carry a SMIL <animate> that flashes
     * to SEARCH_MATCH_FLASH and settles back. Honours reduced-motion.
     */
    Renderer.prototype._drawSearchMatchAtomHalo = function(cx, cy, kind, matchTs) {
        var st = this.style || Molecule.DRAW_STYLE, SEARCH_MATCH_RING = st.searchMatch;
        var animate = this._shouldAnimateSearchMatch(matchTs);

        // Outer soft pale-teal disc.
        var disc = this._circle(cx, cy, 11, SEARCH_MATCH_FILL, 'none', 0.32);
        disc.setAttribute('class', 'bime-search-match-fill');
        disc.setAttribute('data-match-kind', String(kind || ''));
        if (animate) {
            this._appendRevealAnim(disc, 'r', '4', '11');
            this._appendRevealAnim(disc, 'opacity', '0.7', '0.32');
        }
        this._appendMatchA11yTitle(disc, kind);
        this.bgLayer.appendChild(disc);

        // Inner brand-teal ring — sharper, gives "circled" cue.
        var ring = this._circle(cx, cy, 12, 'none', SEARCH_MATCH_RING, 0.85);
        ring.setAttribute('stroke-width', '1.6');
        ring.setAttribute('class', 'bime-search-match-ring');
        ring.setAttribute('data-match-kind', String(kind || ''));
        if (animate) {
            this._appendRevealAnim(ring, 'stroke', SEARCH_MATCH_FLASH, SEARCH_MATCH_RING);
            this._appendRevealAnim(ring, 'stroke-width', '3.2', '1.6');
        }
        this.bgLayer.appendChild(ring);
    };

    /**
     * Paint the v1.5.2 bond search-match glow between (x1,y1)→(x2,y2):
     *   1. soft pale-teal underlay line  (width 7, opacity 0.32, round cap)
     *   2. brighter brand-teal inner line (width 2.4, opacity 0.7, round cap)
     * On first paint, fires a one-shot SMIL reveal that flashes to
     * SEARCH_MATCH_FLASH and settles. Honours reduced-motion.
     */
    Renderer.prototype._drawSearchMatchBondGlow = function(x1, y1, x2, y2, kind, matchTs) {
        var st = this.style || Molecule.DRAW_STYLE, SEARCH_MATCH_RING = st.searchMatch;
        var animate = this._shouldAnimateSearchMatch(matchTs);

        var under = this._line(x1, y1, x2, y2, SEARCH_MATCH_FILL, 7, 'round');
        under.style.opacity = '0.32';
        under.setAttribute('class', 'bime-search-match-bond-under');
        under.setAttribute('data-match-kind', String(kind || ''));
        if (animate) {
            this._appendRevealAnim(under, 'opacity', '0.7', '0.32');
            this._appendRevealAnim(under, 'stroke-width', '11', '7');
        }
        this._appendMatchA11yTitle(under, kind);
        this.bgLayer.appendChild(under);

        var inner = this._line(x1, y1, x2, y2, SEARCH_MATCH_RING, 2.4, 'round');
        inner.style.opacity = '0.7';
        inner.setAttribute('class', 'bime-search-match-bond-inner');
        inner.setAttribute('data-match-kind', String(kind || ''));
        if (animate) {
            this._appendRevealAnim(inner, 'stroke', SEARCH_MATCH_FLASH, SEARCH_MATCH_RING);
            this._appendRevealAnim(inner, 'stroke-width', '4', '2.4');
        }
        this.bgLayer.appendChild(inner);
    };

    /**
     * v1.4.0: helper — return a flat array of colour strings, one per
     * componentPairs entry plus a trailing neutral-grey for paletteIndex
     * === -1. Useful for tests and external palette inspection.
     *
     * v1.4.1 (bug-fix #6 documentation): the returned array is always
     * `componentPairs.length + 1` long: the leading N entries map the input
     * list, the trailing entry is the neutral grey halo used for
     * paletteIndex = -1 (unpaired components / spectator molecules). This
     * asymmetry is deliberate — callers iterating the list pair-wise should
     * stop at `out.length - 1` if they only want pair-colours, or use
     * `out[out.length - 1]` to look up the unpaired-component colour.
     */
    Renderer.componentPairColors = function(componentPairs) {
        var out = [];
        if (!componentPairs) return out;
        for (var i = 0; i < componentPairs.length; i++) {
            var p = componentPairs[i];
            var idx = (p && typeof p.paletteIndex === 'number') ? p.paletteIndex : i;
            if (idx < 0) {
                out.push(COMPONENT_PAIR_NEUTRAL);
            } else {
                out.push(COMPONENT_PAIR_PALETTE[idx % COMPONENT_PAIR_PALETTE.length]);
            }
        }
        out.push(COMPONENT_PAIR_NEUTRAL);
        return out;
    };

    // Expose the palettes so tests / external callers can inspect defaults.
    Renderer.PAIR_PALETTE = PAIR_PALETTE.slice();
    Renderer.COMPONENT_PAIR_PALETTE = COMPONENT_PAIR_PALETTE.slice();
    Renderer.COMPONENT_PAIR_NEUTRAL = COMPONENT_PAIR_NEUTRAL;
    // v1.5.2: expose the search-match halo palette for tests / theming.
    Renderer.SEARCH_MATCH_FILL = SEARCH_MATCH_FILL;
    Renderer.SEARCH_MATCH_RING = SEARCH_MATCH_RING;
    Renderer.SEARCH_MATCH_FLASH = SEARCH_MATCH_FLASH;
    Renderer.SEARCH_MATCH_REVEAL_MS = SEARCH_MATCH_REVEAL_MS;

    // =========================================================================
    // Bond rendering
    // =========================================================================
    Renderer.prototype._drawBond = function(bond, strokes) {
        var st = this.style || Molecule.DRAW_STYLE, HIGHLIGHT_COLOR = st.highlight, SELECT_COLOR = st.selection;
        var mol = this.molecule;
        var a1 = mol.getAtom(bond.atom1);
        var a2 = mol.getAtom(bond.atom2);
        if (!a1 || !a2) return;

        var x1 = this._tx(a1.x), y1 = this._ty(a1.y);
        var x2 = this._tx(a2.x), y2 = this._ty(a2.y);

        // Shorten bonds to avoid overlapping atom labels
        var dx = x2 - x1, dy = y2 - y1;
        var len = Math.sqrt(dx * dx + dy * dy);
        if (len < 1) return;
        var nx = dx / len, ny = dy / len;

        var trim1 = this._labelRadius(a1);
        var trim2 = this._labelRadius(a2);
        x1 += nx * trim1; y1 += ny * trim1;
        x2 -= nx * trim2; y2 -= ny * trim2;

        var color = bond.highlighted ? HIGHLIGHT_COLOR : (bond.selected ? SELECT_COLOR : (st.bond || 'currentColor'));
        var detail = detailScale(this);
        var strokeWidth = bond.selected ? 2.5 : 1.8 * detail;

        // v2.0.63: bond-change overlay. When showBondChanges is on, a bond
        // named by a bond change (by id, or by its two atoms in the older
        // form) is stroked by kind with the style's cleaved / formed / order /
        // stereo colour.
        if (this.showBondChanges && this._bcIndex) {
            var kind = this._bcIndex.byBond[bond.id] ||
                this._bcIndex.byPair[Math.min(bond.atom1, bond.atom2) + '-' + Math.max(bond.atom1, bond.atom2)];
            if (kind === 'cleaved' || kind === 'cleavage') {
                color = st.cleaved; strokeWidth = 2.8;
            } else if (kind === 'formed' || kind === 'formation') {
                color = st.formed; strokeWidth = 2.8;
            } else if (kind === 'orderChange' || kind === 'order') {
                color = st.order; strokeWidth = 2.5;
            } else if (kind === 'stereoChange' || kind === 'stereo') {
                color = st.stereo; strokeWidth = 2.2;
            }
        }

        // Background highlight.
        // v1.5.2: when the bond was flagged by `highlightSearchMatch` (i.e.
        // bond.searchMatchKind is set), paint a richer two-tier glow:
        //   1. a soft pale-teal underlay (width 7, opacity ~0.32)
        //   2. a brighter brand-teal inner stroke (width 2.5, opacity ~0.7)
        // and (if the user does not prefer-reduced-motion) fire a one-shot
        // 1.0 s SMIL reveal that brightens both layers from the centre out.
        // Legacy callers that set bond.bgColor without searchMatchKind keep
        // the prior single-layer flood.
        if (bond.bgColor) {
            var smk = bond.searchMatchKind;
            if (smk) {
                this._drawSearchMatchBondGlow(x1, y1, x2, y2, smk, bond.searchMatchTs);
            } else {
                var bg = this._line(x1, y1, x2, y2, bond.bgColor, 6, 'round');
                bg.style.opacity = '0.4';
                this.bgLayer.appendChild(bg);
            }
        }

        // Query bond: draw as dashed line with teal colour
        if (bond.isQuery || bond.queryType) {
            var qColor = '#0d9488';
            var qLine = this._line(x1, y1, x2, y2, qColor, 1.8);
            qLine.setAttribute('stroke-dasharray', '5,3');
            qLine.style.opacity = '0.8';
            this.bondLayer.appendChild(qLine);
            // Label for non-default query bond types
            if (bond.queryType && bond.queryType !== 'default' && bond.queryType !== 'single') {
                var midX = (x1 + x2) / 2;
                var midY = (y1 + y2) / 2 - 6;
                var labelMap = {
                    'any': '~', 'double': '=', 'triple': '#', 'aromatic': ':',
                    'not_single': '!-', 'not_double': '!=', 'not_triple': '!#'
                };
                var lbl = labelMap[bond.queryType] || '';
                if (lbl) {
                    var txt = this._text(midX, midY, lbl, qColor, 9);
                    txt.setAttribute('font-family', 'monospace');
                    this.bondLayer.appendChild(txt);
                }
            }
            // Hit target
            var hit = this._line(x1, y1, x2, y2, 'transparent', 10);
            hit.setAttribute('data-bond-id', bond.id);
            hit.style.cursor = 'pointer';
            this.overlayLayer.appendChild(hit);
            return; // skip normal bond rendering
        }

        var depict = this._bondStereoDepiction(bond);
        if (depict.fromAtomId !== null && depict.fromAtomId !== undefined &&
            depict.fromAtomId !== bond.atom1 &&
            depict.fromAtomId === bond.atom2) {
            var sx = x1, sy = y1;
            x1 = x2; y1 = y2;
            x2 = sx; y2 = sy;
            nx = -nx; ny = -ny;
        }

        var single = null, spread = 0, inkLength = len - trim1 - trim2;
        if (depict.stereo === Molecule.STEREO_WEDGE) {
            this._drawWedgeBond(x1, y1, x2, y2, color, this.bondLayer);
        } else if (depict.stereo === Molecule.STEREO_DASH) {
            // Shorten only the ink, not the hit target.
            var wideTrim = depict.fromAtomId === bond.atom2 ? trim1 : trim2;
            var inset = Molecule.hashLabelInset(nx, ny, wideTrim, styleSize(st, 'fontSize') * detail, inkLength);
            inkLength -= inset;
            this._drawDashBond(x1, y1, x2 - nx * inset, y2 - ny * inset, color, this.bondLayer);
        } else if (bond.type === Molecule.BOND_SINGLE) {
            single = this._line(x1, y1, x2, y2, color, strokeWidth);
            this.bondLayer.appendChild(single);
        } else if (bond.type === Molecule.BOND_DOUBLE) {
            spread = this._drawDoubleBond(bond, x1, y1, x2, y2, nx, ny, color, strokeWidth);
        } else if (bond.type === Molecule.BOND_TRIPLE) {
            spread = TRIPLE_BOND_GAP * detail;
            var px = -ny * spread, py = nx * spread;
            this.bondLayer.appendChild(this._line(x1, y1, x2, y2, color, strokeWidth));
            this.bondLayer.appendChild(this._line(x1 + px, y1 + py, x2 + px, y2 + py, color, strokeWidth * 0.7));
            this.bondLayer.appendChild(this._line(x1 - px, y1 - py, x2 - px, y2 - py, color, strokeWidth * 0.7));
        }

        if (strokes && inkLength > 0) {
            strokes.push({ bond: bond, x: x1, y: y1, nx: nx, ny: ny, len: inkLength,
                line: single, width: strokeWidth + 2 * spread, wedge: depict.stereo ? WEDGE_WIDTH * detail : 0 });
        }

        // Hit target (invisible wider line for easier clicking)
        var hit = this._line(x1, y1, x2, y2, 'transparent', 10);
        hit.setAttribute('data-bond-id', bond.id);
        hit.style.cursor = 'pointer';
        this.overlayLayer.appendChild(hit);
    };

    /**
     * Return the depiction stereo for live SVG rendering. SDG.NonplanarBonds
     * writes depictStereo so SMILES E/Z state in bond.stereo remains intact;
     * MOL-imported wedge/dash bonds still fall back to bond.stereo.
     */
    Renderer.prototype._bondStereoDepiction = function(bond) {
        // A / or \ mark from SMILES (stereoKind 'directional') says which side
        // of a double bond a substituent is on; it is drawn as a plain bond.
        var stereo = (bond.depictStereo !== undefined && bond.depictStereo !== 0)
            ? bond.depictStereo
            : (bond.stereoKind === 'directional' ? Molecule.STEREO_NONE : bond.stereo);
        return {
            stereo: stereo || Molecule.STEREO_NONE,
            fromAtomId: bond.depictStereoFromAtom
        };
    };

    /**
     * Draw a double bond with ring-aware offset.
     * In-ring double bonds: one line centered, second offset toward ring center.
     * Chain double bonds: symmetric (centered) double bond.
     */
    Renderer.prototype._drawDoubleBond = function(bond, x1, y1, x2, y2, nx, ny, color, strokeWidth) {
        var ringInfo = this._findRingForBond(bond);
        var gap = DOUBLE_BOND_GAP * detailScale(this) * (ringInfo ? 1.5 : 1);

        if (ringInfo) {
            // Offset double bond: main bond on center line, second bond toward ring center
            var rcx = this._tx(ringInfo.center.x);
            var rcy = this._ty(ringInfo.center.y);
            var mx = (x1 + x2) / 2;
            var my = (y1 + y2) / 2;
            // Direction from bond midpoint toward ring center
            var toCx = rcx - mx;
            var toCy = rcy - my;
            // Project onto perpendicular direction
            var perpX = -ny;
            var perpY = nx;
            var dot = toCx * perpX + toCy * perpY;
            var sign = dot >= 0 ? 1 : -1;

            var offsetX = perpX * gap * sign;
            var offsetY = perpY * gap * sign;

            // Main bond
            this.bondLayer.appendChild(this._line(x1, y1, x2, y2, color, strokeWidth));
            // Shorter offset bond (trimmed by 15% on each end)
            var trim = 0.15;
            var bdx = x2 - x1, bdy = y2 - y1;
            var blen = Math.sqrt(bdx * bdx + bdy * bdy);
            var sx = x1 + offsetX + nx * blen * trim;
            var sy = y1 + offsetY + ny * blen * trim;
            var ex = x2 + offsetX - nx * blen * trim;
            var ey = y2 + offsetY - ny * blen * trim;
            this.bondLayer.appendChild(this._line(sx, sy, ex, ey, color, strokeWidth * 0.8));
        } else {
            // Symmetric double bond (chain)
            var px = -ny * gap, py = nx * gap;
            this.bondLayer.appendChild(this._line(x1 + px, y1 + py, x2 + px, y2 + py, color, strokeWidth));
            this.bondLayer.appendChild(this._line(x1 - px, y1 - py, x2 - px, y2 - py, color, strokeWidth));
        }
        return gap;
    };

    /**
     * Find the ring (if any) that contains this bond.
     */
    Renderer.prototype._findRingForBond = function(bond) {
        if (!this._ringInfo) return null;
        for (var i = 0; i < this._ringInfo.length; i++) {
            var ring = this._ringInfo[i];
            var atoms = ring.atoms;
            var idx1 = atoms.indexOf(bond.atom1);
            var idx2 = atoms.indexOf(bond.atom2);
            if (idx1 >= 0 && idx2 >= 0) {
                var diff = Math.abs(idx1 - idx2);
                if (diff === 1 || diff === atoms.length - 1) {
                    return ring;
                }
            }
        }
        return null;
    };

    Renderer.prototype._drawWedgeBond = function(x1, y1, x2, y2, color, layer) {
        var dx = x2 - x1, dy = y2 - y1;
        var len = Math.sqrt(dx * dx + dy * dy);
        if (len < 0.5) return;
        var nx = -dy / len, ny = dx / len;
        var w = WEDGE_WIDTH * detailScale(this);

        // Smooth filled wedge with gradient-like appearance
        var points = x1 + ',' + y1 + ' ' +
            (x2 + nx * w) + ',' + (y2 + ny * w) + ' ' +
            (x2 - nx * w) + ',' + (y2 - ny * w);
        var poly = document.createElementNS('http://www.w3.org/2000/svg', 'polygon');
        poly.setAttribute('points', points);
        poly.setAttribute('fill', color);
        poly.setAttribute('stroke', color);
        poly.setAttribute('stroke-width', '0.5');
        poly.setAttribute('stroke-linejoin', 'round');
        layer.appendChild(poly);
    };

    Renderer.prototype._drawDashBond = function(x1, y1, x2, y2, color, layer) {
        var dx = x2 - x1, dy = y2 - y1;
        var len = Math.sqrt(dx * dx + dy * dy);
        if (len < 0.5) return;
        var nx = -dy / len, ny = dx / len;
        var segments = 7, detail = detailScale(this);
        // Draw tapered dashes from narrow (start) to wide (end)
        for (var i = 1; i <= segments; i++) {
            var t = i / segments;
            var cx = x1 + dx * t, cy = y1 + dy * t;
            var w = WEDGE_WIDTH * detail * t;
            var dash = this._line(cx - nx * w, cy - ny * w, cx + nx * w, cy + ny * w, color, 1.5 * detail);
            dash.setAttribute('stroke-linecap', 'round');
            layer.appendChild(dash);
        }
    };

    // =========================================================================
    // Atom rendering
    // =========================================================================
    Renderer.prototype._drawAtom = function(atom) {
        var detail = detailScale(this), labelPad = LABEL_PAD * detail;
        var st = this.style || Molecule.DRAW_STYLE, FONT_SIZE = styleSize(st, 'fontSize') * detail;
        var HIGHLIGHT_COLOR = st.highlight, MAP_COLOR = st.mapNumber, MAP_FONT_SIZE = styleSize(st, 'mapFontSize'), R_GROUP_COLOR = st.rgroup, SELECT_COLOR = st.selection;
        var x = this._tx(atom.x);
        var y = this._ty(atom.y);
        var elem = atom.getElement();
        var mol = this.molecule;

        // Background highlight.
        // v1.5.2: when this atom was flagged by `highlightSearchMatch` (so
        // atom.searchMatchKind is one of 'substructure' | 'mcs' | 'exact'),
        // draw a polished two-tier "search match" halo:
        //   - outer soft pale-teal disc  (r=11, opacity ~0.32)
        //   - inner brand-teal ring stroke (r=12, opacity ~0.85)
        // plus a one-shot SMIL reveal that brightens then settles. Honours
        // `prefers-reduced-motion: reduce` (no animation, painted at the
        // resting state). Legacy callers that set bgColor directly without a
        // searchMatchKind retain the original soft flood.
        if (atom.bgColor) {
            var atomSmk = atom.searchMatchKind;
            if (atomSmk) {
                this._drawSearchMatchAtomHalo(x, y, atomSmk, atom.searchMatchTs);
            } else {
                var circle = this._circle(x, y, 12, atom.bgColor, 'none');
                circle.style.opacity = '0.4';
                this.bgLayer.appendChild(circle);
            }
        }

        // Selection highlight
        if (atom.selected) {
            this.bgLayer.appendChild(this._circle(x, y, 12, SELECT_COLOR, 'none', 0.2));
        }

        // Hover highlight — stronger teal for map-highlighted atoms
        if (atom.highlighted && atom.mapHighlighted && atom.mapNumber > 0) {
            this.bgLayer.appendChild(this._circle(x, y, 15, SELECT_COLOR, 'none', 0.3));
            this.bgLayer.appendChild(this._circle(x, y, 15, 'none', SELECT_COLOR, 0.6));
            this.bgLayer.lastChild.setAttribute('stroke-width', '2');
        } else if (atom.highlighted && !atom.searchMatchKind) {
            // v1.5.2: search-match atoms already painted a polished halo
            // above (`_drawSearchMatchAtomHalo`); skip the flat HIGHLIGHT_COLOR
            // disc to avoid stacking two halos on the same atom.
            this.bgLayer.appendChild(this._circle(x, y, 14, HIGHLIGHT_COLOR, 'none', 0.5));
        }

        // Query atom: dashed border circle
        if (atom.isQuery || atom.queryConstraints) {
            var qCircle = this._circle(x, y, 13, 'none', '#0d9488');
            qCircle.setAttribute('stroke-dasharray', '4,2');
            qCircle.setAttribute('stroke-width', '1.5');
            qCircle.style.opacity = '0.7';
            this.bgLayer.appendChild(qCircle);
        }

        // Position-variation endpoint: a dashed ring marks each atom the
        // substituent may sit on.
        if (this._mcEndpoints && this._mcEndpoints[atom.id]) {
            var epMark = this._circle(x, y, 7, 'none', SELECT_COLOR, 0.9);
            epMark.setAttribute('stroke-dasharray', '2,2');
            epMark.setAttribute('stroke-width', '1.4');
            epMark.setAttribute('class', 'bime-mc-endpoint');
            this.bgLayer.appendChild(epMark);
        }
        // The '*' end of a position-variation bond is a point, not an atom:
        // it draws no label, only a small dot where the bond ends.
        var isMcStar = !!(this._mcStars && this._mcStars[atom.id]);
        if (isMcStar) {
            var dot = this._circle(x, y, 2.6, SELECT_COLOR, 'none');
            dot.setAttribute('class', 'bime-mc-centre');
            this.atomLayer.appendChild(dot);
        }
        var displaySym = Molecule.displaySymbol ? Molecule.displaySymbol(atom) : atom.symbol;
        var elemColor = (st.atoms && st.atoms[atom.symbol]) || _rLabelColor(elem.color);
        var labelColor = atom.symbol === 'R#' ? R_GROUP_COLOR : elemColor;

        // Only draw label for non-carbon atoms, or carbon with charge/isotope/no bonds
        var showLabel = !isMcStar &&
            (atom.symbol !== 'C' || atom.charge !== 0 || atom.isotope > 0 || mol.degree(atom.id) === 0);
        var hLabelDir = null;      // side the H label went to, for the map number

        if (atom.attachPoint && !isMcStar) {
            this._drawAttachmentPoints(atom, x, y, showLabel ? this._estimateTextWidth(displaySym) / 2 + labelPad : 2);
        }

        if (showLabel) {
            // White background behind label
            var textWidth = this._estimateTextWidth(displaySym);
            this.atomLayer.appendChild(this._rect(x - textWidth / 2 - labelPad, y - FONT_SIZE / 2 - 2,
                textWidth + labelPad * 2, FONT_SIZE + 4, 'var(--color-bg, white)', 'none'));

            // Atom label
            var label = this._text(x, y + FONT_SIZE * 0.35, displaySym, labelColor, FONT_SIZE, 'bold');
            this.atomLayer.appendChild(label);

            // Charge
            if (atom.charge !== 0) {
                var chargeStr = atom.charge > 0 ? (atom.charge === 1 ? '+' : atom.charge + '+') :
                    (atom.charge === -1 ? '−' : Math.abs(atom.charge) + '−');
                var chargeLabel = this._text(x + textWidth / 2 + 2, y - FONT_SIZE * 0.2, chargeStr, elemColor, 9);
                this.atomLayer.appendChild(chargeLabel);
            }

            // Hydrogens — position based on bond directions
            if (this.showHydrogens) {
                var hCount = mol.calcHydrogens(atom.id);
                if (hCount > 0) {
                    var hStr = 'H';
                    var hCountStr = hCount > 1 ? '' + hCount : '';
                    var hDir = this._hydrogenDirection(atom, mol);
                    var hTextW = this._estimateTextWidth(hStr) + (hCountStr ? this._estimateTextWidth(hCountStr) * 0.6 : 0);

                    var hx, hy, hAnchor;
                    hLabelDir = hDir;
                    if (hDir === 'left') {
                        // Place H to the left of the atom symbol
                        hx = x - textWidth / 2 - (atom.charge !== 0 ? 10 : 2);
                        hy = y + FONT_SIZE * 0.35;
                        hAnchor = 'end';
                    } else if (hDir === 'up') {
                        hx = x;
                        hy = y - FONT_SIZE * 0.6;
                        hAnchor = 'middle';
                    } else if (hDir === 'down') {
                        hx = x;
                        hy = y + FONT_SIZE * 1.2;
                        hAnchor = 'middle';
                    } else {
                        // Default: right
                        hx = x + textWidth / 2 + (atom.charge !== 0 ? 10 : 2);
                        hy = y + FONT_SIZE * 0.35;
                        hAnchor = 'start';
                    }

                    // White background behind H label
                    if (hDir === 'left' || hDir === 'right') {
                        var bgX = hDir === 'right' ? hx : hx - hTextW;
                        this.atomLayer.appendChild(this._rect(bgX - 1, y - FONT_SIZE / 2 - 2,
                            hTextW + 2, FONT_SIZE + 4, 'var(--color-bg, white)', 'none'));
                    }

                    var hLabel = this._text(hx, hy, hStr + hCountStr, 'currentColor', HYDROGEN_FONT_SIZE * detail);
                    if (hAnchor !== 'middle') hLabel.setAttribute('text-anchor', hAnchor);
                    this.atomLayer.appendChild(hLabel);
                }
            }

            // Isotope
            if (atom.isotope > 0) {
                var isoLabel = this._text(x - textWidth / 2 - 4, y - FONT_SIZE * 0.2, '' + atom.isotope, elemColor, 9);
                isoLabel.setAttribute('text-anchor', 'end');
                this.atomLayer.appendChild(isoLabel);
            }
        }

        // Atom-atom mapping number — larger teal label below the atom, or in
        // the widest free gap when its H label or a bond is below it (an OH
        // whose H sits underneath used to read "O:3").
        if (this.showMapNumbers && atom.mapNumber > 0) {
            var isMapHL = atom.mapHighlighted && atom.highlighted;
            var mapFS = isMapHL ? MAP_FONT_SIZE + 2 : MAP_FONT_SIZE;
            // Background pill for readability
            var mapText = '' + atom.mapNumber;
            var mapW = mapText.length * mapFS * 0.65 + 6;
            var mapX = x;
            var mapY = y + FONT_SIZE + 6;
            var mapAngle = Renderer.mapNumberAngle(mol, atom, showLabel ? hLabelDir : null);
            if (mapAngle !== Math.PI / 2) {
                // Same distance as below, on an ellipse that clears the symbol.
                var mapDown = FONT_SIZE + 6 - mapFS * 0.2 + 2;      // pill centre when below
                var mapSide = (showLabel ? this._estimateTextWidth(displaySym) / 2 + labelPad : 4) + mapW / 2 + 2;
                mapX = x + Math.cos(mapAngle) * mapSide;
                mapY = y + Math.sin(mapAngle) * mapDown + (FONT_SIZE + 6 - mapDown);
            }
            var pillColor = isMapHL ? SELECT_COLOR : 'var(--color-bg, white)';
            var mapBg = this._rect(mapX - mapW / 2, mapY - mapFS * 0.7,
                mapW, mapFS + 4, pillColor, 'none');
            mapBg.style.opacity = isMapHL ? '0.2' : '0.85';
            mapBg.setAttribute('rx', '3');
            mapBg.setAttribute('ry', '3');
            this.atomLayer.appendChild(mapBg);
            var mapLabel = this._text(mapX, mapY + mapFS * 0.3, mapText, MAP_COLOR, mapFS, 'bold');
            mapLabel.setAttribute('font-family', FONT_MONO);
            this.atomLayer.appendChild(mapLabel);
        }

        // MCS mapping number — orange label above the atom
        if (this.showMapNumbers && atom.mcsMapNumber > 0) {
            var mcsFS = MAP_FONT_SIZE;
            var mcsY = y - FONT_SIZE - 2;
            var mcsText = '' + atom.mcsMapNumber;
            var mcsW = mcsText.length * mcsFS * 0.65 + 6;
            var mcsBg = this._rect(x - mcsW / 2, mcsY - mcsFS * 0.7,
                mcsW, mcsFS + 4, '#99f6e4', 'none');
            mcsBg.style.opacity = '0.7';
            mcsBg.setAttribute('rx', '3');
            mcsBg.setAttribute('ry', '3');
            this.atomLayer.appendChild(mcsBg);
            var mcsLabel = this._text(x, mcsY + mcsFS * 0.3, mcsText, '#0f766e', mcsFS, 'bold');
            mcsLabel.setAttribute('font-family', FONT_MONO);
            this.atomLayer.appendChild(mcsLabel);
        }

        // Hit target
        var hit = this._circle(x, y, 14, 'transparent', 'none');
        hit.setAttribute('data-atom-id', atom.id);
        hit.style.cursor = 'pointer';
        this.overlayLayer.appendChild(hit);
    };

    /**
     * Determine the best direction for placing implicit H labels.
     * Looks at bond directions to find the most open side.
     * Returns 'right', 'left', 'up', or 'down'.
     */
    Renderer.prototype._hydrogenDirection = function(atom, mol) {
        return Molecule.hydrogenLabelSide(mol, atom);
    };

    /**
     * Direction (radians, screen axes: y down) for an atom's map number;
     * see Molecule.mapNumberAngle. Shared with ImageExport so SVG exports
     * place map numbers the same way.
     */
    Renderer.mapNumberAngle = function(mol, atom, hLabelDir) {
        return Molecule.mapNumberAngle(mol, atom, hLabelDir);
    };

    Renderer.prototype._labelRadius = function(atom) {
        if (atom.symbol === 'C' && atom.charge === 0 && atom.isotope === 0 && this.molecule.degree(atom.id) > 0) return 0;
        if (this._mcStars && this._mcStars[atom.id]) return 0;
        var sym = Molecule.displaySymbol ? Molecule.displaySymbol(atom) : atom.symbol;
        return this._estimateTextWidth(sym) / 2 + LABEL_PAD * detailScale(this);
    };

    // R-group member attachment point: a short bond ending in a wavy line,
    // numbered 1 or 2, drawn where the atom has most room.
    Renderer.prototype._drawAttachmentPoints = function(atom, x, y, startR) {
        var st = this.style || Molecule.DRAW_STYLE, R_GROUP_COLOR = st.rgroup;
        var ap = atom.attachPoint;
        var which = ap === 3 ? [1, 2] : [ap];
        var angles = this.molecule.freeAngles(atom.id, which.length);
        var len = BOND_LENGTH * 0.55 * this.scale;
        for (var i = 0; i < which.length; i++) {
            var ang = angles[i];
            var cx = Math.cos(ang), cy = Math.sin(ang);
            var sx = x + cx * startR, sy = y + cy * startR;
            var ex = x + cx * (startR + len), ey = y + cy * (startR + len);
            var g = document.createElementNS('http://www.w3.org/2000/svg', 'g');
            g.setAttribute('class', 'bime-attach-point');
            g.setAttribute('data-attach-point', String(which[i]));
            g.appendChild(this._line(sx, sy, ex, ey, 'currentColor', 1.6));
            // Wavy line across the bond end.
            var px = -cy, py = cx, w = 7, d = '';
            for (var k = 0; k <= 4; k++) {
                var t = (k / 4) * 2 - 1;
                var off = (k % 2 === 0 ? 1 : -1) * 2.2;
                var qx = ex + px * w * t + cx * off, qy = ey + py * w * t + cy * off;
                d += (k === 0 ? 'M' : 'L') + qx.toFixed(1) + ' ' + qy.toFixed(1) + ' ';
            }
            var wave = document.createElementNS('http://www.w3.org/2000/svg', 'path');
            wave.setAttribute('d', d.trim());
            wave.setAttribute('fill', 'none');
            wave.setAttribute('stroke', 'currentColor');
            wave.setAttribute('stroke-width', '1.4');
            wave.setAttribute('stroke-linejoin', 'round');
            g.appendChild(wave);
            var num = this._text(ex + cx * 9, ey + cy * 9 + 3.5, String(which[i]), R_GROUP_COLOR, 10, 'bold');
            g.appendChild(num);
            this.atomLayer.appendChild(g);
        }
    };

    Renderer.prototype._drawRgroupMembers = function(mol) {
        var st = this.style || Molecule.DRAW_STYLE, R_GROUP_COLOR = st.rgroup;
        var defs = mol.rgroupDefinitions();
        for (var n in defs) {
            if (!defs.hasOwnProperty(n)) continue;
            for (var i = 0; i < defs[n].length; i++) {
                var ids = defs[n][i];
                var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
                for (var k = 0; k < ids.length; k++) {
                    var a = mol.getAtom(ids[k]);
                    var sx = this._tx(a.x), sy = this._ty(a.y);
                    if (sx < minX) minX = sx; if (sx > maxX) maxX = sx;
                    if (sy < minY) minY = sy; if (sy > maxY) maxY = sy;
                }
                var pad = 16;
                var box = this._rect(minX - pad, minY - pad, maxX - minX + 2 * pad, maxY - minY + 2 * pad, 'none', R_GROUP_COLOR);
                box.setAttribute('stroke-dasharray', '4,3');
                box.setAttribute('rx', '6');
                box.setAttribute('class', 'bime-rgroup-member');
                box.style.opacity = '0.7';
                this.bgLayer.appendChild(box);
                var lbl = this._text(minX - pad - 4, (minY + maxY) / 2 + 4, 'R' + n + ' =', R_GROUP_COLOR, 12, 'bold');
                lbl.setAttribute('text-anchor', 'end');
                this.atomLayer.appendChild(lbl);
            }
        }
    };

    // Free-text notes: drawn where they were placed, in molecule space.
    Renderer.prototype._drawNotes = function(mol) {
        var st = this.style || Molecule.DRAW_STYLE, NOTE_FONT_SIZE = styleSize(st, 'noteFontSize');
        for (var i = 0; i < mol.notes.length; i++) {
            var n = mol.notes[i];
            if (!n || !n.text) continue;
            var nx = this._tx(n.x), ny = this._ty(n.y);
            var w = n.text.length * NOTE_FONT_SIZE * 0.55 + 10;
            var h = NOTE_FONT_SIZE + 8;
            // Same pill as the molecule name, so notes read on any canvas.
            var bg = this._rect(nx - 5, ny - NOTE_FONT_SIZE - 2, w, h, 'rgba(255,255,255,0.85)', 'none');
            bg.setAttribute('rx', '3');
            bg.setAttribute('ry', '3');
            this.overlayLayer.appendChild(bg);
            var t = this._text(nx, ny, n.text, 'currentColor', NOTE_FONT_SIZE);
            t.setAttribute('text-anchor', 'start');
            t.setAttribute('class', 'bime-note');
            t.setAttribute('font-style', 'italic');
            this.overlayLayer.appendChild(t);
            var hit = this._rect(nx - 5, ny - NOTE_FONT_SIZE - 2, w, h, 'transparent', 'none');
            hit.setAttribute('data-note-id', n.id);
            this.overlayLayer.appendChild(hit);
        }
    };

    // The note under a point given in molecule coordinates, or null.
    Renderer.prototype.noteAt = function(mx, my) {
        var st = this.style || Molecule.DRAW_STYLE, NOTE_FONT_SIZE = styleSize(st, 'noteFontSize');
        var mol = this.molecule;
        if (!mol || !mol.notes) return null;
        var sx = this._tx(mx), sy = this._ty(my);
        for (var i = mol.notes.length - 1; i >= 0; i--) {
            var n = mol.notes[i];
            var nx = this._tx(n.x), ny = this._ty(n.y);
            var w = (n.text || '').length * NOTE_FONT_SIZE * 0.55 + 10;
            if (sx >= nx - 5 && sx <= nx - 5 + w && sy >= ny - NOTE_FONT_SIZE - 2 && sy <= ny + 6) return n;
        }
        return null;
    };

    // =========================================================================
    // Reaction arrow (forward >> and retrosynthetic =>)
    // =========================================================================
    Renderer.prototype._drawReactionArrow = function(arrow, layer) {
        layer = layer || this.overlayLayer;
        var x1 = this._tx(arrow.x1), y1 = this._ty(arrow.y1);
        var x2 = this._tx(arrow.x2), y2 = this._ty(arrow.y2);
        var isRetro = (arrow.type === 'retro');
        var arrowColor = (this.style && this.style.bond) || 'currentColor';

        var dx = x2 - x1, dy = y2 - y1;
        var len = Math.sqrt(dx * dx + dy * dy);
        if (len < 1) return;
        var nx = dx / len, ny = dy / len;
        var px = -ny, py = nx;
        var hs = ARROW_HEAD_SIZE;

        if (isRetro) {
            // ---- Retrosynthetic arrow: open (hollow) arrowhead, no tail ----
            // Shaft line (stops short of head so it doesn't poke through)
            var shaftEnd = len - hs;
            var sx2 = x1 + nx * shaftEnd, sy2 = y1 + ny * shaftEnd;
            var shaft = this._line(x1, y1, sx2, sy2, arrowColor, ARROW_STROKE_WIDTH);
            layer.appendChild(shaft);

            // Open arrowhead (two lines forming a V)
            var hw = hs * 0.5; // half-width
            var tipX = x2, tipY = y2;
            var wing1X = tipX - nx * hs + px * hw;
            var wing1Y = tipY - ny * hs + py * hw;
            var wing2X = tipX - nx * hs - px * hw;
            var wing2Y = tipY - ny * hs - py * hw;

            var headLine1 = this._line(wing1X, wing1Y, tipX, tipY, arrowColor, ARROW_STROKE_WIDTH);
            var headLine2 = this._line(wing2X, wing2Y, tipX, tipY, arrowColor, ARROW_STROKE_WIDTH);
            layer.appendChild(headLine1);
            layer.appendChild(headLine2);
        } else {
            // ---- Forward arrow: solid filled triangular arrowhead ----
            // Shaft line (stops at base of arrowhead)
            var shaftEnd = len - hs * 0.85;
            var sx2 = x1 + nx * shaftEnd, sy2 = y1 + ny * shaftEnd;
            var shaft = this._line(x1, y1, sx2, sy2, arrowColor, ARROW_STROKE_WIDTH);
            layer.appendChild(shaft);

            // Filled triangular arrowhead
            var hw = hs * 0.45; // half-width
            var tipX = x2, tipY = y2;
            var baseX = tipX - nx * hs, baseY = tipY - ny * hs;
            var points = tipX + ',' + tipY + ' ' +
                (baseX + px * hw) + ',' + (baseY + py * hw) + ' ' +
                (baseX - px * hw) + ',' + (baseY - py * hw);
            var head = document.createElementNS('http://www.w3.org/2000/svg', 'polygon');
            head.setAttribute('points', points);
            head.setAttribute('fill', arrowColor);
            head.setAttribute('stroke', arrowColor);
            head.setAttribute('stroke-width', '0.5');
            head.setAttribute('stroke-linejoin', 'round');
            layer.appendChild(head);
        }

        // ---- Conditions text above arrow (if provided) ----
        if (arrow.conditions) {
            var midX = (x1 + x2) / 2;
            var midY = (y1 + y2) / 2 - 12;
            var condLabel = this._text(midX, midY, arrow.conditions, '#666', 10);
            condLabel.setAttribute('font-style', 'italic');
            layer.appendChild(condLabel);
        }
    };

    // =========================================================================
    // "+" sign between multi-component reactants / products
    // =========================================================================
    Renderer.prototype._drawPlusSign = function(pos) {
        var st = this.style || Molecule.DRAW_STYLE, PLUS_COLOR = st.plus;
        var x = this._tx(pos.x);
        var y = this._ty(pos.y);
        var plusLabel = this._text(x, y + PLUS_FONT_SIZE * 0.35, '+', PLUS_COLOR, PLUS_FONT_SIZE, 'bold');
        this.overlayLayer.appendChild(plusLabel);
    };

    // =========================================================================
    // CIP stereochemistry label rendering
    // =========================================================================

    /**
     * Draw CIP labels: (R)/(S) near stereocentres, (E)/(Z) near double bonds.
     * Labels are rendered in small italic grey text on the overlay layer.
     */
    Renderer.prototype._drawCipLabels = function(mol, showRS, showEZ) {
        var st = this.style || Molecule.DRAW_STYLE, CIP_COLOR = st.cip, FONT_FAMILY = styleFont(st);
        var i, atom, bond, x, y, label;
        if (showRS === undefined) showRS = true;
        if (showEZ === undefined) showEZ = true;

        // R/S labels at stereocentres
        for (i = 0; i < mol.atoms.length; i++) {
            atom = mol.atoms[i];
            if (!atom.cipLabel || !showRS) continue;

            x = this._tx(atom.x);
            y = this._ty(atom.y);

            // Position label slightly below and to the right of the atom
            var offsetX = 10;
            var offsetY = -10;

            label = this._text(x + offsetX, y + offsetY, '(' + atom.cipLabel + ')',
                CIP_COLOR, CIP_FONT_SIZE);
            label.setAttribute('font-style', 'italic');
            label.setAttribute('text-anchor', 'start');
            label.setAttribute('font-family', FONT_FAMILY);
            this.overlayLayer.appendChild(label);
        }

        // E/Z labels at double bonds
        for (i = 0; i < mol.bonds.length; i++) {
            bond = mol.bonds[i];
            if (!bond.cipLabel || !showEZ) continue;

            var a1 = mol.getAtom(bond.atom1);
            var a2 = mol.getAtom(bond.atom2);
            if (!a1 || !a2) continue;

            // Position label at the midpoint of the bond, offset perpendicular
            var mx = this._tx((a1.x + a2.x) / 2);
            var my = this._ty((a1.y + a2.y) / 2);

            // Offset perpendicular to the bond
            var dx = a2.x - a1.x;
            var dy = a2.y - a1.y;
            var len = Math.sqrt(dx * dx + dy * dy);
            if (len > 0) {
                var perpX = -dy / len * 10 * this.scale;
                var perpY = dx / len * 10 * this.scale;
                mx += perpX;
                my += perpY;
            }

            label = this._text(mx, my, '(' + bond.cipLabel + ')',
                CIP_COLOR, CIP_FONT_SIZE);
            label.setAttribute('font-style', 'italic');
            label.setAttribute('font-family', FONT_FAMILY);
            this.overlayLayer.appendChild(label);
        }
    };

    // =========================================================================
    // Atom-atom mapping connection lines
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Draw dashed teal bezier curves connecting atoms that share a highlighted
     * mapNumber across the reaction (e.g., reactant atom :1 <-> product atom :1).
     * Only renders when at least two atoms with the same mapNumber are highlighted.
     */
    Renderer.prototype._drawMapConnections = function(mol) {
        var st = this.style || Molecule.DRAW_STYLE, SELECT_COLOR = st.selection;
        if (!mol || !mol.reactionArrow) return;

        // Group highlighted map-atoms by their mapNumber
        var mapGroups = {};
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            if (a.mapHighlighted && a.highlighted && a.mapNumber > 0) {
                if (!mapGroups[a.mapNumber]) mapGroups[a.mapNumber] = [];
                mapGroups[a.mapNumber].push(a);
            }
        }

        // Draw curved dashed connections for each map group with 2+ atoms
        for (var mn in mapGroups) {
            if (!mapGroups.hasOwnProperty(mn)) continue;
            var atoms = mapGroups[mn];
            if (atoms.length < 2) continue;

            // Connect each pair (usually just 2 — one reactant, one product)
            for (var j = 0; j < atoms.length - 1; j++) {
                for (var k = j + 1; k < atoms.length; k++) {
                    var a1 = atoms[j], a2 = atoms[k];
                    var x1 = this._tx(a1.x), y1 = this._ty(a1.y);
                    var x2 = this._tx(a2.x), y2 = this._ty(a2.y);

                    // Bezier control point: arch upward over the reaction arrow
                    var midX = (x1 + x2) / 2;
                    var midY = (y1 + y2) / 2;
                    var dist = Math.sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
                    var archHeight = Math.max(30, dist * 0.3);
                    // Arch above the midpoint (negative Y = upward in SVG)
                    var cpY = midY - archHeight;

                    var path = document.createElementNS('http://www.w3.org/2000/svg', 'path');
                    path.setAttribute('d', 'M' + x1 + ',' + y1 +
                        ' Q' + midX + ',' + cpY + ' ' + x2 + ',' + y2);
                    path.setAttribute('fill', 'none');
                    path.setAttribute('stroke', SELECT_COLOR);
                    path.setAttribute('stroke-width', '1.5');
                    path.setAttribute('stroke-dasharray', '5,3');
                    path.setAttribute('stroke-linecap', 'round');
                    path.style.opacity = '0.6';
                    this.overlayLayer.appendChild(path);
                }
            }
        }
    };

    // =========================================================================
    // v2.0.29: Curly electron-flow arrows (mechanism electron-flow annotations)
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Draw all curly arrows on the molecule into the overlay layer. Each
     * arrow is a SVG <g class="bime-curly-arrow" data-arrow-id="…"> wrapping
     * a Bezier <path> + a head <path>. Coordinates are transformed via
     * _tx/_ty so the arrows pan/zoom with the molecule.
     */
    Renderer.prototype._drawCurlyArrows = function(mol) {
        if (typeof CurlyArrows === 'undefined' || !CurlyArrows.arrowGeometry) { return; }
        var self = this;
        var SVG_NS = 'http://www.w3.org/2000/svg';
        // Transparent-on-error shim: if an arrow references a missing atom
        // (concurrent edit during render), CurlyArrows.arrowGeometry returns
        // null and we skip — never throw mid-render.
        function tx(p) { return { x: self._tx(p.x), y: self._ty(p.y) }; }
        for (var i = 0; i < mol.curlyArrows.length; i++) {
            var arrow = mol.curlyArrows[i];
            var g = CurlyArrows.arrowGeometry(arrow, mol);
            if (!g) { continue; }
            // Project the geometry through the screen transform once.
            var s0 = tx(g.p0), s1 = tx(g.p1), s2 = tx(g.p2);
            var dx = s2.x - s1.x, dy = s2.y - s1.y;
            var tipAngle = Math.atan2(dy, dx);
            var headLen = 9, headHalfWidth = 4;
            // Pull tip back along tangent so the path doesn't overshoot.
            var tipBackX = s2.x - Math.cos(tipAngle) * headLen * 0.5;
            var tipBackY = s2.y - Math.sin(tipAngle) * headLen * 0.5;
            var color = arrow.style === 'single' ? '#0f766e' : '#1d4ed8';
            var strokeWidth = 1.8;
            var group = document.createElementNS(SVG_NS, 'g');
            group.setAttribute('class', 'bime-curly-arrow');
            group.setAttribute('data-arrow-id', arrow.id);
            group.setAttribute('data-style', arrow.style);
            // Bezier shaft.
            var shaft = document.createElementNS(SVG_NS, 'path');
            shaft.setAttribute('d', 'M ' + s0.x + ' ' + s0.y +
                                    ' Q ' + s1.x + ' ' + s1.y +
                                    ' ' + tipBackX + ' ' + tipBackY);
            shaft.setAttribute('stroke', color);
            shaft.setAttribute('stroke-width', String(strokeWidth));
            shaft.setAttribute('fill', 'none');
            shaft.setAttribute('stroke-linecap', 'round');
            group.appendChild(shaft);
            // Arrowhead.
            var head = document.createElementNS(SVG_NS, 'path');
            var backAngle = tipAngle + Math.PI;
            var bx = s2.x + Math.cos(backAngle) * headLen;
            var by = s2.y + Math.sin(backAngle) * headLen;
            var perpAngle = tipAngle + Math.PI / 2;
            var pdx = Math.cos(perpAngle) * headHalfWidth;
            var pdy = Math.sin(perpAngle) * headHalfWidth;
            if (arrow.style === 'single') {
                // Half-barb (one stroke from tip to left flank only).
                head.setAttribute('d', 'M ' + s2.x + ' ' + s2.y +
                                        ' L ' + (bx + pdx) + ' ' + (by + pdy));
                head.setAttribute('stroke', color);
                head.setAttribute('stroke-width', String(strokeWidth));
                head.setAttribute('fill', 'none');
                head.setAttribute('stroke-linecap', 'round');
            } else {
                // Filled triangle (electron-pair).
                head.setAttribute('d', 'M ' + s2.x + ' ' + s2.y +
                                        ' L ' + (bx + pdx) + ' ' + (by + pdy) +
                                        ' L ' + (bx - pdx) + ' ' + (by - pdy) + ' Z');
                head.setAttribute('fill', color);
                head.setAttribute('stroke', color);
                head.setAttribute('stroke-width', '0.5');
                head.setAttribute('stroke-linejoin', 'round');
            }
            group.appendChild(head);
            this.overlayLayer.appendChild(group);
        }
    };

    // =========================================================================
    // Molecule name rendering
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    var MOL_NAME_FONT_SIZE = 14;
    // Both the atom labels and the name use unscaled screen pixels.
    function nameOffset(style) {
        return 2 * styleSize(style, 'fontSize') + styleSize(style, 'titleFontSize') / 2;
    }

    /**
     * Draw the molecule name centred below the structure bounding box.
     * Renders a semi-transparent white pill background behind the text
     * for readability, then bold text in the configured colour.
     */
    Renderer.prototype._drawMolName = function(mol) {
        var st = this.style || Molecule.DRAW_STYLE, MOL_NAME_FONT_SIZE = styleSize(st, 'titleFontSize');
        var bounds = mol.getBounds();
        // Centre x of the molecule in screen coords
        var cx = this._tx(bounds.x + bounds.w / 2);
        // Bottom of molecule + padding in screen coords
        var bottomY = this._ty(bounds.y + bounds.h) + nameOffset(st);
        var nameText = mol.name;

        // Estimate text width for background pill
        var textW = nameText.length * MOL_NAME_FONT_SIZE * 0.55;
        var pillW = textW + 16;
        var pillH = MOL_NAME_FONT_SIZE + 8;

        // Semi-transparent white pill background
        var bg = this._rect(cx - pillW / 2, bottomY - pillH / 2,
            pillW, pillH, 'rgba(255,255,255,0.85)', 'none');
        bg.setAttribute('rx', '4');
        bg.setAttribute('ry', '4');
        this.overlayLayer.appendChild(bg);

        // Name text
        var label = this._text(cx, bottomY + MOL_NAME_FONT_SIZE * 0.35,
            nameText, 'currentColor', MOL_NAME_FONT_SIZE, 'bold');
        label.setAttribute('class', 'bime-mol-name');
        this.overlayLayer.appendChild(label);
    };

    /**
     * Return the screen-space bounding box of the rendered molecule name.
     * Used by MolEditor for hit-testing double-click-to-edit on the name.
     * Returns { x, y, w, h } or null if name is not shown.
     */
    Renderer.prototype.getMolNameBounds = function() {
        var st = this.style || Molecule.DRAW_STYLE, MOL_NAME_FONT_SIZE = styleSize(st, 'titleFontSize');
        if (!this.showMolName || !this.molecule || !this.molecule.name) return null;
        var bounds = this.molecule.getBounds();
        var cx = this._tx(bounds.x + bounds.w / 2);
        var bottomY = this._ty(bounds.y + bounds.h) + nameOffset(st);
        var textW = this.molecule.name.length * MOL_NAME_FONT_SIZE * 0.55;
        var pillW = textW + 16;
        var pillH = MOL_NAME_FONT_SIZE + 8;
        return { x: cx - pillW / 2, y: bottomY - pillH / 2, w: pillW, h: pillH };
    };

    // =========================================================================
    // Preview elements (for drawing in progress)
    // =========================================================================
    Renderer.prototype.drawPreviewBond = function(x1, y1, x2, y2) {
        var st = this.style || Molecule.DRAW_STYLE, SELECT_COLOR = st.selection;
        this._clear(this.previewLayer);
        this.previewLayer.appendChild(this._line(
            this._tx(x1), this._ty(y1), this._tx(x2), this._ty(y2), SELECT_COLOR, 1.5));
    };

    Renderer.prototype.drawPreviewAtom = function(x, y, symbol) {
        var st = this.style || Molecule.DRAW_STYLE, FONT_SIZE = styleSize(st, 'fontSize'), SELECT_COLOR = st.selection;
        this._clear(this.previewLayer);
        var px = this._tx(x), py = this._ty(y);
        this.previewLayer.appendChild(this._circle(px, py, 12, SELECT_COLOR, 'none', 0.2));
        if (symbol !== 'C') {
            this.previewLayer.appendChild(this._text(px, py + FONT_SIZE * 0.35, symbol, SELECT_COLOR, FONT_SIZE, 'bold'));
        }
    };

    Renderer.prototype.drawPreviewReactionArrow = function(arrow) {
        this._clear(this.previewLayer);
        this._drawReactionArrow(arrow, this.previewLayer);
    };

    Renderer.prototype.clearPreview = function() {
        this._clear(this.previewLayer);
    };

    // =========================================================================
    // Coordinate transforms
    // =========================================================================
    //
    // v2.0.51: the four coordinate methods on this prototype (`_tx`, `_ty`,
    // `screenToMol`, `centerMolecule`) consume the v2.0.48 `canvasView()`
    // adapter where it doesn't cost a hot-path allocation. `_tx`/`_ty` are
    // called O(atoms + bonds + annotations) times per render and are kept
    // as inline math; they implement the SAME equation as
    // `CanvasView.worldToScreen(canvasView(), x, y)` by construction
    // (proof in the comment block on `canvasView` below).
    //
    // `screenToMol` (called once per pointer event) and `centerMolecule`
    // (called once on load / "fit" / reaction layout) defer the
    // screen→world and fit-rect arithmetic to `CanvasView.screenToWorld`
    // and `CanvasView.fit`, so the same numerical edge cases are handled
    // by the shared module instead of being duplicated here.
    //
    // The Renderer's storage convention is UNCHANGED: offset is still in
    // WORLD coordinates (`screen = (world + offsetWorld) * scale`). The
    // v2.0.48 adapter layer (`canvasView()` / `applyCanvasView(view)`)
    // converts to/from CanvasView's SCREEN-offset convention on demand.
    Renderer.prototype._tx = function(x) { return (x + this.offsetX) * this.scale; };
    Renderer.prototype._ty = function(y) { return (y + this.offsetY) * this.scale; };

    // v2.0.48: CanvasView interop. The molecule renderer stores its
    // offset in WORLD coordinates (screen = (world + offsetWorld) * scale),
    // whereas CanvasView stores offset in SCREEN coordinates
    // (screen = world * scale + offsetScreen). The two conventions are
    // related by: offsetScreen = offsetWorld * scale.
    //
    // Proof that `_tx(x) === CanvasView.worldToScreen(canvasView(), x, _).x`:
    //   _tx(x)                            = (x + offsetWorld) * scale
    //                                     = x * scale + offsetWorld * scale
    //   CanvasView.worldToScreen(.).x     = x * scale + offsetScreen
    //                                     = x * scale + offsetWorld * scale  ✓
    //
    // `canvasView()` snapshots the renderer's view in CanvasView's
    // convention so external callers can consume CanvasView helpers
    // (worldToScreen, screenToWorld, zoom, fit, visibleWorldRect).
    // `applyCanvasView(view)` is the inverse — it sets renderer state
    // from a CanvasView triple.
    Renderer.prototype.canvasView = function() {
        return {
            scale:   this.scale,
            offsetX: this.offsetX * this.scale,
            offsetY: this.offsetY * this.scale
        };
    };

    Renderer.prototype.applyCanvasView = function(view) {
        if (!view || !(view.scale > 0)) { return; }
        this.scale = view.scale;
        this.offsetX = view.offsetX / view.scale;
        this.offsetY = view.offsetY / view.scale;
    };

    // v2.0.51: screen → world via the shared CanvasView module. The
    // viewBox compensation (turning DOM client coords into SVG viewBox
    // coords) is still local to the Renderer because the SVG-specific
    // bounding-rect cache lives here, not in CanvasView. After
    // compensation, the screen→world step is delegated to
    // `CanvasView.screenToWorld(canvasView(), vx, vy)` so the arithmetic
    // is identical to the rest of the editor (pathway canvas et al.).
    Renderer.prototype.screenToMol = function(sx, sy) {
        var frame = (typeof performance !== 'undefined' && performance.now)
            ? Math.floor(performance.now() / 16)
            : Date.now();
        if (!this._screenRectCache || this._screenRectCacheFrame !== frame) {
            this._screenRectCache = this.svg.getBoundingClientRect();
            this._screenRectCacheFrame = frame;
        }
        var rect = this._screenRectCache;
        var rw = rect.width || this.width || 1;
        var rh = rect.height || this.height || 1;
        var vx = (sx - rect.left) / rw * this.width;
        var vy = (sy - rect.top) / rh * this.height;
        // Defer the screen→world step to CanvasView so the shared
        // implementation handles the scale > 0 guard once.
        if (typeof CanvasView !== 'undefined' && CanvasView && CanvasView.screenToWorld) {
            var w = CanvasView.screenToWorld(this.canvasView(), vx, vy);
            if (w) { return w; }
        }
        // Fallback (CanvasView not loaded, e.g. headless Node without
        // the shared module). Keeps the renderer usable when only
        // editor/Renderer.js is loaded.
        return { x: vx / this.scale - this.offsetX, y: vy / this.scale - this.offsetY };
    };

    /** Centre at the current zoom, or fit up to maxScale on import and explicit Fit. */
    Renderer.prototype.centerMolecule = function(maxScale) {
        if (!this.molecule || this.molecule.isEmpty()) return;
        var bounds = this.molecule.getBounds();
        var reaction = this.molecule.reactionArrow;
        var titleSpace = 0;
        if (maxScale > 0 || reaction) {
            var pad = reaction ? BOND_LENGTH : Math.max(28, 2 * styleSize(this.style, 'fontSize'));
            if (this.molecule.name) titleSpace = nameOffset(this.style);
            var sx = (this.width - 2 * pad) / (bounds.w || 1);
            var sy = (this.height - 2 * pad - titleSpace) / (bounds.h || 1);
            this.scale = Math.max(maxScale > 0 ? 0.2 : 0.3, Math.min(sx, sy, maxScale || 1.6));
        }
        var s = this.scale;
        this.applyCanvasView({
            scale: s,
            offsetX: (this.width - bounds.w * s) / 2 - bounds.x * s,
            offsetY: (this.height - titleSpace - bounds.h * s) / 2 - bounds.y * s
        });
        this._fittedView = maxScale > 0 || reaction ? {
            scale: s, x: this.offsetX, y: this.offsetY, limit: maxScale
        } : null;
    };

    // =========================================================================
    // SVG helpers
    // =========================================================================
    Renderer.prototype._clear = function(g) {
        while (g.firstChild) g.removeChild(g.firstChild);
    };

    Renderer.prototype._ringInfoSignature = function(mol) {
        if (!mol) return '';
        var parts = [mol.atoms.length, mol.bonds.length];
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            parts.push(a.id, a.symbol, a.aromatic ? 1 : 0,
                Math.round(a.x * 100), Math.round(a.y * 100));
        }
        for (var j = 0; j < mol.bonds.length; j++) {
            var b = mol.bonds[j];
            parts.push(b.id, b.atom1, b.atom2, b.type, b.stereo || 0);
        }
        return parts.join('|');
    };

    Renderer.prototype._getCachedRingInfo = function(mol) {
        if (typeof Layout === 'undefined' || !Layout.getRingInfo) return [];
        var key = this._ringInfoSignature(mol);
        if (this._ringInfoCacheMol === mol && this._ringInfoCacheKey === key) {
            return this._ringInfoCache || [];
        }
        var info = Layout.getRingInfo(mol);
        this._ringInfoCacheMol = mol;
        this._ringInfoCacheKey = key;
        this._ringInfoCache = info || [];
        return this._ringInfoCache;
    };

    Renderer.prototype._line = function(x1, y1, x2, y2, stroke, width, cap) {
        var l = document.createElementNS('http://www.w3.org/2000/svg', 'line');
        l.setAttribute('x1', x1); l.setAttribute('y1', y1);
        l.setAttribute('x2', x2); l.setAttribute('y2', y2);
        l.setAttribute('stroke', stroke || 'currentColor');
        l.setAttribute('stroke-width', width || 1.5);
        l.setAttribute('stroke-linecap', cap || 'round');
        return l;
    };

    Renderer.prototype._circle = function(cx, cy, r, fill, stroke, opacity) {
        var c = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
        c.setAttribute('cx', cx); c.setAttribute('cy', cy); c.setAttribute('r', r);
        c.setAttribute('fill', fill || 'none');
        c.setAttribute('stroke', stroke || 'none');
        if (opacity !== undefined) c.style.opacity = opacity;
        return c;
    };

    Renderer.prototype._rect = function(x, y, w, h, fill, stroke) {
        var r = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
        r.setAttribute('x', x); r.setAttribute('y', y);
        r.setAttribute('width', w); r.setAttribute('height', h);
        r.setAttribute('fill', fill || 'none');
        r.setAttribute('stroke', stroke || 'none');
        return r;
    };

    Renderer.prototype._text = function(x, y, text, fill, fontSize, weight) {
        var st = this.style || Molecule.DRAW_STYLE, FONT_FAMILY = styleFont(st), FONT_SIZE = styleSize(st, 'fontSize');
        var t = document.createElementNS('http://www.w3.org/2000/svg', 'text');
        t.setAttribute('x', x); t.setAttribute('y', y);
        t.setAttribute('fill', fill || 'currentColor');
        t.setAttribute('font-size', (fontSize || FONT_SIZE) + 'px');
        t.setAttribute('font-family', FONT_FAMILY);
        t.setAttribute('text-anchor', 'middle');
        if (weight) t.setAttribute('font-weight', weight);
        t.textContent = text;
        return t;
    };

    Renderer.prototype._estimateTextWidth = function(text) {
        var st = this.style || Molecule.DRAW_STYLE, FONT_SIZE = styleSize(st, 'fontSize');
        return text.length * FONT_SIZE * 0.6 * detailScale(this);
    };

    Renderer.prototype.getSVGString = function() {
        return this.svg.outerHTML;
    };

    global.Renderer = Renderer;

})(typeof window !== 'undefined' ? window : this);
