/**
 * BIME — Modern SVG Molecule Editor
 * * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * All rights reserved. Licensed under the Apache License, Version 2.0 — see LICENSE.txt
 * If you use BIME, please cite: S. A. Rahman, BIME: BioInception Molecular Editor (2026)
 *
 * Main editor class.
 * Creates an SVG-based drawing canvas with toolbar, tools, and chemical I/O.
 */
(function(global) {
    'use strict';

    var BRAND_COLOR = '#0d9488';
    var MAX_IMPORT_BYTES = 5 * 1024 * 1024;
    var IMPORT_EXTENSIONS = {
        mol: true, sdf: true, rxn: true, smi: true, smiles: true, txt: true
    };

    /** Escape user-controlled strings before inserting into innerHTML. */
    function escapeHTML(s) {
        return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;')
            .replace(/>/g,'&gt;').replace(/"/g,'&quot;').replace(/'/g,'&#39;');
    }

    function validateMolecularImportFile(file, options) {
        options = options || {};
        if (!file) return 'No file selected';
        var maxBytes = options.maxBytes || MAX_IMPORT_BYTES;
        if (typeof file.size === 'number' && file.size > maxBytes) {
            return 'File is too large for local import (max ' +
                Math.round(maxBytes / (1024 * 1024)) + ' MB)';
        }
        var name = String(file.name || '').toLowerCase();
        var ext = name.indexOf('.') >= 0 ? name.split('.').pop() : '';
        if (ext && !IMPORT_EXTENSIONS[ext]) {
            return 'Unsupported molecular file type .' + ext;
        }
        var type = String(file.type || '').toLowerCase();
        if (type && type.indexOf('text/') !== 0 &&
            type.indexOf('chemical/') !== 0 &&
            type !== 'application/sdf' &&
            type !== 'application/octet-stream') {
            return 'Unsupported file MIME type ' + type;
        }
        return '';
    }

    function readMolecularTextFile(file, onload, onerror, options) {
        var err = validateMolecularImportFile(file, options);
        if (err) {
            if (onerror) onerror(new Error(err));
            return false;
        }
        var reader = new FileReader();
        reader.onload = function(ev) {
            var text = ev && ev.target ? ev.target.result : '';
            onload(typeof text === 'string' ? text : String(text || ''));
        };
        reader.onerror = function() {
            if (onerror) onerror(new Error('Could not read file'));
        };
        reader.readAsText(file);
        return true;
    }

    // =========================================================================
    // Toolbar layout — grouped by chemistry category
    // v1.5.2: Each group has a `placement` of 'top' or 'left'. Top-placed
    // groups render in the horizontal toolbar above the canvas (most-used
    // bond/edit/view actions). Left-placed groups render in a vertical
    // icon-only rail beside the canvas (mode-switching tools, reaction,
    // analysis, export). Splitting the bar this way keeps the top row
    // uncluttered. The
    // group order, ids, and items are unchanged so that ToolbarPrefs (the
    // Customize panel) and the (i) info popovers continue to work.
    // =========================================================================
    var TOOLBAR_GROUPS = [
        // v1.7.1: File group with a single prominent "New" button at row 1
        // left — gives users an obvious one-click "start fresh" entry point.
        // Sits before Bonds so it's the leftmost element in the top toolbar.
        {
            id: 'file', label: '', placement: 'top', row: 1,
            items: [
                { id: 'new', label: 'New', icon: 'new', type: 'action',
                  tooltip: 'New molecule — clear the canvas and start fresh' },
                { id: 'open', label: 'Open', icon: 'open', type: 'action',
                  tooltip: 'Open a file — read a MOL, SDF, RXN, SMILES or text file from your computer (max 5 MB)' },
                { id: 'save', label: 'Save', icon: 'save', type: 'action',
                  tooltip: 'Save as — download the drawing as MOL V2000, MOL V3000, RXN, SMILES, SVG or PNG' }
            ]
        },
        {
            id: 'draw', label: 'Draw', placement: 'left',
            items: [
                { id: 'bond',   label: 'Bond',  icon: 'bond',  type: 'tool',
                  tooltip: 'Bond tool — click an atom to extend, or click two atoms to connect them' },
                { id: 'chain',  label: 'Chain', icon: 'chain', type: 'tool',
                  tooltip: 'Chain tool — drag from any point to draw a 120° zigzag carbon chain' },
            ]
        },
        {
            id: 'bonds', label: 'Bonds', placement: 'top', row: 1,
            items: [
                { id: 'single', label: 'Single', icon: 'single', type: 'bond', bondType: 1,
                  tooltip: 'Single bond — set or convert the selected bond to a single bond' },
                { id: 'double', label: 'Double', icon: 'double', type: 'bond', bondType: 2,
                  tooltip: 'Double bond — set or convert the selected bond to a double bond' },
                { id: 'triple', label: 'Triple', icon: 'triple', type: 'bond', bondType: 3,
                  tooltip: 'Triple bond — set or convert the selected bond to a triple bond' },
                { id: 'stereo', label: 'Wedge',  icon: 'stereo', type: 'tool',
                  tooltip: 'Wedge / dash — click a bond to cycle wedge → dash → none (sp³ stereo)' },
            ]
        },
        {
            id: 'charge', label: 'Charge', placement: 'top', row: 1,
            items: [
                { id: 'chargeplus',  label: '+', icon: 'chargeplus', type: 'tool',
                  tooltip: 'Charge + — click an atom to raise its formal charge by one (or press + over an atom)' },
                { id: 'chargeminus', label: '\u2212', icon: 'chargeminus', type: 'tool',
                  tooltip: 'Charge \u2212 — click an atom to lower its formal charge by one (or press - over an atom)' },
            ]
        },
        {
            id: 'rings', label: 'Rings', collapsed: true, placement: 'left',
            items: [
                { id: 'ring3', label: '3',  icon: 'ring3', type: 'ring', size: 3,
                  tooltip: '3-membered ring — drop a regular triangle (cyclopropane) on the canvas' },
                { id: 'ring4', label: '4',  icon: 'ring4', type: 'ring', size: 4,
                  tooltip: '4-membered ring — drop a regular square (cyclobutane) on the canvas' },
                { id: 'ring5', label: '5',  icon: 'ring5', type: 'ring', size: 5,
                  tooltip: '5-membered ring — drop a regular pentagon (cyclopentane / pyrrole) on the canvas' },
                { id: 'ring6', label: '6',  icon: 'ring6', type: 'ring', size: 6,
                  tooltip: '6-membered ring — drop a regular hexagon (benzene / cyclohexane) on the canvas' },
                { id: 'ring7', label: '7',  icon: 'ring7', type: 'ring', size: 7,
                  tooltip: '7-membered ring — drop a regular heptagon (cycloheptane / tropylium) on the canvas' },
            ]
        },
        {
            id: 'markush', label: 'Markush', placement: 'left',
            items: [
                { id: 'rgroup',      label: 'R#',    icon: 'rgroup',      type: 'tool',
                  tooltip: 'R-group — click an atom to make it R1, click again for R2 \u2026 R32 (Shift-click steps back); click empty canvas for a new R1' },
                { id: 'attachpt',    label: 'Attach', icon: 'attachpt',   type: 'tool',
                  tooltip: 'Attachment point — on an R-group member fragment, click an atom to cycle first \u2192 second \u2192 both \u2192 none' },
                { id: 'rgroupdef',   label: 'R def', icon: 'rgroupdef',   type: 'tool',
                  tooltip: 'R-group member — click a fragment to make it a member of R1 (again for the next R number in the drawing, Shift-click to clear); saved as MOL V3000 or RGfile' },
                { id: 'multicentre', label: 'Var',   icon: 'multicentre', type: 'tool',
                  tooltip: 'Position variation — pick the ring atoms a substituent may sit on (or select them first), then click the substituent, or empty canvas for a new one' },
            ]
        },
        {
            id: 'annotate', label: 'Text', placement: 'left',
            items: [
                { id: 'textnote', label: 'Note',  icon: 'textnote', type: 'tool',
                  tooltip: 'Text note — click the canvas to add a note; click a note to edit it, drag it to move it' },
                { id: 'title',    label: 'Title', icon: 'title',    type: 'action',
                  tooltip: 'Title — name the molecule or reaction; the name is saved on the first line of MOL and RXN files and shown in SVG and PNG images' },
            ]
        },
        {
            id: 'edit', label: 'Edit', placement: 'top', row: 2,
            items: [
                { id: 'select', label: 'Select', icon: 'select', type: 'tool',
                  tooltip: 'Select tool — click atoms / bonds, drag a selection to move it, or drag empty canvas to box-select' },
                { id: 'delete', label: 'Delete', icon: 'del',   type: 'tool',
                  tooltip: 'Delete tool — click an atom or bond to remove it (or press Del / Backspace)' },
                { id: 'move',   label: 'Move',   icon: 'movea', type: 'tool',
                  tooltip: 'Move atom or selection — drag a selected atom to move the selected structure' },
                { id: 'panmol', label: 'Pan Mol', icon: 'movea', type: 'tool',
                  tooltip: 'Pan molecule — drag the selected structure, or the entire drawing when nothing is selected' },
                { id: 'undo',   label: 'Undo',   icon: 'undo',  type: 'action',
                  tooltip: 'Undo last edit (Ctrl+Z / Cmd+Z)' },
                { id: 'redo',   label: 'Redo',   icon: 'redo',  type: 'action',
                  tooltip: 'Redo (Ctrl+Shift+Z / Cmd+Shift+Z, or Ctrl+Y)' },
                { id: 'clear',  label: 'Clear',  icon: 'clean', type: 'action',
                  tooltip: 'Clear canvas — remove every atom and bond (undoable with Ctrl+Z)' },
                { id: 'shortcuts', label: 'Shortcuts', icon: 'shortcuts', type: 'action',
                  tooltip: 'Keyboard shortcuts — show the full list (or press ?)' },
            ]
        },
        {
            id: 'view', label: 'View', placement: 'top', row: 2,
            items: [
                { id: 'autolayout', label: 'Clean 2D',  icon: 'autolayout', type: 'action',
                  tooltip: 'Clean 2D layout \u2014 regenerate clear coordinates for rings, chains, and stereo' },
                { id: 'zoomin',     label: 'Zoom +',  icon: 'zoomin',     type: 'action',
                  tooltip: 'Zoom in (or scroll mouse wheel up over the canvas)' },
                { id: 'zoomout',    label: 'Zoom \u2013', icon: 'zoomout',   type: 'action',
                  tooltip: 'Zoom out (or scroll mouse wheel down over the canvas)' },
                { id: 'zoomfit',    label: 'Fit',     icon: 'zoomfit',    type: 'action',
                  tooltip: 'Fit to canvas \u2014 auto-zoom so the whole molecule is visible' },
                { id: 'ciprs',      label: 'R/S',     icon: 'ciprs',      type: 'action',
                  tooltip: 'R / S labels \u2014 assign and display CIP stereochemistry on tetrahedral centres' },
                { id: 'cipez',      label: 'E/Z',     icon: 'cipez',      type: 'action',
                  tooltip: 'E / Z labels \u2014 assign and display CIP stereochemistry on double bonds' },
                { id: 'toggleh',    label: 'H',       icon: 'toggleh',    type: 'action',
                  tooltip: 'Toggle hydrogens \u2014 show or hide explicit H atoms on the drawing' },
                { id: 'togglearo',  label: 'Ar',      icon: 'togglearo',  type: 'action',
                  tooltip: 'Toggle aromaticity display \u2014 switch between Kekul\u00e9 and aromatic-circle rendering' },
            ]
        },
        {
            id: 'reaction', label: 'Reaction', placement: 'left',
            items: [
                { id: 'reaction', label: 'Arrow', icon: 'react', type: 'tool',
                  tooltip: 'Reaction arrow — drag to draw a → arrow between reactants and products' },
                { id: 'mapping',  label: 'Map',   icon: '123',   type: 'tool',
                  tooltip: 'Atom map — click atoms to assign reaction-mapping numbers' },
                { id: 'togglemap', label: 'Map #', icon: '123', type: 'action',
                  tooltip: 'Toggle map numbers — show or hide atom-mapping numbers on the canvas' },
                { id: 'rdtautomap', label: 'Auto-map', icon: 'rdtautomap', type: 'action',
                  tooltip: 'Auto atom-mapping — run RDT to map reactant atoms to product atoms automatically' },
                { id: 'togglecolors', label: 'Colors', icon: 'togglecolors', type: 'action',
                  tooltip: 'Color reaction roles — colour reactants, products, and reagents differently' },
                { id: 'togglepairs', label: 'Pairs', icon: 'togglepairs', type: 'action',
                  tooltip: 'Mapping pairs — highlight matched atoms between reactants and products' },
            ]
        },
        {
            id: 'actions', label: '', placement: 'left',
            items: [
                { id: 'validate', label: 'Validate', icon: 'validate', type: 'action',
                  tooltip: 'Validate molecule — check valence, charges, and Lewis-structure correctness' },
                { id: 'smarts',   label: 'SMARTS',   icon: 'smarts',   type: 'action',
                  tooltip: 'SMARTS query — run a substructure pattern match on the current molecule' },
                { id: 'mcs',      label: 'MCS',      icon: 'smsd',     type: 'action',
                  tooltip: 'MCS — find the Maximum Common Substructure between two drawn molecules' },
                { id: 'simsearch', label: 'Sim',     icon: 'simsearch', type: 'action',
                  tooltip: 'Similarity search — rank library molecules by Tanimoto similarity to the current drawing' },
            ]
        },
        {
            id: 'export', label: 'Export', placement: 'left',
            items: [
                { id: 'name',      label: 'Name',  icon: 'name',    type: 'action',
                  tooltip: 'Look up name — fetch IUPAC / common name for the current molecule' },
                { id: 'exportsvg', label: 'SVG',   icon: 'svg',     type: 'action',
                  tooltip: 'Export SVG — download the drawing as a scalable vector graphic' },
                { id: 'exportpng', label: 'PNG',   icon: 'png',     type: 'action',
                  tooltip: 'Export PNG — download the drawing as a raster image (1×, 2×, or 4× resolution)' },
                { id: 'exportprint', label: 'Print', icon: 'print', type: 'action',
                  tooltip: 'Print-ready SVG — CMYK-safe colours and thicker bonds for journal submission' },
                { id: 'copyclip', label: 'Copy',  icon: 'copy',    type: 'action',
                  tooltip: 'Copy SMILES — copy the canonical SMILES string of the current drawing to your clipboard' },
            ]
        },
        // v1.4.3: Customize toolbar — opens a Customize panel that lets the
        // user show/hide groups + buttons, reorder them, and pick which
        // atom-bar elements appear. Preferences persist to localStorage.
        // Keep it in the bottom-left rail so it stays available without
        // competing with drawing/edit controls in the top toolbar.
        {
            id: 'custom', label: 'Custom', placement: 'left', dock: 'bottom',
            items: [
                { id: 'customize', label: 'Customize', icon: 'customize', type: 'action',
                  tooltip: 'Customize toolbar — show / hide buttons, reorder groups (saved to your browser)' },
            ]
        }
    ];

    var ATOM_BAR = ['C', 'N', 'O', 'S', 'F', 'Cl', 'Br', 'I', 'P', 'H'];

    // Periodic table layout (18-column standard)
    var PTABLE_ROWS = [
        ['H','','','','','','','','','','','','','','','','','He'],
        ['Li','Be','','','','','','','','','','','B','C','N','O','F','Ne'],
        ['Na','Mg','','','','','','','','','','','Al','Si','P','S','Cl','Ar'],
        ['K','Ca','Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge','As','Se','Br','Kr'],
        ['Rb','Sr','','','','','','','','','','','In','Sn','Sb','Te','I','Xe'],
        ['Cs','Ba','','','','','','','','','','','','Pb','Bi','','','Rn']
    ];

    // Element colours for the periodic table popup (chemistry-standard CPK-like)
    var PTABLE_COLORS = {
        'H':'#333333','He':'#d9ffff','Li':'#cc80ff','Be':'#c2ff00',
        'B':'#f59e0b','C':'#333333','N':'#2563eb','O':'#dc2626',
        'F':'#16a34a','Ne':'#b3e3f5','Na':'#ab5cf2','Mg':'#8aff00',
        'Al':'#bfa6a6','Si':'#64748b','P':'#ea580c','S':'#ca8a04',
        'Cl':'#16a34a','Ar':'#80d1e3','K':'#8f40d4','Ca':'#3dff00',
        'Sc':'#e6e6e6','Ti':'#bfc2c7','V':'#a6a6ab','Cr':'#8a99c7',
        'Mn':'#9c7ac7','Fe':'#e06633','Co':'#f09050','Ni':'#50d050',
        'Cu':'#c88033','Zn':'#7d80b0','Ga':'#c28f8f','Ge':'#668f8f',
        'As':'#bd93f9','Se':'#ca8a04','Br':'#9333ea','Kr':'#5cb8d1',
        'Rb':'#702eb0','Sr':'#00ff00','In':'#a67573','Sn':'#668080',
        'Sb':'#9e63b5','Te':'#ca8a04','I':'#7c3aed','Xe':'#429eb0',
        'Cs':'#57178f','Ba':'#00c900','Pb':'#575961','Bi':'#9e4fb5',
        'Rn':'#428296'
    };

    // Fragment abbreviations for the Fg popup
    var FRAGMENT_LIST = [
        { label: 'Me', smiles: 'C', name: 'Methyl' },
        { label: 'Et', smiles: 'CC', name: 'Ethyl' },
        { label: 'iPr', smiles: 'CC(C)', name: 'Isopropyl' },
        { label: 'tBu', smiles: 'CC(C)(C)', name: 'tert-Butyl' },
        { label: 'Ph', smiles: 'c1ccccc1', name: 'Phenyl' },
        { label: 'Bn', smiles: 'Cc1ccccc1', name: 'Benzyl' },
        { label: 'Ac', smiles: 'CC(=O)', name: 'Acetyl' },
        { label: 'Boc', smiles: 'CC(C)(C)OC(=O)', name: 'tert-Butoxycarbonyl' },
        { label: 'Cbz', smiles: 'O=C(O)Cc1ccccc1', name: 'Benzyloxycarbonyl' },
        { label: 'Ts', smiles: 'Cc1ccc(S(=O)(=O))cc1', name: 'Tosyl' },
        { label: 'Ms', smiles: 'CS(=O)(=O)', name: 'Mesyl' },
        { label: 'Tf', smiles: 'FC(F)(F)S(=O)(=O)', name: 'Triflyl' },
        { label: 'OMe', smiles: 'CO', name: 'Methoxy' },
        { label: 'OEt', smiles: 'CCO', name: 'Ethoxy' },
        { label: 'NH2', smiles: 'N', name: 'Amino' },
        { label: 'NO2', smiles: '[N+](=O)[O-]', name: 'Nitro' },
        { label: 'COOH', smiles: 'C(=O)O', name: 'Carboxyl' },
        { label: 'CHO', smiles: 'C=O', name: 'Aldehyde' },
        { label: 'CN', smiles: 'C#N', name: 'Cyano' },
        { label: 'SO3H', smiles: 'S(=O)(=O)O', name: 'Sulfonic acid' }
    ];

    // =========================================================================
    // MolEditor constructor
    // =========================================================================
    function MolEditor(containerId, width, height, params) {
        params = params || {};
        this._containerId = containerId;
        this._container = typeof containerId === 'string' ? document.getElementById(containerId) : containerId;
        if (!this._container) throw new Error('BIME: container "' + containerId + '" not found');

        this._width = width || '100%';
        this._height = height || '400px';
        this._options = {};
        this._callbacks = {};
        this._currentTool = null;
        this._currentElement = 'C';
        this._stickyMapNumber = 0;
        this._nameRequestSeq = 0;

        // Data
        this.molecule = new Molecule();
        this.history = new EditorHistory();

        // Parse params
        if (params.options) this._parseOptions(params.options);
        this._toolbarPrefs = (typeof ToolbarPrefs !== 'undefined') ? ToolbarPrefs.load() : null;

        // Build UI
        this._buildUI();

        // Add right-click/context menu on the Name toolbar button for editing
        var nameBtn = this._toolbarButtons['name'];
        if (nameBtn) {
            var self2 = this;
            nameBtn.addEventListener('contextmenu', function(e) {
                e.preventDefault();
                self2._editMolNameInline();
            });
        }

        // Create renderer
        var drawW = this._drawArea.clientWidth || 500;
        var drawH = this._drawArea.clientHeight || 380;
        this.renderer = new Renderer(this._drawArea, drawW, drawH);
        if (params.style) this.renderer.setStyle(params.style);
        this.renderer.setMolecule(this.molecule);

        // Center the view
        this.renderer.offsetX = drawW / 2;
        this.renderer.offsetY = drawH / 2;

        // v1.6.2: Default tool is Select. A first-time user landing on an
        // empty canvas should be able to look around without accidentally
        // drawing bonds; a user who has just loaded a SMILES via the Quick-Load
        // pills should be able to inspect/pan the structure before drawing.
        // Switch to Bond / Single / Double / Triple by clicking the
        // explicit tool button when ready to draw.
        this._setTool('select');

        // Bind mouse events
        this._bindEvents();

        // Load initial structure if provided
        if (params.smiles) {
            this.readGenericMolecularInput(params.smiles);
        } else if (params.mol) {
            this.readGenericMolecularInput(params.mol);
        } else if (params.jme) {
            this.readGenericMolecularInput(params.jme);
        }

        // Apply options
        if (params.options) this.options(params.options);

        this.render();
        // v2.3.7 (P1-6): seed the draw-canvas accessible name from the initial
        // molecule (empty, or a deep-linked structure) so the first focus already
        // announces the real state, not the static "empty canvas" placeholder.
        this._updateCanvasDescription();
    }

    // =========================================================================
    // UI Construction
    // =========================================================================
    MolEditor.prototype._buildUI = function() {
        this._container.innerHTML = '';
        this._container.style.position = 'relative';
        this._container.style.width = this._width;
        this._container.style.height = this._height;
        this._container.style.display = 'flex';
        this._container.style.flexDirection = 'column';
        this._container.style.border = '1px solid var(--color-border, #e2e8f0)';
        this._container.style.borderRadius = '8px';
        this._container.style.overflow = 'hidden';
        this._container.style.fontFamily = '-apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif';
        this._container.style.touchAction = 'none';
        this._container.style.webkitTouchCallout = 'none';
        this._container.style.webkitUserSelect = 'none';
        this._container.style.maxWidth = '100%';

        // Inject scoped CSS for responsive behaviour and toolbar styling
        this._injectStyles();

        // v1.6.3: Two-axis toolbar arranged in a 2×2 grid.
        //   Row 1: [Bonds]  [Atom bar]      ← "what to draw"
        //   Row 2: [Edit]   [View]          ← "what to do"
        // Plus a left vertical rail for mode-y tools (Draw, Rings,
        // Reaction, Analysis, Export), with Custom docked at the bottom-left.
        // The atom bar lives in row 1 so it sits visually adjacent to the
        // bond-type pickers — bonds connect atoms, so they belong on the
        // same row. Edit operations sit below in row 2 since they're applied
        // to existing structure.
        // Each group declares row: 1 or row: 2 in TOOLBAR_GROUPS; legacy
        // groups missing the field default to row 1 for backward compat.

        // ---------- Top toolbar area: row 1 (top) + row 2 (bottom) ----------
        var toolbarArea = document.createElement('div');
        toolbarArea.className = 'bime-toolbar-area';
        toolbarArea.style.cssText = 'display:flex;flex-direction:column;background:var(--color-surface,#f8fafc);border-bottom:1px solid var(--color-border,#e2e8f0);flex-shrink:0;';

        // Row 1: atom bar + bond-type pickers. Atoms come first because
        // choosing "what to draw" is the most common first action.
        var row1 = document.createElement('div');
        row1.className = 'bime-toolbar-row bime-toolbar-row-1';
        row1.style.cssText = 'display:flex;flex-direction:row;flex-wrap:wrap;align-items:stretch;';

        this._atomBar = document.createElement('div');
        this._atomBar.className = 'bime-atom-bar';
        this._atomBar.style.cssText = 'display:flex;align-items:center;gap:4px;padding:4px 6px;background:var(--color-bg,white);flex-wrap:wrap;flex:1 1 auto;border-right:1px solid var(--color-border,#e2e8f0);';
        this._buildAtomBar();
        row1.appendChild(this._atomBar);

        this._toolbarRow1 = document.createElement('div');
        this._toolbarRow1.className = 'bime-toolbar';
        this._toolbarRow1.setAttribute('role', 'toolbar');
        this._toolbarRow1.setAttribute('aria-label', 'Drawing primitives — bond types');
        this._toolbarRow1.style.cssText = 'display:flex;align-items:stretch;gap:0;padding:0;flex-wrap:wrap;min-height:32px;flex:0 0 auto;';
        row1.appendChild(this._toolbarRow1);
        toolbarArea.appendChild(row1);

        // Row 2: edit + view + custom
        this._toolbarRow2 = document.createElement('div');
        this._toolbarRow2.className = 'bime-toolbar bime-toolbar-row bime-toolbar-row-2';
        this._toolbarRow2.setAttribute('role', 'toolbar');
        this._toolbarRow2.setAttribute('aria-label', 'Edit and view operations');
        this._toolbarRow2.style.cssText = 'display:flex;align-items:stretch;gap:0;padding:0;flex-wrap:wrap;min-height:32px;border-top:1px solid var(--color-border,#e2e8f0);';
        toolbarArea.appendChild(this._toolbarRow2);

        // Backwards-compat alias: anything that referenced this._toolbar
        // (legacy code paths, accidental mutation in user prefs hooks)
        // resolves to row 1 by default.
        this._toolbar = this._toolbarRow1;

        this._container.appendChild(toolbarArea);

        // ---------- Main row: left rail + drawing canvas ----------
        var mainRow = document.createElement('div');
        mainRow.className = 'bime-main-row';
        mainRow.style.cssText = 'display:flex;flex-direction:row;flex:1;min-height:0;';

        // Left vertical rail (icon-only, ~48px wide). Mode-y tools live here.
        this._leftRail = document.createElement('div');
        this._leftRail.className = 'bime-left-rail';
        this._leftRail.setAttribute('role', 'toolbar');
        this._leftRail.setAttribute('aria-orientation', 'vertical');
        this._leftRail.setAttribute('aria-label', 'Side toolbar — drawing tools, rings, reaction, analysis, export');
        this._leftRail.style.cssText = 'display:flex;flex-direction:column;align-items:stretch;width:48px;flex-shrink:0;background:var(--color-surface,#f8fafc);border-right:1px solid var(--color-border,#e2e8f0);overflow:hidden;padding:2px 0;gap:0;';

        this._leftRailTop = document.createElement('div');
        this._leftRailTop.className = 'bime-left-rail-top';
        this._leftRailTop.style.cssText = 'display:flex;flex-direction:column;align-items:stretch;flex:1 1 auto;min-height:0;overflow-y:auto;overflow-x:hidden;';
        this._leftRail.appendChild(this._leftRailTop);

        this._leftRailBottom = document.createElement('div');
        this._leftRailBottom.className = 'bime-left-rail-bottom';
        this._leftRailBottom.style.cssText = 'display:flex;flex-direction:column;align-items:stretch;flex:0 0 auto;';
        this._leftRail.appendChild(this._leftRailBottom);

        mainRow.appendChild(this._leftRail);

        // Drawing area
        this._drawArea = document.createElement('div');
        this._drawArea.style.cssText = 'flex:1;position:relative;overflow:hidden;background:var(--color-bg,white);min-width:0;';
        // v2.3.7 (P1-6): the draw surface was an unlabeled, unfocusable <div> — a
        // screen-reader user reached the toolbar but the canvas they act on was an
        // unnamed void, and keyboard focus could never land on it. Make it
        // REACHABLE (tabindex=0 puts it in the focus order) and NAMED/DESCRIBED.
        //
        // role=img (not application): this release makes the canvas reachable +
        // described but NOT yet keyboard-operable for atom PLACEMENT (that is the
        // later Phase B item). role=application would hijack the AT virtual cursor
        // and promise key handling the surface does not yet implement, which is
        // worse for a screen-reader user than a well-labelled graphic. role=img
        // honestly presents the canvas as a single labelled image whose accessible
        // name is a LIVE description of what is drawn (see _updateCanvasDescription,
        // refreshed from the existing change signal in changed()). The class hooks
        // the focus-visible outline injected in _injectStyles.
        this._drawArea.className = 'bime-draw-area';
        this._drawArea.setAttribute('role', 'img');
        this._drawArea.setAttribute('tabindex', '0');
        this._drawArea.setAttribute('aria-label', 'Molecule drawing canvas, empty canvas');
        mainRow.appendChild(this._drawArea);

        // v2.4.9 (Phase B accessibility): a visually-hidden POLITE aria-live
        // region for keyboard-build announcements. Placed OUTSIDE the role=img
        // canvas (whose subtree an AT treats as an opaque graphic) so updates are
        // actually read. Keyboard-build state is initialised here too.
        this._kbLive = document.createElement('div');
        this._kbLive.className = 'bime-sr-live';
        this._kbLive.setAttribute('aria-live', 'polite');
        this._kbLive.setAttribute('aria-atomic', 'true');
        this._kbLive.style.cssText = 'position:absolute;width:1px;height:1px;margin:-1px;padding:0;border:0;overflow:hidden;clip:rect(0 0 0 0);clip-path:inset(50%);white-space:nowrap;';
        mainRow.appendChild(this._kbLive);
        this._kbBuildMode = false;
        this._kbCurrentAtomId = null;
        this._kbElement = 'C';
        this._kbBondType = 1;
        this._kbLastDir = { dx: 1, dy: 0 };

        this._container.appendChild(mainRow);

        // Build top + left toolbars (after both target containers exist)
        this._buildToolbar();

        // Status bar
        this._statusBar = document.createElement('div');
        this._statusBar.style.cssText = 'padding:2px 6px;font-size:11px;color:var(--color-text-muted,#64748b);background:var(--color-surface,#f8fafc);border-top:1px solid var(--color-border,#e2e8f0);display:flex;justify-content:space-between;align-items:center;flex-shrink:0;';
        this._statusBar.innerHTML = '<span id="bime-info"></span><span style="color:' + BRAND_COLOR + ';font-weight:600;font-size:10px">BIME \u2014 BioInception Molecular Editor</span>';
        this._container.appendChild(this._statusBar);
    };

    /**
     * Inject scoped styles for responsive toolbar and active states.
     */
    MolEditor.prototype._injectStyles = function() {
        if (document.getElementById('bime-toolbar-styles')) return;
        var style = document.createElement('style');
        style.id = 'bime-toolbar-styles';
        style.textContent = [
            /* Group container */
            '.bime-group{display:flex;align-items:stretch;position:relative}',
            '.bime-toolbar .bime-group+.bime-group{border-left:1px solid var(--color-border,#e2e8f0)}',

            /* Group label — vertical 8px badge that hugs the group */
            '.bime-group-label{display:flex;align-items:center;justify-content:center;writing-mode:vertical-rl;transform:rotate(180deg);padding:2px 0;margin:2px 1px 2px 2px;font-size:8px;font-weight:700;letter-spacing:0.06em;text-transform:uppercase;color:var(--color-text-muted,#94a3b8);pointer-events:none;white-space:nowrap;line-height:1}',

            /* Tool button — compact 30px height */
            '.bime-btn{display:inline-flex;align-items:center;gap:4px;height:30px;min-width:34px;padding:0 6px;border:none;border-radius:0;background:none;cursor:pointer;font-size:11px;font-weight:500;color:var(--color-text,#334155);transition:background 0.12s,color 0.12s;white-space:nowrap;position:relative;outline:none}',
            '.bime-btn:hover{background:var(--color-primary-light,#f0fdfa)}',
            '.bime-btn:focus-visible{box-shadow:inset 0 0 0 2px ' + BRAND_COLOR + '}',
            /* v2.3.7 (P1-6): the draw surface is now in the focus order (tabindex=0)
               — give it a visible focus ring mirroring the .bime-btn:focus-visible
               brand treatment so keyboard users can see where focus lands. Inset so
               the ring is visible on a full-bleed canvas; no outline jump. */
            '.bime-draw-area{outline:none}',
            '.bime-draw-area:focus-visible{box-shadow:inset 0 0 0 3px ' + BRAND_COLOR + '}',
            '.bime-btn.active{background:' + BRAND_COLOR + ';color:white}',
            '.bime-btn.active svg{stroke:white}',
            '.bime-btn svg{flex-shrink:0}',

            /* Label text — hidden on narrow screens */
            '.bime-btn .bime-lbl{display:inline}',

            /* Action buttons (validate, etc) — outlined style, slightly shorter */
            '.bime-btn-action{border:1px solid var(--color-border,#e2e8f0);border-radius:5px;margin:3px 2px;height:24px;font-weight:600;font-size:10px;color:' + BRAND_COLOR + '}',
            '.bime-btn-action:hover{background:' + BRAND_COLOR + ';color:white;border-color:' + BRAND_COLOR + '}',
            '.bime-btn-action:hover svg{stroke:white}',

            /* Atom palette */
            '.bime-atom-label{display:inline-flex;align-items:center;min-height:28px;padding:0 3px 0 0;font-size:10px;font-weight:800;letter-spacing:0.06em;text-transform:uppercase;color:var(--color-text-muted,#64748b);white-space:nowrap}',
            '.bime-atom-btn{display:inline-flex;align-items:center;justify-content:center;min-width:30px;height:28px;padding:0 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:6px;background:var(--color-bg,white);cursor:pointer;font-size:13px;font-weight:800;transition:all 0.12s;outline:none}',
            '.bime-atom-btn:hover{border-color:' + BRAND_COLOR + ';background:var(--color-primary-light,#f0fdfa)}',
            '.bime-atom-btn:focus-visible{box-shadow:0 0 0 2px ' + BRAND_COLOR + '}',
            '.bime-atom-btn.active{background:' + BRAND_COLOR + ';color:white!important;border-color:' + BRAND_COLOR + '}',

            /* Rings flyout (top toolbar — flyout opens DOWN) */
            '.bime-rings-toggle{position:relative}',
            '.bime-rings-flyout{display:none;position:absolute;top:100%;left:0;z-index:100;background:var(--color-surface,#f8fafc);border:1px solid var(--color-border,#e2e8f0);border-radius:6px;box-shadow:0 4px 16px rgba(0,0,0,0.10);padding:4px;flex-direction:row;gap:2px;min-width:max-content}',
            '.bime-rings-toggle.open .bime-rings-flyout{display:flex}',

            /* Group info (i) button — small icon-only at right edge */
            '.bime-group-info{display:inline-flex;align-items:center;justify-content:center;width:14px;height:14px;align-self:center;margin:0 3px 0 1px;padding:0;border:1px solid ' + BRAND_COLOR + ';border-radius:50%;background:transparent;cursor:pointer;font-size:9px;font-weight:700;font-family:inherit;line-height:1;color:' + BRAND_COLOR + ';opacity:0.55;transition:opacity 0.12s,background 0.12s,color 0.12s;outline:none;flex-shrink:0}',
            '.bime-group-info:hover,.bime-group-info[aria-expanded="true"]{opacity:1;background:' + BRAND_COLOR + ';color:white}',
            '.bime-group-info:focus-visible{opacity:1;box-shadow:0 0 0 2px ' + BRAND_COLOR + '}',

            /* v2.4.4: keyboard-shortcuts cheat-sheet — the close button keeps a
               visible focus ring (the rest of the overlay uses inline --color
               tokens). kbd caps inherit the page font (no pictographic glyphs). */
            '.bime-shortcuts-close:hover{color:' + BRAND_COLOR + '}',
            '.bime-shortcuts-close:focus-visible{outline:none;box-shadow:0 0 0 2px ' + BRAND_COLOR + ';border-radius:4px}',

            /* Group info popover — teal-bordered light card */
            '.bime-group-popover{position:absolute;top:100%;right:0;z-index:200;margin-top:2px;max-width:min(320px,calc(100vw - 16px));padding:8px 10px;border:1px solid ' + BRAND_COLOR + ';border-radius:6px;background:var(--color-bg,white);box-shadow:0 6px 18px rgba(13,148,136,0.18);font-size:11px;line-height:1.45;color:var(--color-text,#334155);font-weight:400;white-space:normal}',
            '.bime-group-popover::before{content:"";position:absolute;top:-5px;right:6px;width:8px;height:8px;background:var(--color-bg,white);border-left:1px solid ' + BRAND_COLOR + ';border-top:1px solid ' + BRAND_COLOR + ';transform:rotate(45deg)}',

            /* v1.5.2: Left vertical rail — icon-only, ~48px wide, mode-y tools live here */
            '.bime-left-rail-top,.bime-left-rail-bottom{display:flex;flex-direction:column;align-items:stretch}',
            '.bime-left-rail-top{flex:1 1 auto;min-height:0;overflow-y:auto;overflow-x:hidden}',
            '.bime-left-rail-bottom{flex:0 0 auto;padding-top:4px;border-top:1px solid var(--color-border,#e2e8f0)}',
            '.bime-left-rail .bime-group{flex-direction:column;align-items:stretch;border-left:none;border-top:1px solid transparent;padding:2px 0}',
            '.bime-left-rail .bime-group+.bime-group{border-top:1px solid var(--color-border,#e2e8f0);margin-top:2px;padding-top:4px}',
            '.bime-left-rail .bime-group-label{writing-mode:horizontal-tb;transform:none;font-size:7px;text-align:center;margin:1px 2px 2px;padding:0;color:var(--color-text-muted,#94a3b8);letter-spacing:0.05em}',
            '.bime-left-rail .bime-btn{justify-content:center;padding:0;min-width:0;width:42px;height:34px;margin:1px auto;border-radius:5px;gap:0}',
            '.bime-left-rail .bime-btn .bime-lbl{display:none}',
            '.bime-left-rail .bime-btn-action{width:42px;height:30px;margin:2px auto;padding:0;border-radius:5px;gap:0}',
            /* (i) info button at the bottom of a left-rail group */
            '.bime-left-rail .bime-group-info{align-self:center;margin:2px auto 0}',
            /* Popover from a left-rail group should appear to the right, not below */
            '.bime-left-rail .bime-group-popover{top:auto;right:auto;bottom:0;left:100%;margin-top:0;margin-left:6px;max-width:min(280px,calc(100vw - 80px))}',
            '.bime-left-rail .bime-group-popover::before{top:auto;right:auto;bottom:8px;left:-5px;border-left:1px solid ' + BRAND_COLOR + ';border-top:1px solid ' + BRAND_COLOR + ';border-right:none;border-bottom:none;transform:rotate(-45deg)}',
            /* Rings flyout in left rail — opens to the RIGHT */
            '.bime-left-rail .bime-rings-flyout{top:0;left:100%;margin-left:4px;flex-direction:row}',

            /* Responsive: hide labels below 640px; atom bar stays first and wraps cleanly */
            '@media(max-width:900px){.bime-toolbar{flex:1 1 100%}.bime-atom-bar{flex:1 1 100%;border-right:none!important;border-bottom:1px solid var(--color-border,#e2e8f0)}}',
            /* On very narrow screens collapse the left rail to icons only (already icon-only)
               and shrink the top toolbar labels. */
            /* v2.4.17: WCAG 2.5.5 — touch targets >= 44px on phones/tablets.
               Applies to the standalone/embedded editor too (which only loads
               MolEditor's injected CSS), not just the workbench. */
            '@media(max-width:640px){.bime-btn .bime-lbl{display:none}.bime-toolbar .bime-group-label{display:none}.bime-btn{padding:0 6px;min-width:44px;min-height:44px}.bime-atom-btn{min-width:44px;min-height:44px}.bime-toolbar .bime-group-info{display:none}.bime-left-rail{width:48px}.bime-left-rail .bime-btn,.bime-left-rail .bime-btn-action{width:44px;min-height:44px}}',
        ].join('\n');
        document.head.appendChild(style);
    };

    /**
     * Help text shown by the (i) info button on each labelled toolbar group.
     * Keys match TOOLBAR_GROUPS[i].id. Unlabelled "actions" group is skipped.
     */
    var GROUP_INFO = {
        draw:     'Drawing tools — select atoms, draw bonds, lasso, eraser. Click an atom in the periodic table to set the active element.',
        bonds:    'Bond drawing — single, double, triple, aromatic, wedge (up), hash (down). Click an existing bond to cycle order.',
        rings:    'Ring templates — click to drop a 3-/4-/5-/6-/7-membered or aromatic benzene ring at the cursor.',
        edit:     'Editing — Select, Delete, Move atoms or fragments; Undo/Redo recent edits; Clear empties the canvas.',
        view:     'View controls — auto-layout, zoom in/out/fit, toggle CIP R/S and E/Z stereodescriptors, explicit hydrogens, and aromatic display.',
        reaction: 'Reaction tools — Arrow draws a reaction arrow; Map sets atom-atom map numbers manually; Map # toggles their display; Auto-map runs RDT (Rahman 2016) atom-atom mapping; Colors toggles per-atom RDT-style halos; Pairs toggles the molecule-pair overlay.',
        export:   'Export — Name (toggle/edit molecule name), SVG/PNG/Print/Copy save the canvas as image, vector or to clipboard.',
        charge:   'Charge — + raises and \u2212 lowers the formal charge of the atom you click. The + and - keys do the same for the hovered or selected atom.',
        markush:  'Markush — R# turns an atom into R1\u2026R32; Attach marks the first / second attachment point of an R-group member; R def makes a drawn fragment a member of an R-group definition; Var draws a position-variation bond from a substituent to any of the ring atoms you pick. Save position variation as MOL V3000 or SMILES, and R-group definitions as MOL V3000 or RGfile (MOL V2000 holds neither).',
        annotate: 'Text — Note places a free-text note on the canvas (notes are drawing annotations, not chemistry, so structure files do not carry them); Title names the molecule or reaction.'
    };

    /**
     * Append a small (i) info button to a labelled toolbar group. Clicking
     * opens a teal-bordered tooltip popover with help text for that group.
     * Escape, outside-click, or clicking another (i) closes it.
     */
    MolEditor.prototype._appendGroupInfo = function(groupEl, group) {
        var self = this;
        var helpText = GROUP_INFO[group.id];
        if (!helpText) return;

        var popoverId = 'bime-group-info-' + group.id;
        var infoBtn = document.createElement('button');
        infoBtn.className = 'bime-group-info';
        infoBtn.type = 'button';
        infoBtn.textContent = 'i';
        infoBtn.setAttribute('aria-label', group.label + ' group help');
        infoBtn.setAttribute('aria-expanded', 'false');
        infoBtn.setAttribute('aria-describedby', popoverId);
        infoBtn.title = group.label + ' help';

        infoBtn.addEventListener('click', function(e) {
            e.stopPropagation();
            // Toggle: close if already open
            var existing = groupEl.querySelector('.bime-group-popover');
            if (existing) {
                self._closeGroupPopover(infoBtn, existing);
                return;
            }
            // Close any other open group popover first
            self._closeAllGroupPopovers();

            var pop = document.createElement('div');
            pop.className = 'bime-group-popover';
            pop.id = popoverId;
            pop.setAttribute('role', 'tooltip');
            pop.textContent = helpText;
            groupEl.appendChild(pop);
            infoBtn.setAttribute('aria-expanded', 'true');

            // Outside-click closes
            var outside = function(ev) {
                if (!pop.contains(ev.target) && ev.target !== infoBtn) {
                    self._closeGroupPopover(infoBtn, pop);
                    document.removeEventListener('click', outside, true);
                    document.removeEventListener('keydown', escClose, true);
                }
            };
            // Escape closes
            var escClose = function(ev) {
                if (ev.key === 'Escape') {
                    self._closeGroupPopover(infoBtn, pop);
                    infoBtn.focus();
                    document.removeEventListener('click', outside, true);
                    document.removeEventListener('keydown', escClose, true);
                }
            };
            setTimeout(function() {
                document.addEventListener('click', outside, true);
                document.addEventListener('keydown', escClose, true);
            }, 0);
        });

        groupEl.appendChild(infoBtn);
    };

    MolEditor.prototype._closeGroupPopover = function(btn, pop) {
        if (pop && pop.parentNode) pop.parentNode.removeChild(pop);
        if (btn) btn.setAttribute('aria-expanded', 'false');
    };

    MolEditor.prototype._closeAllGroupPopovers = function() {
        // v1.5.2: popovers can live in either the top toolbar or the left rail
        var rails = [this._toolbar, this._leftRail];
        for (var r = 0; r < rails.length; r++) {
            if (!rails[r]) continue;
            var pops = rails[r].querySelectorAll('.bime-group-popover');
            for (var i = 0; i < pops.length; i++) {
                var p = pops[i];
                var grp = p.parentNode;
                var btn = grp ? grp.querySelector('.bime-group-info') : null;
                this._closeGroupPopover(btn, p);
            }
        }
    };

    MolEditor.prototype._buildToolbar = function() {
        var self = this;
        this._toolbarButtons = {};
        // _atomBarButtons belongs to _buildAtomBar. The constructor builds the
        // atom bar before the toolbar, so clearing the map here left every atom
        // button unregistered and a chosen atom never showed as pressed.
        // _rebuildToolbar clears it before rebuilding the atom bar.

        // v1.4.3: apply user-customized toolbar layout from localStorage
        // before building the DOM. ToolbarPrefs.applyToGroups returns a
        // filtered + reordered copy of TOOLBAR_GROUPS; if no prefs exist
        // (or they're invalid) the canonical default is used unchanged.
        var prefs = this._toolbarPrefs || null;
        var groupsToBuild = (typeof ToolbarPrefs !== 'undefined' && ToolbarPrefs.applyToGroups)
            ? ToolbarPrefs.applyToGroups(TOOLBAR_GROUPS, prefs)
            : TOOLBAR_GROUPS;

        // v1.5.2 + v1.6.3: route each group to one of four rails:
        //   placement: 'left'  -> left vertical rail (Draw, Rings, ...)
        //   placement: 'left' + dock: 'bottom' -> bottom-left utility slot
        //   placement: 'top' + row: 1 -> top toolbar row 1 (Bonds, ...)
        //   placement: 'top' + row: 2 -> top toolbar row 2 (Edit, View)
        // Defaults: placement 'top', row 1 — so legacy/user-customised
        // groups missing the new fields still render in a sensible place.
        // Look up canonical values (prefs may strip both fields).
        var canonPlacement = {};
        var canonRow = {};
        var canonDock = {};
        for (var i = 0; i < TOOLBAR_GROUPS.length; i++) {
            canonPlacement[TOOLBAR_GROUPS[i].id] = TOOLBAR_GROUPS[i].placement || 'top';
            canonRow[TOOLBAR_GROUPS[i].id] = TOOLBAR_GROUPS[i].row || 1;
            canonDock[TOOLBAR_GROUPS[i].id] = TOOLBAR_GROUPS[i].dock || '';
        }

        groupsToBuild.forEach(function(group) {
            var groupEl = document.createElement('div');
            groupEl.className = 'bime-group';
            groupEl.setAttribute('data-group', group.id);

            var placement = group.placement || canonPlacement[group.id] || 'top';
            var row = group.row || canonRow[group.id] || 1;
            var dock = group.dock || canonDock[group.id] || '';
            groupEl.setAttribute('data-placement', placement);
            groupEl.setAttribute('data-row', String(row));
            if (dock) {
                groupEl.setAttribute('data-dock', dock);
            }

            // Group label (skip for unlabelled action group)
            if (group.label) {
                var lbl = document.createElement('span');
                lbl.className = 'bime-group-label';
                lbl.textContent = group.label;
                groupEl.appendChild(lbl);
            }

            // Rings group gets a toggle/flyout
            if (group.id === 'rings') {
                self._buildRingsGroup(groupEl, group);
            } else {
                group.items.forEach(function(item) {
                    var isAction = (group.id === 'actions');
                    var btn = self._createToolButton(item, isAction);
                    groupEl.appendChild(btn);
                });
            }

            // (i) info popover at the right edge — only for labelled groups
            if (group.label) {
                self._appendGroupInfo(groupEl, group);
            }

            // Append to the chosen rail. v1.6.3: top placement now picks
            // between two rows; row 2 falls back to row 1 if not yet built
            // (tests/isolated DOM). Left rail unchanged.
            var target;
            if (placement === 'left' && dock === 'bottom' &&
                    (self._leftRailBottom || self._leftRail)) {
                target = self._leftRailBottom || self._leftRail;
            } else if (placement === 'left' && (self._leftRailTop || self._leftRail)) {
                target = self._leftRailTop || self._leftRail;
            } else if (row === 2 && self._toolbarRow2) {
                target = self._toolbarRow2;
            } else {
                target = self._toolbarRow1 || self._toolbar;
            }
            target.appendChild(groupEl);
        });
    };

    /**
     * Build the Rings group with a toggle button that opens a flyout.
     */
    MolEditor.prototype._buildRingsGroup = function(groupEl, group) {
        var self = this;
        groupEl.classList.add('bime-rings-toggle');

        // Toggle button shows Ring 6 by default
        var toggleBtn = document.createElement('button');
        toggleBtn.className = 'bime-btn';
        toggleBtn.title = 'Rings — click to expand and pick a ring size (3–7), then click on the canvas to drop the ring';
        toggleBtn.setAttribute('aria-label', 'Rings — open ring size picker');
        toggleBtn.innerHTML = self._getToolIcon({ icon: 'ring6' }) +
            '<span class="bime-lbl">Rings</span>' +
            '<svg width="10" height="10" viewBox="0 0 10 10" fill="none" stroke="currentColor" stroke-width="1.5"><polyline points="2,3.5 5,6.5 8,3.5"/></svg>';
        toggleBtn.addEventListener('click', function(e) {
            e.stopPropagation();
            var isOpen = groupEl.classList.toggle('open');
            if (isOpen) {
                // Close on outside click
                var closer = function() { groupEl.classList.remove('open'); document.removeEventListener('click', closer); };
                setTimeout(function() { document.addEventListener('click', closer); }, 0);
            }
        });
        groupEl.appendChild(toggleBtn);
        self._toolbarButtons['_rings_toggle'] = toggleBtn;

        // Flyout panel
        var flyout = document.createElement('div');
        flyout.className = 'bime-rings-flyout';
        group.items.forEach(function(item) {
            var btn = self._createToolButton(item, false);
            btn.addEventListener('click', function() {
                // Update toggle icon to match selected ring
                var oldSvg = toggleBtn.querySelector('svg');
                var temp = document.createElement('div');
                temp.innerHTML = self._getToolIcon(item);
                var newSvg = temp.firstChild;
                if (oldSvg && newSvg) oldSvg.parentNode.replaceChild(newSvg, oldSvg);
                groupEl.classList.remove('open');
            });
            flyout.appendChild(btn);
        });
        groupEl.appendChild(flyout);
    };

    /**
     * Create a single toolbar button (tool, bond, ring, or action).
     */
    MolEditor.prototype._createToolButton = function(item, isActionStyle) {
        var self = this;
        var btn = document.createElement('button');
        btn.className = isActionStyle ? 'bime-btn bime-btn-action' : 'bime-btn';
        btn.type = 'button';
        btn.setAttribute('data-tool-id', item.id);
        btn.setAttribute('data-tool-type', item.type || '');
        // v1.8.20: prefer the descriptive `tooltip` field if defined,
        // falling back to `label` for backward compat. The tooltip
        // explains what the button DOES, including keyboard shortcuts
        // where applicable. The visible label remains short.
        btn.title = item.tooltip || item.label;
        // The label text is also placed in a visible <span class="bime-lbl">,
        // but on small toolbars it can collapse to icon-only. Provide an
        // explicit accessible name and a pressed state for tool buttons.
        // For accessibility (screen readers), use the verbose tooltip
        // when present so blind users get the full description too.
        btn.setAttribute('aria-label', item.tooltip || item.label);
        if (item.type === 'tool' || item.type === 'bond' || item.type === 'ring') {
            btn.setAttribute('aria-pressed', 'false');
        }
        btn.innerHTML = self._getToolIcon(item) + '<span class="bime-lbl">' + item.label + '</span>';

        btn.addEventListener('click', function() {
            if (item.type === 'action') {
                self._doAction(item.id);
            } else if (item.type === 'tool') {
                // v1.6.2: clicking the active tool toggles back to Select
                // (the home tool).
                // Clicking Select while Select is active is a no-op.
                if (self._currentToolName === item.id && item.id !== 'select') {
                    self._setTool('select');
                } else {
                    self._setTool(item.id);
                }
            } else if (item.type === 'bond') {
                self._setTool('bond');
                self._currentTool.bondType = item.bondType;
                self._highlightToolbarButton(item.id);
            } else if (item.type === 'ring') {
                if (self._currentToolName === 'ring' && self._currentRingSize === item.size) {
                    self._setTool('select');  // v1.6.2: home tool is Select
                } else {
                    self._setTool('ring', item.size);
                    self._currentTool.ringSize = item.size;
                    self._highlightToolbarButton(item.id);
                }
            }
        });

        if (item.disabled) {
            btn.style.opacity = '0.35';
            btn.style.cursor = 'not-allowed';
            btn.title = (btn.title || item.label) + ' (coming soon)';
        }
        self._toolbarButtons[item.id] = btn;
        return btn;
    };

    MolEditor.prototype._buildAtomBar = function() {
        var self = this;
        var colors = Molecule.ELEMENTS;

        // v1.6.1 fix: ensure _atomBarButtons is initialised before
        // _buildAtomBar populates it. Previously _buildToolbar (which sets
        // this map) was called AFTER _buildAtomBar in _buildUI, so the
        // first atom button assignment crashed with "Cannot set properties
        // of undefined". Defensive init here makes the function callable
        // independently of construction order.
        if (!self._atomBarButtons) self._atomBarButtons = {};

        // Leading label
        var lbl = document.createElement('span');
        lbl.className = 'bime-atom-label';
        lbl.textContent = 'Atoms';
        this._atomBar.appendChild(lbl);

        // v1.4.3: apply user-customized atom-bar from localStorage. Falls
        // back to the canonical ATOM_BAR if no prefs are stored.
        var prefs = this._toolbarPrefs || null;
        var atomsToBuild = (typeof ToolbarPrefs !== 'undefined' && ToolbarPrefs.applyToAtomBar)
            ? ToolbarPrefs.applyToAtomBar(ATOM_BAR, prefs)
            : ATOM_BAR;

        atomsToBuild.forEach(function(sym) {
            var btn = document.createElement('button');
            var elem = colors[sym] || { color: '#333' };
            btn.className = 'bime-atom-btn';
            btn.type = 'button';
            btn.textContent = sym;
            btn.setAttribute('data-atom-symbol', sym);
            // v1.8.20: descriptive atom-bar tooltip — explains the button does
            // more than just labelling: clicking sets the active draw element.
            btn.title = (elem.name ? elem.name + ' (' + sym + ')' : sym) +
                        ' — click an atom on the canvas to change its element to ' + sym +
                        ', or select this then draw to add ' + sym + ' atoms';
            btn.setAttribute('aria-label', (elem.name ? elem.name + ' (' + sym + ')' : sym) +
                            ' — set the active draw element');
            btn.setAttribute('aria-pressed', 'false');
            btn.style.color = elem.color;

            btn.addEventListener('click', function() {
                self._currentElement = sym;
                self._setTool('atom');
                self._currentTool.symbol = sym;
                self._highlightAtomButton(sym);
            });

            self._atomBarButtons[sym] = btn;
            self._atomBar.appendChild(btn);
        });

        // Separator
        var sep = document.createElement('span');
        sep.style.cssText = 'width:1px;height:20px;background:var(--color-border,#e2e8f0);margin:0 4px;flex-shrink:0;';
        this._atomBar.appendChild(sep);

        // Periodic Table button
        var ptBtn = document.createElement('button');
        ptBtn.className = 'bime-atom-btn';
        ptBtn.type = 'button';
        ptBtn.style.cssText = 'width:28px;height:28px;display:flex;align-items:center;justify-content:center;';
        ptBtn.title = 'Periodic Table — select any element';
        ptBtn.setAttribute('aria-label', 'Open periodic table to select any element');
        ptBtn.setAttribute('aria-haspopup', 'dialog');
        ptBtn.innerHTML = '<svg aria-hidden="true" focusable="false" viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="' + BRAND_COLOR + '" stroke-width="1.5"><rect x="2" y="2" width="20" height="20" rx="3"/><rect x="5" y="5" width="4" height="4" rx="1" fill="' + BRAND_COLOR + '" stroke="none"/><rect x="10" y="5" width="4" height="4" rx="1" fill="' + BRAND_COLOR + '" stroke="none" opacity="0.6"/><rect x="15" y="5" width="4" height="4" rx="1" fill="' + BRAND_COLOR + '" stroke="none" opacity="0.3"/><rect x="5" y="10" width="4" height="4" rx="1" fill="' + BRAND_COLOR + '" stroke="none" opacity="0.6"/><rect x="5" y="15" width="4" height="4" rx="1" fill="' + BRAND_COLOR + '" stroke="none" opacity="0.3"/></svg>';
        ptBtn.addEventListener('click', function() { self._showPeriodicTable(); });
        this._atomBar.appendChild(ptBtn);

        // Fragment Abbreviations button
        var fgBtn = document.createElement('button');
        fgBtn.className = 'bime-atom-btn';
        fgBtn.type = 'button';
        fgBtn.style.cssText = 'width:28px;height:28px;display:flex;align-items:center;justify-content:center;';
        fgBtn.title = 'Fragment abbreviations — Ph, Me, Et, Boc, etc.';
        fgBtn.setAttribute('aria-label', 'Open fragment abbreviations menu (Ph, Me, Et, Boc and others)');
        fgBtn.setAttribute('aria-haspopup', 'menu');
        fgBtn.innerHTML = '<svg aria-hidden="true" focusable="false" viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="' + BRAND_COLOR + '" stroke-width="1.5"><circle cx="8" cy="8" r="4"/><circle cx="16" cy="8" r="4"/><line x1="12" y1="8" x2="12" y2="8"/><circle cx="12" cy="16" r="4"/><line x1="8" y1="12" x2="12" y2="12"/><line x1="16" y1="12" x2="12" y2="16" stroke-dasharray="2,1"/></svg>';
        fgBtn.addEventListener('click', function() { self._showFragmentMenu(); });
        this._atomBar.appendChild(fgBtn);
    };

    /**
     * Highlight the active atom button, clear others.
     */
    MolEditor.prototype._highlightAtomButton = function(activeSym) {
        for (var sym in this._atomBarButtons) {
            var btn = this._atomBarButtons[sym];
            var isActive = (sym === activeSym && this._currentToolName === 'atom');
            if (isActive) {
                btn.classList.add('active');
            } else {
                btn.classList.remove('active');
            }
            // Mirror visual state to assistive tech (WCAG 4.1.2 Name/Role/Value)
            btn.setAttribute('aria-pressed', isActive ? 'true' : 'false');
        }
    };

    // =========================================================================
    // Periodic Table Popup
    // =========================================================================

    /**
     * Remove any open popup (periodic table or fragment menu).
     */
    MolEditor.prototype._closePopup = function(id) {
        var old = this._container.querySelector('#' + id);
        if (old) old.remove();
    };

    /**
     * Create shared popup CSS. Injected once.
     */
    MolEditor.prototype._injectPopupStyles = function() {
        if (document.getElementById('bime-popup-styles')) return;
        var style = document.createElement('style');
        style.id = 'bime-popup-styles';
        style.textContent = [
            '.bime-popup{position:fixed;z-index:200;background:var(--color-bg,white);border:1px solid var(--color-border,#e2e8f0);border-radius:8px;box-shadow:0 8px 24px rgba(0,0,0,0.15);padding:8px;max-width:calc(100vw - 16px);max-height:min(360px,calc(100vh - 16px));overflow:auto}',
            '.bime-popup-title{font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:0.04em;color:var(--color-text-muted,#94a3b8);margin-bottom:6px;padding:0 2px}',
            '.bime-pt-grid{display:grid;grid-template-columns:repeat(18,26px);gap:1px;min-width:max-content}',
            '.bime-pt-cell{display:flex;align-items:center;justify-content:center;width:26px;height:24px;border:1px solid transparent;border-radius:3px;cursor:pointer;font-family:inherit;font-size:10px;font-weight:700;line-height:1;transition:all 0.1s;background:var(--color-surface,#f8fafc);padding:0}',
            '.bime-pt-cell:hover,.bime-pt-cell:focus-visible{border-color:' + BRAND_COLOR + ';background:var(--color-primary-light,#f0fdfa);transform:scale(1.15);outline:none}',
            '.bime-pt-cell.empty{visibility:hidden;cursor:default}',
            '.bime-pt-cell.empty:hover{transform:none;border-color:transparent}',
            '.bime-frag-grid{display:grid;grid-template-columns:repeat(4,1fr);gap:3px}',
            '.bime-frag-btn{display:flex;flex-direction:column;align-items:center;justify-content:center;padding:6px 4px;border:1px solid var(--color-border,#e2e8f0);border-radius:5px;cursor:pointer;font-family:inherit;transition:all 0.1s;background:var(--color-surface,#f8fafc)}',
            '.bime-frag-btn:hover,.bime-frag-btn:focus-visible{border-color:' + BRAND_COLOR + ';background:var(--color-primary-light,#f0fdfa);outline:none}',
            '.bime-frag-btn .frag-abbr{font-size:12px;font-weight:700;color:' + BRAND_COLOR + '}',
            '.bime-frag-btn .frag-name{font-size:8px;color:var(--color-text-muted,#94a3b8);margin-top:1px}'
        ].join('\n');
        document.head.appendChild(style);
    };

    function positionPopupWithinViewport(popup, anchorRect) {
        var margin = 8;
        var left = Math.max(margin, anchorRect.left);
        var top = Math.max(margin, anchorRect.bottom + 2);
        popup.style.left = left + 'px';
        popup.style.top = top + 'px';

        var rect = popup.getBoundingClientRect();
        if (rect.right > window.innerWidth - margin) {
            left = Math.max(margin, window.innerWidth - margin - rect.width);
        }
        if (rect.bottom > window.innerHeight - margin) {
            top = Math.max(margin, window.innerHeight - margin - rect.height);
        }
        popup.style.left = left + 'px';
        popup.style.top = top + 'px';
    }

    /**
     * Show a periodic table popup near the atom bar.
     * Clicking an element sets the current drawing tool to AtomTool with that element.
     */
    MolEditor.prototype._showPeriodicTable = function() {
        var self = this;
        this._injectPopupStyles();

        // Toggle off if already open
        var old = this._container.querySelector('#bime-ptable');
        if (old) { old.remove(); return; }

        // Close any other popup
        this._closePopup('bime-frags');

        var popup = document.createElement('div');
        popup.id = 'bime-ptable';
        popup.className = 'bime-popup';
        var atomRect = this._atomBar.getBoundingClientRect();

        var title = document.createElement('div');
        title.className = 'bime-popup-title';
        title.textContent = 'Periodic Table';
        popup.appendChild(title);

        var grid = document.createElement('div');
        grid.className = 'bime-pt-grid';

        for (var r = 0; r < PTABLE_ROWS.length; r++) {
            var row = PTABLE_ROWS[r];
            for (var c = 0; c < row.length; c++) {
                var sym = row[c];
                var cell = document.createElement(sym ? 'button' : 'span');
                cell.className = 'bime-pt-cell';
                if (!sym) {
                    cell.classList.add('empty');
                    cell.setAttribute('aria-hidden', 'true');
                } else {
                    cell.type = 'button';
                    cell.textContent = sym;
                    cell.title = sym;
                    cell.setAttribute('aria-label', 'Element ' + sym);
                    cell.style.color = PTABLE_COLORS[sym] || '#333';
                    (function(s) {
                        cell.addEventListener('click', function(e) {
                            e.stopPropagation();
                            self._currentElement = s;
                            self._setTool('atom');
                            if (self._currentTool) self._currentTool.symbol = s;
                            self._highlightAtomButton(s);
                            popup.remove();
                            self.showInfo('Element: ' + s);
                        });
                    })(sym);
                }
                grid.appendChild(cell);
            }
        }

        popup.appendChild(grid);
        this._container.appendChild(popup);
        positionPopupWithinViewport(popup, atomRect);

        // Close on click outside or Escape
        var closeHandler = function(e) {
            if (!popup.contains(e.target)) {
                popup.remove();
                document.removeEventListener('mousedown', closeHandler);
                document.removeEventListener('keydown', escHandler);
            }
        };
        var escHandler = function(e) {
            if (e.key === 'Escape') {
                popup.remove();
                document.removeEventListener('mousedown', closeHandler);
                document.removeEventListener('keydown', escHandler);
            }
        };
        setTimeout(function() {
            document.addEventListener('mousedown', closeHandler);
            document.addEventListener('keydown', escHandler);
        }, 0);
    };

    // =========================================================================
    // Fragment Abbreviations Popup
    // =========================================================================

    /**
     * Show a popup with common functional group fragments.
     * Clicking a fragment loads its SMILES into the editor.
     */
    MolEditor.prototype._showFragmentMenu = function() {
        var self = this;
        this._injectPopupStyles();

        // Toggle off if already open
        var old = this._container.querySelector('#bime-frags');
        if (old) { old.remove(); return; }

        // Close any other popup
        this._closePopup('bime-ptable');

        var popup = document.createElement('div');
        popup.id = 'bime-frags';
        popup.className = 'bime-popup';
        var atomRect = this._atomBar.getBoundingClientRect();
        popup.style.minWidth = '260px';

        var title = document.createElement('div');
        title.className = 'bime-popup-title';
        title.textContent = 'Fragment Abbreviations';
        popup.appendChild(title);

        var grid = document.createElement('div');
        grid.className = 'bime-frag-grid';

        for (var i = 0; i < FRAGMENT_LIST.length; i++) {
            var frag = FRAGMENT_LIST[i];
            var btn = document.createElement('button');
            btn.className = 'bime-frag-btn';
            btn.type = 'button';
            btn.title = frag.name + ' (' + frag.smiles + ')';
            btn.setAttribute('aria-label', frag.name + ' fragment, ' + frag.smiles);

            var abbr = document.createElement('span');
            abbr.className = 'frag-abbr';
            abbr.textContent = frag.label;
            btn.appendChild(abbr);

            var name = document.createElement('span');
            name.className = 'frag-name';
            name.textContent = frag.name;
            btn.appendChild(name);

            (function(f) {
                btn.addEventListener('click', function(e) {
                    e.stopPropagation();
                    self.saveHistory();
                    self.readGenericMolecularInput(f.smiles);
                    self.showInfo('Fragment: ' + f.name);
                    popup.remove();
                });
            })(frag);

            grid.appendChild(btn);
        }

        popup.appendChild(grid);
        this._container.appendChild(popup);
        positionPopupWithinViewport(popup, atomRect);

        // Close on click outside or Escape
        var closeHandler = function(e) {
            if (!popup.contains(e.target)) {
                popup.remove();
                document.removeEventListener('mousedown', closeHandler);
                document.removeEventListener('keydown', escHandler);
            }
        };
        var escHandler = function(e) {
            if (e.key === 'Escape') {
                popup.remove();
                document.removeEventListener('mousedown', closeHandler);
                document.removeEventListener('keydown', escHandler);
            }
        };
        setTimeout(function() {
            document.addEventListener('mousedown', closeHandler);
            document.addEventListener('keydown', escHandler);
        }, 0);
    };

    MolEditor.prototype._getToolIcon = function(item) {
        var icons = {
            bond:   '<line x1="6" y1="18" x2="18" y2="6"/>',
            single: '<line x1="4" y1="12" x2="20" y2="12"/>',
            double: '<line x1="4" y1="10" x2="20" y2="10"/><line x1="4" y1="14" x2="20" y2="14"/>',
            triple: '<line x1="4" y1="8" x2="20" y2="8"/><line x1="4" y1="12" x2="20" y2="12"/><line x1="4" y1="16" x2="20" y2="16"/>',
            ring3:  '<polygon points="12,5 4,19 20,19" fill="none"/>',
            ring4:  '<rect x="5" y="5" width="14" height="14" fill="none"/>',
            ring5:  '<polygon points="12,4 3,11 6,21 18,21 21,11" fill="none"/>',
            ring6:  '<polygon points="12,4 4,8 4,16 12,20 20,16 20,8" fill="none"/>',
            ring7:  '<polygon points="12,3 5,6 3,13 7,20 17,20 21,13 19,6" fill="none"/>',
            chain:  '<polyline points="4,18 8,8 14,18 20,8"/><circle cx="4" cy="18" r="1.5" fill="currentColor" stroke="none"/><circle cx="20" cy="8" r="1.5" fill="currentColor" stroke="none"/>',
            stereo: '<polygon points="4,12 20,6 20,18" fill="' + BRAND_COLOR + '" fill-opacity="0.25" stroke="' + BRAND_COLOR + '"/>',
            select: '<path d="M5 3l7.5 18 2.2-7.1 7.1-2.2z" fill="none"/><path d="M14.2 14.2l4.5 4.5"/><rect x="14.5" y="4.5" width="6" height="6" rx="1.2" fill="none" stroke-dasharray="1.8,1.6" stroke-width="1.6"/>',
            del:    '<polyline points="3,6 5,6 21,6"/><path d="M19 6v14a2 2 0 0 1-2 2H7a2 2 0 0 1-2-2V6m3 0V4a2 2 0 0 1 2-2h4a2 2 0 0 1 2 2v2"/>',
            movea:  '<path d="M5 9l4-4 4 4"/><path d="M9 5v14"/><path d="M19 15l-4 4-4-4"/><path d="M15 19V5"/>',
            undo:   '<polyline points="1 4 1 10 7 10"/><path d="M3.51 15a9 9 0 1 0 2.13-9.36L1 10"/>',
            redo:   '<polyline points="23 4 23 10 17 10"/><path d="M20.49 15a9 9 0 1 1-2.12-9.36L23 10"/>',
            clean:  '<rect x="3" y="3" width="18" height="18" rx="2"/><line x1="9" y1="9" x2="15" y2="15"/><line x1="15" y1="9" x2="9" y2="15"/>',
            'new':  '<rect x="5" y="3" width="14" height="18" rx="2" fill="none"/><line x1="12" y1="9" x2="12" y2="15"/><line x1="9" y1="12" x2="15" y2="12"/>',
            react:  '<line x1="5" y1="12" x2="19" y2="12"/><polyline points="15 8 19 12 15 16"/>',
            '123':  '<path d="M4 15s1-1 4-1 5 2 8 2 4-1 4-1V3s-1 1-4 1-5-2-8-2-4 1-4 1z"/><line x1="4" y1="22" x2="4" y2="15"/>',
            validate: '<path d="M22 11.08V12a10 10 0 1 1-5.93-9.14"/><polyline points="22 4 12 14.01 9 11.01"/>',
            smarts:   '<circle cx="12" cy="12" r="8" stroke-dasharray="3,2"/><text x="12" y="15" font-size="8" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">S</text>',
            mcs:      '<circle cx="8" cy="10" r="6"/><circle cx="16" cy="14" r="6"/><path d="M12 7v10" stroke-dasharray="2,1" opacity="0.5"/><circle cx="12" cy="12" r="3" fill="currentColor" opacity="0.25" stroke="none"/>',
            simsearch:'<circle cx="10.5" cy="10.5" r="7" stroke-width="1.6"/><line x1="15.8" y1="15.8" x2="21" y2="21" stroke-width="2.2"/><line x1="8" y1="7" x2="12" y2="7" stroke-width="1.2"/><line x1="12" y1="7" x2="13.5" y2="10.5" stroke-width="1.2"/><line x1="13.5" y1="10.5" x2="10.5" y2="13" stroke-width="1.2"/><line x1="10.5" y1="13" x2="7" y2="10.5" stroke-width="1.2"/><line x1="7" y1="10.5" x2="8" y2="7" stroke-width="1.2"/><circle cx="8" cy="7" r="1.2" fill="currentColor" stroke="none"/><circle cx="12" cy="7" r="1.2" fill="currentColor" stroke="none"/><circle cx="13.5" cy="10.5" r="1.2" fill="currentColor" stroke="none"/><circle cx="10.5" cy="13" r="1.2" fill="currentColor" stroke="none"/><circle cx="7" cy="10.5" r="1.2" fill="currentColor" stroke="none"/>',
            autolayout: '<polygon points="8.2,5 3.8,7.6 3.8,12.8 8.2,15.4 12.6,12.8 12.6,7.6" fill="none"/><circle cx="8.2" cy="10.2" r="2.9" fill="none" stroke-dasharray="1.8,1.5" opacity="0.8"/><path d="M17 4.2l0.8 1.8 1.8 0.8-1.8 0.8L17 9.4l-0.8-1.8-1.8-0.8 1.8-0.8z" fill="currentColor" stroke="none"/><path d="M14.2 17.2a5.2 5.2 0 0 0 5.1-4.1"/><polyline points="19.6 16.3 19.3 13.1 16.2 13.4"/>',
            zoomin:  '<circle cx="11" cy="11" r="8"/><line x1="21" y1="21" x2="16.65" y2="16.65"/><line x1="11" y1="8" x2="11" y2="14"/><line x1="8" y1="11" x2="14" y2="11"/>',
            zoomout: '<circle cx="11" cy="11" r="8"/><line x1="21" y1="21" x2="16.65" y2="16.65"/><line x1="8" y1="11" x2="14" y2="11"/>',
            zoomfit: '<polyline points="15 3 21 3 21 9"/><polyline points="9 21 3 21 3 15"/><polyline points="21 15 21 21 15 21"/><polyline points="3 9 3 3 9 3"/>',
            ciprs: '<text x="3" y="14" font-size="9" fill="currentColor" font-weight="bold" font-style="italic">R</text><text x="11" y="14" font-size="7" fill="currentColor">/</text><text x="14" y="14" font-size="9" fill="currentColor" font-weight="bold" font-style="italic">S</text>',
            cipez: '<text x="3" y="14" font-size="9" fill="currentColor" font-weight="bold" font-style="italic">E</text><text x="11" y="14" font-size="7" fill="currentColor">/</text><text x="14" y="14" font-size="9" fill="currentColor" font-weight="bold" font-style="italic">Z</text>',
            toggleh: '<text x="7" y="16" font-size="14" fill="currentColor" font-weight="bold">H</text>',
            togglearo: '<circle cx="12" cy="12" r="6" stroke-dasharray="3,2"/><circle cx="12" cy="12" r="2" fill="currentColor" stroke="none"/>',
            name: '<text x="12" y="16" font-size="11" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">Aa</text>',
            svg: '<rect x="3" y="3" width="18" height="18" rx="2"/><text x="12" y="15" font-size="8" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">SVG</text>',
            png: '<rect x="3" y="3" width="18" height="18" rx="2"/><text x="12" y="15" font-size="8" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">PNG</text>',
            print: '<polyline points="6 9 6 2 18 2 18 9"/><path d="M6 18H4a2 2 0 0 1-2-2v-5a2 2 0 0 1 2-2h16a2 2 0 0 1 2 2v5a2 2 0 0 1-2 2h-2"/><rect x="6" y="14" width="12" height="8"/>',
            copy: '<rect x="9" y="9" width="13" height="13" rx="2"/><path d="M5 15H4a2 2 0 0 1-2-2V4a2 2 0 0 1 2-2h9a2 2 0 0 1 2 2v1"/>',
            ptable: '<text x="4" y="10" font-size="7" fill="currentColor" font-weight="bold" stroke="none">Pt</text><rect x="2" y="12" width="20" height="10" rx="2" stroke="currentColor" fill="none" stroke-width="1"/>',
            fg: '<text x="12" y="10" font-size="7" fill="currentColor" font-weight="bold" stroke="none" text-anchor="middle">Fg</text><rect x="3" y="12" width="8" height="6" rx="1" stroke="currentColor" fill="none" stroke-width="0.8"/><rect x="13" y="12" width="8" height="6" rx="1" stroke="currentColor" fill="none" stroke-width="0.8"/><rect x="3" y="19" width="8" height="3" rx="1" stroke="currentColor" fill="none" stroke-width="0.8"/>',
            rdtautomap: '<line x1="4" y1="12" x2="20" y2="12"/><polyline points="16 8 20 12 16 16"/><circle cx="6" cy="6" r="1.6" fill="currentColor" stroke="none"/><circle cx="18" cy="18" r="1.6" fill="currentColor" stroke="none"/><path d="M6 6 L9 9" stroke-dasharray="2,1.4" opacity="0.7"/><path d="M18 18 L15 15" stroke-dasharray="2,1.4" opacity="0.7"/>',
            togglecolors: '<circle cx="7" cy="9" r="3.5" fill="#a5d8d2" stroke="none"/><circle cx="14" cy="9" r="3.5" fill="#fbd5a5" stroke="none"/><circle cx="10.5" cy="15" r="3.5" fill="#c7e8b9" stroke="none"/>',
            togglepairs: '<rect x="3" y="6" width="7" height="12" rx="1" fill="none"/><rect x="14" y="6" width="7" height="12" rx="1" fill="none"/><line x1="10" y1="12" x2="14" y2="12" stroke-dasharray="2,1.5"/>',
            // v1.4.3: customize icon — sliders / preferences glyph
            customize: '<line x1="4" y1="6" x2="14" y2="6"/><circle cx="16" cy="6" r="2" fill="white"/><line x1="4" y1="12" x2="9" y2="12"/><circle cx="11" cy="12" r="2" fill="white"/><line x1="4" y1="18" x2="16" y2="18"/><circle cx="18" cy="18" r="2" fill="white"/>',
            // v2.4.4: shortcuts — a small keyboard glyph (decorative; aria-hidden
            // on the <svg> wrapper). A keyboard outline with a few key dots and a
            // wide space-bar; not a pictographic emoji.
            open: '<path d="M3 7a2 2 0 0 1 2-2h4l2 2h8a2 2 0 0 1 2 2v1" fill="none"/><path d="M3 7v11a2 2 0 0 0 2 2h13l3-9H7l-3 9" fill="none"/>',
            save: '<path d="M5 3h11l3 3v13a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2z" fill="none"/><path d="M7 3v5h8V3" fill="none"/><rect x="7" y="13" width="10" height="6" rx="1" fill="none"/>',
            chargeplus: '<circle cx="12" cy="12" r="8" fill="none"/><line x1="12" y1="8" x2="12" y2="16"/><line x1="8" y1="12" x2="16" y2="12"/>',
            chargeminus: '<circle cx="12" cy="12" r="8" fill="none"/><line x1="8" y1="12" x2="16" y2="12"/>',
            rgroup: '<text x="12" y="16" font-size="11" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">R#</text>',
            rgroupdef: '<rect x="2.5" y="5" width="19" height="14" rx="3" fill="none" stroke-width="1.4" stroke-dasharray="2.5,2"/><text x="12" y="15.5" font-size="9" fill="currentColor" stroke="none" text-anchor="middle" font-weight="bold">R=</text>',
            attachpt: '<line x1="4" y1="12" x2="13" y2="12"/><path d="M14 5l3 2.3-3 2.3 3 2.4-3 2.3 3 2.4-3 2.3" fill="none" stroke-width="1.6"/>',
            multicentre: '<polygon points="9,5 3,8.5 3,15.5 9,19 15,15.5 15,8.5" fill="none" stroke-width="1.6"/><circle cx="9" cy="12" r="1.6" fill="currentColor" stroke="none"/><line x1="9" y1="12" x2="21" y2="12"/><circle cx="3" cy="8.5" r="1.6" fill="none" stroke-width="1.2" stroke-dasharray="1.2,1"/><circle cx="3" cy="15.5" r="1.6" fill="none" stroke-width="1.2" stroke-dasharray="1.2,1"/>',
            textnote: '<polyline points="5 7 5 4 19 4 19 7" fill="none"/><line x1="12" y1="4" x2="12" y2="20"/><line x1="9" y1="20" x2="15" y2="20"/>',
            title: '<rect x="3" y="5" width="18" height="14" rx="2" fill="none"/><line x1="7" y1="10" x2="17" y2="10"/><line x1="7" y1="14" x2="13" y2="14"/>',
            shortcuts: '<rect x="2" y="6" width="20" height="12" rx="2" fill="none"/><line x1="6" y1="10" x2="6.01" y2="10"/><line x1="10" y1="10" x2="10.01" y2="10"/><line x1="14" y1="10" x2="14.01" y2="10"/><line x1="18" y1="10" x2="18.01" y2="10"/><line x1="8" y1="14" x2="16" y2="14"/>'
        };
        var svg = icons[item.icon] || icons[item.id] || '';
        return '<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="' + BRAND_COLOR + '" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">' + svg + '</svg>';
    };

    MolEditor.prototype._highlightToolbarButton = function(activeId) {
        // Clear atom bar selection when a non-atom tool is chosen
        if (activeId !== 'atom') {
            for (var sym in this._atomBarButtons) {
                var ab = this._atomBarButtons[sym];
                ab.classList.remove('active');
                if (ab.hasAttribute('aria-pressed')) ab.setAttribute('aria-pressed', 'false');
            }
        }

        for (var id in this._toolbarButtons) {
            var btn = this._toolbarButtons[id];
            if (id === '_rings_toggle') continue; // managed separately
            var pressed = (id === activeId);
            if (pressed) {
                btn.classList.add('active');
            } else {
                btn.classList.remove('active');
            }
            // Reflect state for assistive tech on toggle buttons
            if (btn.hasAttribute('aria-pressed')) {
                btn.setAttribute('aria-pressed', pressed ? 'true' : 'false');
            }
        }

        // If a ring was selected, also highlight the rings toggle
        var ringsToggle = this._toolbarButtons['_rings_toggle'];
        if (ringsToggle) {
            var isRing = (activeId && activeId.indexOf('ring') === 0);
            if (isRing) {
                ringsToggle.classList.add('active');
            } else {
                ringsToggle.classList.remove('active');
            }
        }
    };

    // =========================================================================
    // Tool management
    // =========================================================================
    MolEditor.prototype._setTool = function(toolName, arg) {
        if (this._currentTool) this._currentTool.deactivate();
        this._currentToolName = toolName;
        if (toolName === 'ring') { this._currentRingSize = arg || 6; }

        switch (toolName) {
            case 'atom':    this._currentTool = new EditorTools.AtomTool(this, this._currentElement); break;
            case 'bond':    this._currentTool = new EditorTools.BondTool(this); break;
            case 'select':  this._currentTool = new EditorTools.SelectTool(this); break;
            case 'delete':  this._currentTool = new EditorTools.DeleteTool(this); break;
            case 'move':    this._currentTool = new EditorTools.MoveTool(this); break;
            case 'panmol':  this._currentTool = new EditorTools.PanTool(this); break;
            case 'ring':    this._currentTool = new EditorTools.RingTool(this, arg || 6); break;
            case 'chain':   this._currentTool = new EditorTools.ChainTool(this); break;
            case 'stereo':  this._currentTool = new EditorTools.StereoBondTool(this); break;
            case 'reaction':this._currentTool = new EditorTools.ReactionTool(this); break;
            case 'mapping': this._currentTool = new EditorTools.MapTool(this); break;
            // v2.0.29: IUPAC mechanism curly arrows (pair / single).
            case 'curly-pair':   this._currentTool = new EditorTools.CurlyArrowTool(this, 'pair'); break;
            case 'curly-single': this._currentTool = new EditorTools.CurlyArrowTool(this, 'single'); break;
            case 'chargeplus':  this._currentTool = new EditorTools.ChargeTool(this, 1); break;
            case 'chargeminus': this._currentTool = new EditorTools.ChargeTool(this, -1); break;
            case 'rgroup':      this._currentTool = new EditorTools.RGroupTool(this); break;
            case 'attachpt':    this._currentTool = new EditorTools.AttachPointTool(this); break;
            case 'rgroupdef':   this._currentTool = new EditorTools.RGroupMemberTool(this); break;
            case 'multicentre': this._currentTool = new EditorTools.MulticentreTool(this); break;
            case 'textnote':    this._currentTool = new EditorTools.NoteTool(this); break;
            default:        this._currentTool = new EditorTools.SelectTool(this); break;
        }
        this._currentTool.activate();
        this._highlightToolbarButton(toolName);
    };

    // =========================================================================
    // v2.4.4 — keyboard-shortcut helpers
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Gate for the editor keyboard shortcuts. Returns false (shortcuts do NOT
     * fire) when:
     *   - the event target is an editable / interactive control — a text input,
     *     textarea, contenteditable, native <select>, button, link, or ARIA
     *     widget — so typing a molecule name or a SMILES string is never
     *     hijacked by a single-letter element / bond shortcut;
     *   - an editor-owned modal (the shortcuts cheat-sheet or the Customize
     *     panel) is open — those dialogs own their own keys (incl. Esc);
     *   - the editor is hosted inside an OPEN focus lens. The lens marks its
     *     wrapper `.wb-editor-wrap` with role="dialog" while open (v2.3.4); when
     *     that is present the lens owns Esc (it commits the structure), so the
     *     editor-level shortcuts stand down to avoid double-handling. This is a
     *     structural, dependency-free check — MolEditor never imports the
     *     workbench `_lens`.
     */
    MolEditor.prototype._isShortcutContext = function(target) {
        if (this._destroyed) return false;
        if (this._options && this._options.depict) return false;   // read-only depiction
        if (this._shortcutOverlay || this._customizeOverlay) return false;
        if (target && target.closest) {
            if (target.closest(
                'input,textarea,select,button,a,[contenteditable="true"],' +
                '[role="button"],[role="tab"],[role="menuitem"],[role="dialog"]'
            )) return false;
        }
        // Defer to an open focus lens (it owns Esc / Ctrl+Z while editing a node).
        var c = this._container;
        if (c && c.closest) {
            var wrap = c.closest('.wb-editor-wrap');
            if (wrap && wrap.getAttribute && wrap.getAttribute('role') === 'dialog') {
                return false;
            }
        }
        return true;
    };

    /**
     * Arm the bond tool with a specific order (1=single, 2=double, 3=triple)
     * and mirror the active state onto the matching toolbar button — exactly
     * what clicking Single / Double / Triple does, so the hotkey and the button
     * stay in lockstep.
     */
    MolEditor.prototype._setBondToolType = function(bondType) {
        var ID_BY_TYPE = { 1: 'single', 2: 'double', 3: 'triple' };
        var id = ID_BY_TYPE[bondType];
        if (!id) return;
        this._setTool('bond');
        if (this._currentTool) this._currentTool.bondType = bondType;
        this._highlightToolbarButton(id);
        var NAME = { 1: 'Single', 2: 'Double', 3: 'Triple' };
        this.showInfo(NAME[bondType] + ' bond tool');
    };

    /**
     * Element-letter shortcut. If an atom is hovered (cursor over it) or one or
     * more atoms are selected, change those atoms' element in place (one undo
     * step). Otherwise arm the atom tool pre-loaded with that element so the
     * next click draws it — mirroring the atom-bar button behaviour.
     */
    MolEditor.prototype._applyElementShortcut = function(symbol) {
        var mol = this.molecule;
        var targets = [];
        var i;
        // Prefer an explicit selection; fall back to the hovered atom.
        for (i = 0; i < mol.atoms.length; i++) {
            if (mol.atoms[i].selected) targets.push(mol.atoms[i]);
        }
        if (targets.length === 0 && this._hoverAtomId != null) {
            var hov = mol.getAtom ? mol.getAtom(this._hoverAtomId) : null;
            if (hov) targets.push(hov);
        }
        if (targets.length > 0) {
            var changed = 0;
            this.saveHistory();
            for (i = 0; i < targets.length; i++) {
                if (targets[i].symbol !== symbol) { targets[i].symbol = symbol; changed++; }
            }
            if (changed > 0) {
                this.changed();
                this.showInfo('Set ' + changed + ' atom' + (changed === 1 ? '' : 's') + ' to ' + symbol);
            } else {
                // Nothing actually changed — drop the speculative history frame.
                if (this.history && this.history.canUndo && this.history.canUndo()) {
                    this.history.undo(mol);
                }
            }
            return;
        }
        // No target — arm the atom tool with this element (like clicking the bar).
        this._currentElement = symbol;
        this._setTool('atom');
        if (this._currentTool) this._currentTool.symbol = symbol;
        this._highlightAtomButton(symbol);
        this.showInfo(symbol + ' atom tool');
    };

    /**
     * Select every atom and bond (Ctrl/Cmd+A). Switches to the Select tool so
     * the freshly-selected structure can be moved / deleted, then re-renders.
     */
    MolEditor.prototype._selectAll = function() {
        var mol = this.molecule;
        if (mol.atoms.length === 0 && mol.bonds.length === 0) {
            this.showInfo('Nothing to select');
            return;
        }
        var i;
        for (i = 0; i < mol.atoms.length; i++) mol.atoms[i].selected = true;
        for (i = 0; i < mol.bonds.length; i++) mol.bonds[i].selected = true;
        if (this._currentToolName !== 'select') this._setTool('select');
        this.render();
        this.showInfo('Selected ' + mol.atoms.length + ' atom' +
            (mol.atoms.length === 1 ? '' : 's'));
    };

    /**
     * Delete via keyboard (Del / Backspace). Removes the current selection;
     * if nothing is selected, removes the atom or bond under the cursor. When
     * neither applies and a non-delete tool is armed, falls back to arming the
     * Delete tool (the long-standing behaviour) so a subsequent click deletes.
     */
    MolEditor.prototype._deleteViaKeyboard = function() {
        var mol = this.molecule;
        var atomsToRemove = [];
        var bondsToRemove = [];
        var i;
        for (i = 0; i < mol.atoms.length; i++) {
            if (mol.atoms[i].selected) atomsToRemove.push(mol.atoms[i].id);
        }
        for (i = 0; i < mol.bonds.length; i++) {
            if (mol.bonds[i].selected) bondsToRemove.push(mol.bonds[i].id);
        }
        // Nothing selected — fall back to the hovered atom/bond.
        if (atomsToRemove.length === 0 && bondsToRemove.length === 0) {
            if (this._hoverAtomId != null) {
                atomsToRemove.push(this._hoverAtomId);
            } else if (this._hoverBondId != null) {
                bondsToRemove.push(this._hoverBondId);
            }
        }
        if (atomsToRemove.length > 0 || bondsToRemove.length > 0) {
            this.saveHistory();
            for (i = 0; i < bondsToRemove.length; i++) mol.removeBond(bondsToRemove[i]);
            for (i = 0; i < atomsToRemove.length; i++) mol.removeAtom(atomsToRemove[i]);
            this.changed();
            var msg = [];
            if (atomsToRemove.length) msg.push(atomsToRemove.length + ' atom' + (atomsToRemove.length === 1 ? '' : 's'));
            if (bondsToRemove.length) msg.push(bondsToRemove.length + ' bond' + (bondsToRemove.length === 1 ? '' : 's'));
            this.showInfo(msg.join(' and ') + ' deleted');
            return;
        }
        // Nothing to act on — arm the Delete tool unless it is already active.
        if (this._currentToolName !== 'delete') this._setTool('delete');
    };

    // =====================================================================
    // v2.4.9 (Phase B accessibility): KEYBOARD BUILD MODE — directional atom
    // placement, so the draw canvas is OPERABLE without a mouse. v2.3.7 made it
    // reachable + described (role=img) and explicitly deferred this. Press Enter
    // on the focused canvas to enter build mode; the canvas flips to
    // role=application ONLY while the mode is active (so the AT routes keys to
    // us, never promising key handling we do not implement when idle):
    //   Arrow keys  grow a bonded atom from the current atom in that direction,
    //               or bond to an atom already there (ring closure)
    //   Enter       grow again in the last direction
    //   C/N/O/...   set the element (retypes the current atom)
    //   1/2/3       bond order for the next growth
    //   Delete      remove the current atom (a neighbour becomes current)
    //   Escape      leave build mode (role reverts to img)
    // The "current atom" is the SELECTED atom, so the existing selection
    // highlight is the visible cursor and no new canvas rendering is needed.
    // Every step is announced through the polite aria-live region, reusing
    // canvasDescription() so a screen-reader hears the running structure.
    // =====================================================================
    var KB_ELEMENT_NAMES = {
        C: 'Carbon', N: 'Nitrogen', O: 'Oxygen', S: 'Sulfur', P: 'Phosphorus',
        F: 'Fluorine', Cl: 'Chlorine', Br: 'Bromine', I: 'Iodine', H: 'Hydrogen', B: 'Boron'
    };
    var KB_BOND_NAMES = { 1: 'single', 2: 'double', 3: 'triple' };
    function _kbElementName(sym) { return KB_ELEMENT_NAMES[sym] || sym; }
    function _kbDirName(dir) {
        if (dir.dy < 0) return 'up';
        if (dir.dy > 0) return 'down';
        if (dir.dx < 0) return 'left';
        return 'right';
    }

    MolEditor.prototype._kbAnnounce = function(msg) {
        if (this._kbLive) { this._kbLive.textContent = msg; }
        if (typeof this.showInfo === 'function') { this.showInfo(msg); }
    };

    // Make `id` the single current atom (selected); clear every other
    // atom/bond selection so the highlight tracks exactly the build cursor.
    MolEditor.prototype._kbSetCurrent = function(id) {
        var mol = this.molecule, i;
        for (i = 0; i < mol.atoms.length; i++) { mol.atoms[i].selected = false; }
        for (i = 0; i < mol.bonds.length; i++) { mol.bonds[i].selected = false; }
        this._kbCurrentAtomId = (id == null) ? null : id;
        if (id != null && mol.getAtom) {
            var a = mol.getAtom(id);
            if (a) { a.selected = true; }
        }
    };

    // Nearest atom to (x,y) within `radius` world units, excluding `exceptId`.
    MolEditor.prototype._kbAtomNear = function(x, y, radius, exceptId) {
        var mol = this.molecule, best = null, bestD = radius * radius;
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            if (exceptId != null && a.id === exceptId) continue;
            var dx = a.x - x, dy = a.y - y, d = dx * dx + dy * dy;
            if (d <= bestD) { bestD = d; best = a; }
        }
        return best;
    };

    MolEditor.prototype._kbAreBonded = function(a, b) {
        var bonds = this.molecule.bonds;
        for (var i = 0; i < bonds.length; i++) {
            var bd = bonds[i];
            if ((bd.atom1 === a && bd.atom2 === b) || (bd.atom1 === b && bd.atom2 === a)) return true;
        }
        return false;
    };

    MolEditor.prototype._enterKeyboardBuild = function() {
        if (this._kbBuildMode) return;
        this._kbBuildMode = true;
        if (this._kbElement == null) this._kbElement = 'C';
        if (this._kbBondType == null) this._kbBondType = 1;
        if (!this._kbLastDir) this._kbLastDir = { dx: 1, dy: 0 };
        if (this._drawArea && this._drawArea.setAttribute) {
            this._drawArea.setAttribute('role', 'application');
            this._drawArea.setAttribute('aria-label',
                'Keyboard build mode. Arrow keys grow a bond from the current atom; ' +
                'letter keys set the element; 1, 2 or 3 set the bond order; ' +
                'Delete removes the current atom; Escape leaves build mode.');
        }
        var mol = this.molecule;
        if (mol.atoms.length) {
            this._kbSetCurrent(mol.atoms[mol.atoms.length - 1].id);
            this.render();
            var c = mol.getAtom(this._kbCurrentAtomId);
            this._kbAnnounce('Keyboard build mode on. Current atom ' +
                (c ? _kbElementName(c.symbol) : '') + '. ' + this.canvasDescription() +
                '. Arrow keys grow a bond.');
        } else {
            this._kbSetCurrent(null);
            this._kbAnnounce('Keyboard build mode on. Empty canvas. Press an arrow key or ' +
                'Enter to place the first ' + _kbElementName(this._kbElement) + ' atom.');
        }
        if (this._drawArea && this._drawArea.focus) { try { this._drawArea.focus(); } catch (e) {} }
    };

    MolEditor.prototype._exitKeyboardBuild = function() {
        if (!this._kbBuildMode) return;
        this._kbBuildMode = false;
        if (this._drawArea && this._drawArea.setAttribute) {
            this._drawArea.setAttribute('role', 'img');
        }
        this._kbSetCurrent(null);
        this.render();
        this._updateCanvasDescription();
        this._kbAnnounce('Keyboard build mode off.');
    };

    // Grow a bonded atom from the current atom in `dir` (unit dx/dy). With no
    // current atom (empty canvas) this places the first atom at the origin.
    MolEditor.prototype._kbGrow = function(dir) {
        var mol = this.molecule;
        var BL = (typeof Molecule !== 'undefined' && Molecule.BOND_LENGTH) ? Molecule.BOND_LENGTH : 30;
        var cur = (this._kbCurrentAtomId != null && mol.getAtom) ? mol.getAtom(this._kbCurrentAtomId) : null;
        if (!cur) {
            this.saveHistory();
            var first = mol.addAtom(this._kbElement, 0, 0);
            this._kbSetCurrent(first.id);
            this._kbLastDir = dir;
            this.changed();
            this._kbAnnounce(_kbElementName(this._kbElement) + ' placed. ' +
                this.canvasDescription() + '. Arrow keys grow a bond.');
            return;
        }
        var tx = cur.x + dir.dx * BL;
        var ty = cur.y + dir.dy * BL;
        var hit = this._kbAtomNear(tx, ty, BL * 0.5, cur.id);
        this.saveHistory();
        if (hit) {
            if (!this._kbAreBonded(cur.id, hit.id)) { mol.addBond(cur.id, hit.id, this._kbBondType); }
            this._kbSetCurrent(hit.id);
            this._kbLastDir = dir;
            this.changed();
            this._kbAnnounce('Bonded ' + (KB_BOND_NAMES[this._kbBondType] || '') + ' to existing ' +
                _kbElementName(hit.symbol) + ' ' + _kbDirName(dir) + '. ' + this.canvasDescription() + '.');
            return;
        }
        var na = mol.addAtom(this._kbElement, tx, ty);
        mol.addBond(cur.id, na.id, this._kbBondType);
        this._kbSetCurrent(na.id);
        this._kbLastDir = dir;
        this.changed();
        this._kbAnnounce(_kbElementName(this._kbElement) + ' added ' + _kbDirName(dir) + ', ' +
            (KB_BOND_NAMES[this._kbBondType] || '') + ' bond. ' + this.canvasDescription() + '.');
    };

    MolEditor.prototype._kbSetElementForBuild = function(sym) {
        this._kbElement = sym;
        var mol = this.molecule;
        var cur = (this._kbCurrentAtomId != null && mol.getAtom) ? mol.getAtom(this._kbCurrentAtomId) : null;
        if (cur && cur.symbol !== sym) {
            this.saveHistory();
            cur.symbol = sym;
            this.changed();
            this._kbAnnounce('Current atom set to ' + _kbElementName(sym) + '. ' + this.canvasDescription() + '.');
        } else {
            this._kbAnnounce('Element for the next atom: ' + _kbElementName(sym) + '.');
        }
    };

    MolEditor.prototype._kbDeleteCurrent = function() {
        var mol = this.molecule;
        var cur = (this._kbCurrentAtomId != null && mol.getAtom) ? mol.getAtom(this._kbCurrentAtomId) : null;
        if (!cur) { this._kbAnnounce('No current atom to delete.'); return; }
        var neighbours = (mol.getNeighbors ? mol.getNeighbors(cur.id) : []);
        var nextId = (neighbours && neighbours.length) ? neighbours[0] : null;
        this.saveHistory();
        mol.removeAtom(cur.id);
        if (nextId != null && mol.getAtom && mol.getAtom(nextId)) {
            this._kbSetCurrent(nextId);
        } else if (mol.atoms.length) {
            this._kbSetCurrent(mol.atoms[mol.atoms.length - 1].id);
        } else {
            this._kbSetCurrent(null);
        }
        this.changed();
        this._kbAnnounce('Atom deleted. ' + this.canvasDescription() + '.');
    };

    MolEditor.prototype._doAction = function(action) {
        switch (action) {
            case 'undo':
                var state = this.history.undo(this.molecule);
                if (state) { this._restoreMolecule(state); this.render(); this._updateCanvasDescription(); this._updateNameStatus(); this._fireCallback('AfterStructureModified'); }
                break;
            case 'redo':
                state = this.history.redo(this.molecule);
                if (state) { this._restoreMolecule(state); this.render(); this._updateCanvasDescription(); this._updateNameStatus(); this._fireCallback('AfterStructureModified'); }
                break;
            case 'clear':
                this.saveHistory();
                this.molecule.clear();
                // v1.4.0: dropping the molecule also drops any pair-highlight
                // boxes the renderer may be holding from a previous Auto-map.
                this.clearComponentPairs();
                this.changed();
                break;
            case 'new':
                // v1.7.1: prominent one-click "start fresh" entry point.
                // Saves history (so user can Ctrl+Z to recover the previous
                // molecule), clears the canvas, drops any displayed name +
                // pair highlights, returns the active tool to Select (the
                // home tool — see v1.6.2). Distinct from Clear in intent
                // only: New is what users look for when starting a new
                // molecule; Clear is what they look for inside Edit when
                // they want to wipe the current canvas mid-session.
                if (!this.molecule.isEmpty()) this.saveHistory();
                this.molecule.clear();
                this.molecule.name = '';
                if (this.renderer) this.renderer.showMolName = false;
                this.clearComponentPairs();
                this.changed();
                this._setTool('select');
                this.showInfo('New canvas');
                break;
            case 'validate':
                this._promptValidateSmiles();
                break;
            case 'smarts':
                this._promptSmartsSearch();
                break;
            case 'mcs':
                this._promptMCS();
                break;
            case 'togglemap':
                var on = this.toggleMapNumbers();
                var tmBtn = this._toolbarButtons['togglemap'];
                if (tmBtn) tmBtn.style.opacity = on ? '1' : '0.4';
                this.showInfo(on ? 'Mapping numbers shown' : 'Mapping numbers hidden');
                break;
            case 'rdtautomap':
                this._runRdtAutoMap();
                break;
            case 'togglepairs':
                var ppOn = this.toggleComponentPairs();
                var ppBtn = this._toolbarButtons['togglepairs'];
                if (ppBtn) ppBtn.style.opacity = ppOn ? '1' : '0.4';
                this.showInfo(ppOn ? 'Pair highlight shown' : 'Pair highlight hidden');
                break;
            case 'togglecolors':
                var caOn = this.toggleColorAtoms();
                var caBtn = this._toolbarButtons['togglecolors'];
                if (caBtn) caBtn.style.opacity = caOn ? '1' : '0.4';
                this.showInfo(caOn ? 'Atom colours shown' : 'Atom colours hidden');
                break;
            case 'simsearch':
                this._promptSimSearch();
                break;
            case 'ciprs':
                this.renderer.showCipRS = !this.renderer.showCipRS;
                var rsBtn = this._toolbarButtons['ciprs'];
                if (rsBtn) rsBtn.style.opacity = this.renderer.showCipRS ? '1' : '0.4';
                this.render();
                this.showInfo(this.renderer.showCipRS ? 'R/S stereo labels shown' : 'R/S labels hidden');
                break;
            case 'cipez':
                this.renderer.showCipEZ = !this.renderer.showCipEZ;
                var ezBtn = this._toolbarButtons['cipez'];
                if (ezBtn) ezBtn.style.opacity = this.renderer.showCipEZ ? '1' : '0.4';
                this.render();
                this.showInfo(this.renderer.showCipEZ ? 'E/Z stereo labels shown' : 'E/Z labels hidden');
                break;
            case 'toggleh':
                this.renderer.showHydrogens = !this.renderer.showHydrogens;
                var hBtn = this._toolbarButtons['toggleh'];
                if (hBtn) hBtn.style.opacity = this.renderer.showHydrogens ? '1' : '0.4';
                this.render();
                this.showInfo(this.renderer.showHydrogens ? 'Hydrogens shown' : 'Hydrogens hidden');
                break;
            case 'togglearo':
                this._aromaticStyle = this._aromaticStyle === 'circle' ? 'kekule' : 'circle';
                this.renderer.aromaticStyle = this._aromaticStyle;
                var aroBtn = this._toolbarButtons['togglearo'];
                if (aroBtn) aroBtn.style.opacity = this._aromaticStyle === 'circle' ? '1' : '0.4';
                this.render();
                this.showInfo(this._aromaticStyle === 'circle' ? 'Aromatic circles shown' : 'Kekul\u00e9 bonds shown');
                break;
            case 'autolayout':
                this._autoLayout();
                break;
            case 'zoomin':
                this.renderer.scale = Math.min(5, this.renderer.scale * 1.25);
                this.render();
                break;
            case 'zoomout':
                this.renderer.scale = Math.max(0.2, this.renderer.scale * 0.8);
                this.render();
                break;
            case 'zoomfit':
                this._zoomToFit();
                break;
            case 'name':
                this._toggleOrEditMolName();
                break;
            case 'exportsvg':
                this._exportSVGWithImageExport();
                break;
            case 'exportpng':
                this._exportPNGWithImageExport();
                break;
            case 'exportprint':
                this._exportPrintSVG();
                break;
            case 'copyclip':
                this._copyToClipboard();
                break;
            case 'customize':
                this._openCustomizePanel();
                break;
            case 'open':
                this._openFilePicker();
                break;
            case 'save':
                this._showSaveMenu();
                break;
            case 'title':
                this._editMolNameInline();
                break;
            case 'shortcuts':
                this._showShortcutHelp();
                break;
        }
    };

    // =========================================================================
    // Mouse event handling
    // =========================================================================
    MolEditor.prototype._bindEvents = function() {
        var self = this;
        var svg = this.renderer.svg;

        // Unified pointer handler — works with mouse and touch
        function getPos(e) {
            var cx, cy;
            if (e.touches && e.touches.length > 0) {
                cx = e.touches[0].clientX;
                cy = e.touches[0].clientY;
            } else if (e.changedTouches && e.changedTouches.length > 0) {
                cx = e.changedTouches[0].clientX;
                cy = e.changedTouches[0].clientY;
            } else {
                cx = e.clientX;
                cy = e.clientY;
            }
            return self.renderer.screenToMol(cx, cy);
        }

        var lastPinchDist = 0;
        var isPinching = false;
        var lastHoverKey = '';

        function isInteractiveTarget(target) {
            if (!target || !target.closest) return false;
            return !!target.closest(
                'input,textarea,select,button,a,[contenteditable="true"],' +
                '[role="button"],[role="tab"],[role="menuitem"],[role="dialog"]'
            );
        }

        function onDown(e) {
            if (self._options.depict) return;
            if (e.touches && e.touches.length > 1) {
                isPinching = true;
                e.preventDefault();
                return;
            }
            if (e.touches) e.preventDefault(); // prevent scroll on touch
            lastHoverKey = '';
            var pos = getPos(e);
            if (self._currentTool) self._currentTool.onMouseDown(e, self.molecule, pos);
        }

        function onMove(e) {
            if (self._options.depict) return;
            if (isPinching || (e.touches && e.touches.length > 1)) {
                if (e.touches) e.preventDefault();
                return;
            }
            var pos = getPos(e);

            // Hover highlighting (mouse only — skip on touch to avoid jank)
            if (!e.touches) {
                var stickyMap = self._stickyMapNumber || 0;
                var atom = self.molecule.getAtomAt(pos.x, pos.y);
                var bond = atom ? null : self.molecule.getBondAt(pos.x, pos.y);
                var hoverKey = atom ? ('a:' + atom.id + ':' + stickyMap) :
                    (bond ? ('b:' + bond.id + ':' + stickyMap) : ('none:' + stickyMap));
                // v2.4.4: record the atom/bond under the cursor so the keyboard
                // shortcuts (element letters, Delete) can act on the hovered
                // target the way mainstream editors do. Updated on every hover
                // change; cleared to null when the cursor is over empty canvas.
                self._hoverAtomId = atom ? atom.id : null;
                self._hoverBondId = (!atom && bond) ? bond.id : null;
                if (hoverKey !== lastHoverKey) {
                    lastHoverKey = hoverKey;
                    self._clearHighlights();
                    if (stickyMap > 0) {
                        self._stickyMapNumber = stickyMap;
                        self._highlightMapPartners(stickyMap);
                    }
                    if (atom) {
                        atom.highlighted = true;
                        self._fireCallback('AtomHighlight', { atom: atom.id });
                        if (atom.mapNumber > 0 && atom.mapNumber !== stickyMap) {
                            var ids = self._highlightMapPartners(atom.mapNumber);
                            self._fireCallback('MapHighlight', { mapNumber: atom.mapNumber, atoms: ids });
                            self.showInfo('Map :' + atom.mapNumber);
                        } else if (atom.mapNumber > 0 && atom.mapNumber === stickyMap) {
                            self.showInfo('Map :' + atom.mapNumber + ' (pinned)');
                        }
                    } else if (bond) {
                        bond.highlighted = true;
                        self._fireCallback('BondHighlight', { bond: bond.id });
                    } else if (!stickyMap) {
                        self.showInfo('');
                    }
                    self.scheduleRender();
                }
            }

            if (self._currentTool) self._currentTool.onMouseMove(e, self.molecule, pos);
        }

        function onUp(e) {
            if (self._options.depict) return;
            if (isPinching) {
                if (!e.touches || e.touches.length === 0) {
                    isPinching = false;
                    lastPinchDist = 0;
                }
                if (e.cancelable) e.preventDefault();
                return;
            }
            var pos = getPos(e);
            if (self._currentTool) self._currentTool.onMouseUp(e, self.molecule, pos);
            lastHoverKey = '';
        }

        // v1.4.1 (bug-fix #4): every SVG handler is now named and stored on
        // self._svgHandlers so destroy() can remove all of them. Previous
        // versions only tracked onDown/onMove/onUp, leaving 8 anonymous
        // listeners (click, dblclick, two touchstarts, two touchmoves,
        // touchend, wheel) bound across the SVG and one ResizeObserver
        // callback. Long-running apps that rebuild editors leak each one.
        var onClick = function(e) {
            if (self._options.depict) return;
            var pos = getPos(e);
            var atom = self.molecule.getAtomAt(pos.x, pos.y);
            if (atom && atom.mapNumber > 0) {
                if (self._stickyMapNumber === atom.mapNumber) {
                    // Same mapping clicked again — unpin
                    self._clearMapHighlights();
                    self.showInfo('');
                } else {
                    // Pin this mapping
                    self._clearMapHighlights();
                    self._stickyMapNumber = atom.mapNumber;
                    var ids = self._highlightMapPartners(atom.mapNumber);
                    self._fireCallback('MapHighlight', { mapNumber: atom.mapNumber, atoms: ids, sticky: true });
                    self.showInfo('Map :' + atom.mapNumber + ' (pinned)');
                }
                self.render();
            } else if (!atom) {
                // Clicked empty space — clear sticky map highlight
                if (self._stickyMapNumber) {
                    self._clearMapHighlights();
                    self.showInfo('');
                    self.render();
                }
            }
        };
        var onDblClick = function(e) {
            if (self._options.depict) return;
            var nameBounds = self.renderer.getMolNameBounds();
            if (!nameBounds) return;
            var rect = svg.getBoundingClientRect();
            var vx = (e.clientX - rect.left) / rect.width * self.renderer.width;
            var vy = (e.clientY - rect.top) / rect.height * self.renderer.height;
            if (vx >= nameBounds.x && vx <= nameBounds.x + nameBounds.w &&
                vy >= nameBounds.y && vy <= nameBounds.y + nameBounds.h) {
                e.preventDefault();
                self._editMolNameInline();
            }
        };
        var onPinchStart = function(e) {
            if (e.touches.length === 2) {
                isPinching = true;
                var dx = e.touches[0].clientX - e.touches[1].clientX;
                var dy = e.touches[0].clientY - e.touches[1].clientY;
                lastPinchDist = Math.sqrt(dx * dx + dy * dy);
            }
        };
        var onPinchMove = function(e) {
            if (e.touches.length === 2) {
                isPinching = true;
                e.preventDefault();
                var dx = e.touches[0].clientX - e.touches[1].clientX;
                var dy = e.touches[0].clientY - e.touches[1].clientY;
                var dist = Math.sqrt(dx * dx + dy * dy);
                if (lastPinchDist > 0) {
                    var factor = dist / lastPinchDist;
                    self.renderer.scale = Math.max(0.3, Math.min(5, self.renderer.scale * factor));
                    self.scheduleRender();
                }
                lastPinchDist = dist;
            }
        };
        var onWheel = function(e) {
            e.preventDefault();
            var factor = e.deltaY > 0 ? 0.9 : 1.1;
            self.renderer.scale = Math.max(0.3, Math.min(5, self.renderer.scale * factor));
            self.scheduleRender();
        };

        // Store references for destroy(). All handlers go in one bag so the
        // teardown path is data-driven and additions stay symmetric.
        self._svgHandlers = {
            onDown: onDown, onMove: onMove, onUp: onUp,
            onClick: onClick, onDblClick: onDblClick,
            onPinchStart: onPinchStart, onPinchMove: onPinchMove,
            onWheel: onWheel
        };

        // Mouse events
        svg.addEventListener('mousedown', onDown);
        svg.addEventListener('mousemove', onMove);
        svg.addEventListener('mouseup', onUp);

        svg.addEventListener('click', onClick);
        svg.addEventListener('dblclick', onDblClick);

        // Touch events (mobile/tablet) — the SAME onDown/onMove/onUp bag also
        // serves as the touch handler. Attaching twice is intentional (one
        // listener per event type), but destroy() removes both attachments.
        svg.addEventListener('touchstart', onDown, { passive: false });
        svg.addEventListener('touchmove', onMove, { passive: false });
        svg.addEventListener('touchend', onUp);
        svg.addEventListener('touchcancel', onUp);
        svg.addEventListener('touchstart', onPinchStart, { passive: false });
        svg.addEventListener('touchmove', onPinchMove, { passive: false });
        svg.addEventListener('wheel', onWheel, { passive: false });

        // Keyboard shortcuts
        // FIX: store reference so it can be removed if editor is destroyed (prevents memory leak)
        //
        // v2.4.4: standard chemistry-editor hotkeys, brought in line with the
        // conventions chemists expect from mainstream drawing tools so BIME
        // feels familiar:
        //   1 / 2 / 3        — single / double / triple bond tool
        //   c n o s p f i h b — set the element of the hovered/selected atom,
        //                       else arm the atom tool with that element
        //   Shift+C / Shift+B — chlorine / bromine (the two-letter halogens)
        //   Esc              — return to the Select tool (the home tool)
        //   Del / Backspace  — delete the selection, else the hovered atom/bond
        //   Ctrl/Cmd+Z       — undo   ·  Ctrl/Cmd+Shift+Z / Ctrl/Cmd+Y — redo
        //   Ctrl/Cmd+A       — select all
        //   ?                — open the keyboard-shortcuts cheat-sheet
        // GUARDS (see _isShortcutContext): every shortcut is suppressed when
        // focus is in a text input / textarea / contenteditable / select (so
        // typing a label or SMILES is never hijacked), when an editor-owned
        // modal is open, and when the editor is hosted inside an OPEN focus
        // lens (there the lens owns Esc — it commits the structure — exactly
        // as before this release).
        //
        // BIME's bond model has only single/double/triple primitives (aromatic
        // is an atom/ring property surfaced through the "Ar" display toggle, not
        // a distinct bond type) and no any/query bond, so the surveyed `4`
        // (aromatic) and `0` (any) bond keys have no primitive to bind to and
        // are intentionally not mapped.
        var BOND_KEYS = { '1': 1, '2': 2, '3': 3 };
        // Lower-case element letters -> symbol. Shift combos handle the
        // two-letter halogens (Cl, Br) whose lead letter is otherwise taken.
        var ELEMENT_KEYS = {
            'c': 'C', 'n': 'N', 'o': 'O', 's': 'S', 'p': 'P',
            'f': 'F', 'i': 'I', 'h': 'H', 'b': 'B'
        };
        var SHIFT_ELEMENT_KEYS = { 'c': 'Cl', 'b': 'Br' };
        var CHARGE_KEYS = { '+': 1, '-': -1 };

        self._keydownHandler = function(e) {
            if (!self._isShortcutContext(e.target)) return;
            // v2.4.9: keyboard build mode — only while the draw canvas itself
            // holds focus, and never for Ctrl/Cmd chords (those fall through to
            // undo/redo/select-all below, so they keep working inside build mode).
            if (self._drawArea && e.target === self._drawArea && !e.ctrlKey && !e.metaKey) {
                if (!self._kbBuildMode) {
                    if (e.key === 'Enter') { e.preventDefault(); self._enterKeyboardBuild(); return; }
                } else {
                    var KBDIRS = { ArrowUp: {dx:0,dy:-1}, ArrowDown: {dx:0,dy:1}, ArrowLeft: {dx:-1,dy:0}, ArrowRight: {dx:1,dy:0} };
                    if (Object.prototype.hasOwnProperty.call(KBDIRS, e.key)) { e.preventDefault(); self._kbGrow(KBDIRS[e.key]); return; }
                    if (e.key === 'Enter') { e.preventDefault(); self._kbGrow(self._kbLastDir); return; }
                    if (e.key === 'Escape' || e.keyCode === 27) { e.preventDefault(); self._exitKeyboardBuild(); return; }
                    if (e.key === 'Delete' || e.key === 'Backspace') { e.preventDefault(); self._kbDeleteCurrent(); return; }
                    var kbl = (typeof e.key === 'string' && e.key.length === 1) ? e.key.toLowerCase() : '';
                    if (kbl && e.shiftKey && Object.prototype.hasOwnProperty.call(SHIFT_ELEMENT_KEYS, kbl)) { e.preventDefault(); self._kbSetElementForBuild(SHIFT_ELEMENT_KEYS[kbl]); return; }
                    if (kbl && !e.shiftKey && Object.prototype.hasOwnProperty.call(ELEMENT_KEYS, kbl)) { e.preventDefault(); self._kbSetElementForBuild(ELEMENT_KEYS[kbl]); return; }
                    if (Object.prototype.hasOwnProperty.call(BOND_KEYS, e.key)) { e.preventDefault(); self._kbBondType = BOND_KEYS[e.key]; self._kbAnnounce((KB_BOND_NAMES[BOND_KEYS[e.key]] || '') + ' bond for the next growth.'); return; }
                    // any other key (e.g. '?') falls through to the global shortcuts below
                }
            }
            if (e.ctrlKey || e.metaKey) {
                // KeyboardEvent.key is the SHIFTED character, so Ctrl/Cmd+Shift+Z
                // arrives as 'Z' (uppercase). Match both cases or the documented
                // redo chord (advertised on the Redo button tooltip) never fires.
                if (e.key === 'z' || e.key === 'Z') { e.preventDefault(); self._doAction(e.shiftKey ? 'redo' : 'undo'); }
                else if (e.key === 'y' || e.key === 'Y') { e.preventDefault(); self._doAction('redo'); }
                else if (e.key === 'a' || e.key === 'A') { e.preventDefault(); self._selectAll(); }
                return;
            }
            // The cheat-sheet itself is a `?` chord (Shift+/ on most layouts);
            // accept either the produced '?' character or the '/' key+shift.
            if (e.key === '?' || (e.key === '/' && e.shiftKey)) {
                e.preventDefault();
                self._showShortcutHelp();
                return;
            }
            if (e.key === 'Escape' || e.keyCode === 27) {
                // Esc returns to Select (the home tool). Only meaningful when a
                // non-Select tool is armed; switching Select->Select is a no-op
                // so we leave the event un-prevented in that case (lets any
                // outer Escape consumer, e.g. a host page, still see it).
                if (self._currentToolName && self._currentToolName !== 'select') {
                    e.preventDefault();
                    self._setTool('select');
                    self.showInfo('Select tool');
                }
                return;
            }
            if (e.key === 'Delete' || e.key === 'Backspace') {
                self._deleteViaKeyboard();
                return;
            }
            // + / - : raise or lower the charge of the hovered or selected
            // atom (the same code as the Charge + / − buttons).
            if (Object.prototype.hasOwnProperty.call(CHARGE_KEYS, e.key)) {
                e.preventDefault();
                self._applyChargeShortcut(CHARGE_KEYS[e.key]);
                return;
            }
            // Bond-type number keys: arm the matching bond tool.
            if (Object.prototype.hasOwnProperty.call(BOND_KEYS, e.key)) {
                e.preventDefault();
                self._setBondToolType(BOND_KEYS[e.key]);
                return;
            }
            // Element letters. Shift combos (Cl, Br) take precedence over the
            // bare letter so Shift+C reaches chlorine rather than carbon.
            var lower = (typeof e.key === 'string' && e.key.length === 1) ? e.key.toLowerCase() : '';
            if (lower) {
                if (e.shiftKey && Object.prototype.hasOwnProperty.call(SHIFT_ELEMENT_KEYS, lower)) {
                    e.preventDefault();
                    self._applyElementShortcut(SHIFT_ELEMENT_KEYS[lower]);
                    return;
                }
                if (!e.shiftKey && Object.prototype.hasOwnProperty.call(ELEMENT_KEYS, lower)) {
                    e.preventDefault();
                    self._applyElementShortcut(ELEMENT_KEYS[lower]);
                    return;
                }
            }
        };
        document.addEventListener('keydown', self._keydownHandler);

        // Ctrl+V paste SMILES / MOL text into editor
        self._pasteHandler = function(e) {
            if (self._destroyed) return;
            if (self._options.depict) return;
            if (isInteractiveTarget(e.target)) return;
            var text = (e.clipboardData || window.clipboardData).getData('text');
            if (text && text.trim().length > 0 && text.trim().length < 10000) {
                e.preventDefault();
                try {
                    self.readGenericMolecularInput(text.trim());
                } catch (err) {
                    self.showInfo(err.message);
                    return;
                }
                self.showInfo('Pasted: ' + text.trim().substring(0, 30) + (text.length > 30 ? '...' : ''));
            }
        };
        document.addEventListener('paste', self._pasteHandler);

        // Drag-and-drop MOL/SDF files onto the drawing area. v1.4.1 (bug-fix
        // #4): named handlers stored on self._dropHandlers so destroy() can
        // remove them.
        var container = self._drawArea;
        self._dropTarget = container;
        self._dropHandlers = {
            onDragOver: function(e) { e.preventDefault(); e.dataTransfer.dropEffect = 'copy'; },
            onDrop: function(e) {
                e.preventDefault();
                if (self._destroyed) return;
                if (self._options.depict) return;
                var file = e.dataTransfer.files[0];
                if (!file) return;
                self._loadMolecularFile(file);
            }
        };
        container.addEventListener('dragover', self._dropHandlers.onDragOver);
        container.addEventListener('drop', self._dropHandlers.onDrop);

        // Responsive resize observer
        if (typeof ResizeObserver !== 'undefined') {
            self._resizeObserver = new ResizeObserver(function() {
                var w = self._drawArea.clientWidth;
                var h = self._drawArea.clientHeight;
                if (w > 0 && h > 0) {
                    self.renderer.setSize(w, h);
                    self.scheduleRender();
                }
            });
            self._resizeObserver.observe(self._drawArea);
        }
    };

    /**
     * Tear down the editor: remove global listeners, timers, and observers.
     * v1.4.1 (bug-fix #4): now removes ALL event listeners — was previously
     * leaking 9 (click, dblclick, two touchstarts, two touchmoves, touchend,
     * wheel, dragover/drop on the drawing area).
     */
    MolEditor.prototype.destroy = function() {
        if (this._destroyed) return;
        this._destroyed = true;
        document.removeEventListener('keydown', this._keydownHandler);
        document.removeEventListener('paste', this._pasteHandler);
        // v2.4.4: tear down the shortcuts cheat-sheet if it is open so its
        // capture-phase keydown listener + overlay node do not outlive the editor.
        if (this._shortcutOverlay) { this._closeShortcutHelp(null); }
        if (this._resizeObserver) this._resizeObserver.disconnect();
        // Remove SVG event listeners
        var svg = this.renderer && this.renderer.svg;
        var h = this._svgHandlers;
        if (svg && h) {
            svg.removeEventListener('mousedown',  h.onDown);
            svg.removeEventListener('mousemove',  h.onMove);
            svg.removeEventListener('mouseup',    h.onUp);
            svg.removeEventListener('click',      h.onClick);
            svg.removeEventListener('dblclick',   h.onDblClick);
            svg.removeEventListener('touchstart', h.onDown);
            svg.removeEventListener('touchmove',  h.onMove);
            svg.removeEventListener('touchend',   h.onUp);
            svg.removeEventListener('touchcancel', h.onUp);
            svg.removeEventListener('touchstart', h.onPinchStart);
            svg.removeEventListener('touchmove',  h.onPinchMove);
            svg.removeEventListener('wheel',      h.onWheel);
        }
        // Remove drop-zone listeners on the drawing-area container.
        if (this._dropTarget && this._dropHandlers) {
            this._dropTarget.removeEventListener('dragover', this._dropHandlers.onDragOver);
            this._dropTarget.removeEventListener('drop',     this._dropHandlers.onDrop);
        }
        this._svgHandlers = null;
        this._dropHandlers = null;
        this._dropTarget = null;
    };

    MolEditor.prototype._clearHighlights = function() {
        // FIX: also clear bgColor halos. Without this, SMARTS-match teal
        // backgrounds linger after a generic highlight reset (e.g. ESC,
        // selection clear) until the next match call.
        this.molecule.atoms.forEach(function(a) {
            a.highlighted = false;
            a.mapHighlighted = false;
            a.bgColor = null;
        });
        this.molecule.bonds.forEach(function(b) {
            b.highlighted = false;
            b.bgColor = null;
        });
    };

    // -----------------------------------------------------------------
    // Atom-atom mapping cross-highlight
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // -----------------------------------------------------------------

    /**
     * Highlight all atoms sharing the given mapNumber across the molecule.
     * Sets atom.mapHighlighted = true on every atom with that map number.
     * Returns the array of matched atom ids.
     */
    MolEditor.prototype._highlightMapPartners = function(mapNumber) {
        var ids = [];
        if (!mapNumber || mapNumber <= 0) return ids;
        this.molecule.atoms.forEach(function(a) {
            if (a.mapNumber === mapNumber) {
                a.highlighted = true;
                a.mapHighlighted = true;
                ids.push(a.id);
            }
        });
        return ids;
    };

    /**
     * Clear only the map-highlight sticky state (leaves normal highlights alone).
     */
    MolEditor.prototype._clearMapHighlights = function() {
        this.molecule.atoms.forEach(function(a) { a.mapHighlighted = false; });
        this._stickyMapNumber = 0;
    };

    // =========================================================================
    // State management
    // =========================================================================
    /** Aromatic display style: 'circle' (inner dashed circle) or 'kekule' (alternating bonds). */
    MolEditor.prototype._aromaticStyle = 'circle';

    MolEditor.prototype.saveHistory = function() {
        this.history.push(this.molecule);
    };

    MolEditor.prototype.changed = function() {
        // v1.7.1: when the user edits the structure (i.e. NOT in the middle
        // of a load), invalidate the displayed molecule name. Loading
        // naphthalene then deleting a bond used to leave the "Naphthalene"
        // label on the canvas + status bar even though the structure was
        // now C(CC)CCC. The _loadingInProgress flag is set by load methods
        // (readGenericMolecularInput etc.) to suppress this auto-clear.
        if (!this._loadingInProgress) {
            // A name the user typed (Title) stays; one from a file or a
            // lookup described the old structure and goes.
            if (this.molecule && this.molecule.name && !this.molecule.nameLocked) {
                this.molecule.name = '';
                if (this.renderer) this.renderer.showMolName = false;
                if (typeof this._updateNameStatus === 'function') {
                    this._updateNameStatus();
                }
            }
        }
        // v2.0.16: keep the "+" separators between same-side reaction
        // fragments in sync as the user draws/edits a reaction by hand. Only
        // fires when a reaction arrow is present; computeReactionPlusSigns is
        // a pure read over the current fragment layout (no mutation of atoms).
        if (this.molecule && this.molecule.reactionArrow &&
            typeof this.molecule.computeReactionPlusSigns === 'function') {
            this.molecule.reactionPlusSigns =
                this.molecule.computeReactionPlusSigns(this.molecule.reactionArrow);
        }
        // An edit may move atoms: a wedge drawn by hand or read from a file
        // is read again for its centre, and the wedges drawn for the other
        // centres are chosen again, so the drawing keeps showing the stereo.
        if (this.molecule) {
            _rereadDrawnWedges(this.molecule);
            _refreshDepictedWedges(this.molecule);
        }
        this.render();
        // v2.3.7 (P1-6): refresh the draw-canvas accessible name from the SAME
        // change signal the editor already fires — no extra recompute beyond an
        // O(atoms+bonds) count, so a screen reader hears the canvas update as the
        // structure changes (atoms/bonds tally, or "empty canvas").
        this._updateCanvasDescription();
        this._fireCallback('AfterStructureModified');
    };

    // v2.3.7 (P1-6): compose + apply the live textual description of what is on
    // the canvas as the draw-area's aria-label. Kept cheap on purpose: it reads
    // the already-maintained atom/bond arrays (no SMILES canonicalisation, no
    // layout) so it can ride the existing changed() signal without adding work.
    // Shape: "Molecule drawing canvas, empty canvas" when there are no atoms,
    // otherwise "Molecule drawing canvas: <name>, <n> atom(s), <m> bond(s)" (the
    // molecule name is included when one is loaded). For a reaction the
    // reaction-arrow presence is noted so the reader knows it is a scheme.
    MolEditor.prototype._updateCanvasDescription = function() {
        if (!this._drawArea || typeof this._drawArea.setAttribute !== 'function') { return; }
        var label = this.canvasDescription();
        this._drawArea.setAttribute('aria-label', label);
    };

    MolEditor.prototype.canvasDescription = function() {
        var prefix = 'Molecule drawing canvas';
        var mol = this.molecule;
        var nAtoms = (mol && mol.atoms) ? mol.atoms.length : 0;
        if (!nAtoms) {
            return prefix + ', empty canvas';
        }
        var nBonds = (mol && mol.bonds) ? mol.bonds.length : 0;
        var parts = [];
        if (mol.name) { parts.push(mol.name); }
        parts.push(nAtoms + (nAtoms === 1 ? ' atom' : ' atoms'));
        parts.push(nBonds + (nBonds === 1 ? ' bond' : ' bonds'));
        if (mol.reactionArrow) { parts.push('reaction scheme'); }
        return prefix + ': ' + parts.join(', ');
    };

    MolEditor.prototype.render = function() {
        this.renderer.render();
    };

    MolEditor.prototype.scheduleRender = function() {
        if (this._scheduledRender || this._destroyed) return;
        var self = this;
        var raf = (typeof requestAnimationFrame === 'function')
            ? requestAnimationFrame
            : function(cb) { return setTimeout(cb, 16); };
        this._scheduledRender = true;
        raf(function() {
            self._scheduledRender = false;
            if (!self._destroyed) self.render();
        });
    };

    MolEditor.prototype._restoreMolecule = function(json) {
        this.molecule.clear();
        if (json.name !== undefined) this.molecule.name = json.name;
        // FIX: also restore MOL header program / comment lines so undo/redo
        // round-trips the full header (added when MOL load saved them).
        if (json.program !== undefined) this.molecule.program = json.program;
        if (json.comment !== undefined) this.molecule.comment = json.comment;
        var idMap = {};
        for (var i = 0; i < json.atoms.length; i++) {
            var a = json.atoms[i];
            var atom = this.molecule.addAtom(a.symbol, a.x, a.y);
            atom.charge = a.charge || 0;
            atom.isotope = a.isotope || 0;
            atom.mapNumber = a.mapNumber || 0;
            atom.hydrogens = a.hydrogens !== undefined ? a.hydrogens : -1;
            // FIX: restore aromatic flag so post-undo renders preserve aromatic styling.
            if (a.aromatic) atom.aromatic = true;
            // FIX: restore chirality (otherwise SMILES @ / @@ is silently dropped
            // on undo), CIP label, AAM cross-highlight pin and SMARTS bgColor halo.
            // Without these, undo/redo silently strips stereo and any active
            // map-partner highlight, contradicting the I/O round-trip contract.
            if (a.chirality) atom.chirality = a.chirality;
            if (a.cipLabel)  atom.cipLabel  = a.cipLabel;
            // FIX: restore radical multiplicity. Radicals from MOL `M  RAD` or
            // V3000 `RAD=` are stored on atom.radical (1=singlet, 2=doublet,
            // 3=triplet); without this, the first undo silently drops them.
            if (a.radical) atom.radical = a.radical;
            if (a.mapHighlighted) {
                atom.mapHighlighted = true;
                atom.highlighted    = true; // renderer pairs the two flags
            }
            if (a.bgColor)   atom.bgColor   = a.bgColor;
            if (a.rgroup)      atom.rgroup      = a.rgroup;
            if (a.attachPoint) atom.attachPoint = a.attachPoint;
            if (a.rgroupMember) atom.rgroupMember = a.rgroupMember;
            if (a.alias) atom.alias = a.alias;
            idMap[a.id] = atom.id;
        }
        for (var i = 0; i < json.bonds.length; i++) {
            var b = json.bonds[i];
            // FIX: use 'in' check; || would fail if the mapped id happened to be 0 (falsy)
            var a1 = (b.atom1 in idMap) ? idMap[b.atom1] : b.atom1;
            var a2 = (b.atom2 in idMap) ? idMap[b.atom2] : b.atom2;
            var bond = this.molecule.addBond(a1, a2, b.type);
            if (bond) {
                bond.stereo = b.stereo || 0;
                bond.stereoKind = b.stereoKind || '';
                // FIX: restore bond CIP label (E/Z) and bgColor highlight halo.
                if (b.cipLabel) bond.cipLabel = b.cipLabel;
                if (b.bgColor)  bond.bgColor  = b.bgColor;
                if (b.depictStereoDrawn && b.depictStereo) {
                    bond.depictStereo = b.depictStereo;
                    bond.depictStereoFromAtom = (b.depictStereoFromAtom in idMap) ? idMap[b.depictStereoFromAtom] : b.depictStereoFromAtom;
                    bond.depictStereoDrawn = true;
                }
                if (b.endpoints && b.endpoints.length) {
                    bond.endpoints = b.endpoints.map(function(id) { return (id in idMap) ? idMap[id] : id; });
                    bond.attach = b.attach || 'ANY';
                }
            }
        }
        if (json.notes && json.notes.length) {
            for (var ni = 0; ni < json.notes.length; ni++) {
                var n = json.notes[ni];
                this.molecule.addNote(n.x, n.y, n.text);
            }
        }
        if (json.nameLocked) this.molecule.nameLocked = true;
        if (json.rgroupLogic) this.molecule.rgroupLogic = JSON.parse(JSON.stringify(json.rgroupLogic));
        if (json.reactionArrow) this.molecule.reactionArrow = json.reactionArrow;
        if (json.rxnNamedAgents) this.molecule.rxnNamedAgents = json.rxnNamedAgents;
        // FIX: also restore reactionPlusSigns so undo/redo of reaction edits
        // doesn't drop the plus signs between components.
        if (json.reactionPlusSigns) this.molecule.reactionPlusSigns = json.reactionPlusSigns;
        // v1.4.1 (bug-fix #2): clear stale RDT halo state. componentPairs and
        // subFragments reference atom IDs from the pre-undo molecule;
        // _restoreMolecule reissues IDs through addAtom's monotonic counter
        // (idMap above), so the cached halo atom-id arrays are invalid and
        // would either render no halos (best case) or splash colour onto
        // unrelated atoms whose IDs happened to overlap. Force a clean slate.
        this.renderer.componentPairs = [];
        // v2.0.63: clear the RC/BC overlay state in lockstep with the
        // component-pair cache so a fresh molecule load doesn't carry the
        // previous reaction's halos.
        this.renderer.bondChanges = [];
        this.molecule.subFragments = [];
        this.molecule.componentPairs = [];
        this.renderer.setMolecule(this.molecule);
    };

    // =========================================================================
    // Callbacks
    // =========================================================================
    MolEditor.prototype.setCallBack = function(name, fn) {
        this._callbacks[name] = fn;
    };

    MolEditor.prototype.getCallBack = function(name) {
        return this._callbacks[name] || null;
    };

    MolEditor.prototype._fireCallback = function(name, extra) {
        var fn = this._callbacks[name];
        if (!fn) return;
        var event = {
            src: this,
            action: name,
            atom: (extra && extra.atom) || 0,
            bond: (extra && extra.bond) || 0,
            molecule: 0,
            argument: null
        };
        fn(event);
    };

    // =========================================================================
    // Public API
    // =========================================================================
    MolEditor.prototype.smiles = function() {
        if (typeof SmilesWriter === 'undefined') return ''; // SmilesWriter not loaded yet
        try {
            return SmilesWriter.write(this.molecule);
        } catch (err) {
            // The writer refuses what SMILES cannot express (it never writes
            // an approximation); say why instead of returning a wrong string.
            if (this.showInfo) this.showInfo(err && err.message ? err.message : String(err));
            return '';
        }
    };

    MolEditor.prototype.molFile = function(v3000) {
        if (typeof MolfileWriter !== 'undefined') return MolfileWriter.write(this.molecule, v3000);
        return '';
    };

    MolEditor.prototype.rxnFile = function(v3000) {
        if (typeof MolfileWriter !== 'undefined' && MolfileWriter.writeRXN) {
            return MolfileWriter.writeRXN(this.molecule, v3000);
        }
        return '';
    };

    MolEditor.prototype.jmeFile = function() {
        return ''; // JME format not implemented
    };

    // A file BIME saved carries a provenance stamp: on the header comment line
    // of a MOL / SDF / RXN / RGfile ("BIME <v> | BioInception Labs | <hash>",
    // after any comment the file had), a trailing block for SMILES, and a
    // leading block in files from earlier releases. It is not chemistry: drop
    // it before the format is detected, so a saved file opens again unchanged.
    var STAMP_BLOCK = /# BIME-STAMP-BEGIN[\s\S]*?# BIME-STAMP-END[^\r\n]*(?:\r\n|\r|\n)?/g;
    var STAMP_LINE = /(?:[ \t]*\|[ \t]*)?BIME \S+ \| BioInception Labs \| [a-z0-9]+:[0-9a-f]+[ \t]*$/gm;
    function stripProvenanceStamp(text) {
        return String(text).replace(STAMP_BLOCK, '').replace(STAMP_LINE, '');
    }

    MolEditor.prototype.readGenericMolecularInput = function(input) {
        if (!input || !input.trim()) return;
        if (input.indexOf('# BIME-STAMP-BEGIN') >= 0 || input.indexOf('| BioInception Labs |') >= 0) {
            input = stripProvenanceStamp(input);
        }
        if (!input.trim()) return;
        input = input.trim();
        if (input.length > MAX_IMPORT_BYTES) {
            if (this.showInfo) {
                this.showInfo('Input is too large for local import (max ' +
                    Math.round(MAX_IMPORT_BYTES / (1024 * 1024)) + ' MB)');
            }
            return;
        }
        // v1.7.1: suppress changed()'s auto-clear-name-on-edit guard while
        // the load is in progress. Without this flag, the load would set
        // mol.name then immediately have changed() wipe it.
        this._loadingInProgress = true;
        try {
            this._readGenericMolecularInputImpl(input);
        } finally {
            this._loadingInProgress = false;
        }
    };

    MolEditor.prototype._readGenericMolecularInputImpl = function(input) {
        // The RXN reader saves history only after checking every participant.
        var isRxn = /^\$RXN(?:[ \t]+V[23]000)?[ \t]*(?:[\r\n]|$)/.test(input);
        if (!isRxn) this.saveHistory();
        // Invalidate any in-flight async name lookups
        this._nameRequestSeq = (this._nameRequestSeq || 0) + 1;
        // Only show name if the molecule already has one (e.g. from MOL file header)
        // Detect format
        if (isRxn) {
            this._parseRxnFile(input);
        } else if (/^\$MDL/.test(input)) {
            // V2000 RGfile: root structure plus R-group member fragments.
            this.molecule.clear();
            this._parseRgfile(input, this.molecule);
        } else if (/^(?:[\d \t]+V[23]000|M  END)[ \t]*$/m.test(input)) {
            // MOL or SDF format — parse the molblock up to M  END, then check for SDF > <NAME> field
            this.molecule.clear();
            var molEnd = input.search(/^M  END[ \t]*$/m);
            var molPart = molEnd >= 0 ? input.substring(0, molEnd + 6) : input;
            // The counts line sits under three header lines (name, program,
            // comment), any of which may be blank. The input was trimmed, which
            // drops leading blank ones, so a file with no name read as empty.
            var headLines = molPart.split(/\r\n|\r|\n/, 4);
            var v3000 = false;
            for (var hl = 0; hl < headLines.length; hl++) {
                if (/^[\d \t]+V[23]000\s*$/.test(headLines[hl])) {
                    v3000 = /V3000\s*$/.test(headLines[hl]);
                    molPart = new Array(3 - hl + 1).join('\n') + molPart;
                    break;
                }
            }
            if (v3000 || /^M  V30 BEGIN CTAB/m.test(molPart)) {
                this._parseMolV3000(molPart, this.molecule);
            } else {
                this._parseMolV2000(molPart, this.molecule);
            }
            // Only the first structure is opened, so read only its data fields.
            var fields = molEnd < 0 ? '' : input.slice(molEnd + 6).split(/^\$\$\$\$[ \t]*$/m, 1)[0];
            var nameMatch = fields.match(/^>[ \t]*<NAME>[^\r\n]*(?:\r\n|\r|\n)([^\r\n]*)/m);
            if (nameMatch && nameMatch[1].trim()) {
                this.molecule.name = nameMatch[1].trim();
            }
            var commentMatch = fields.match(/^>[ \t]*<COMMENT>[^\r\n]*(?:\r\n|\r|\n)([^\r\n]*)/m);
            if (commentMatch && commentMatch[1].trim()) {
                this.molecule.comment = commentMatch[1].trim();
            }
        } else {
            if (typeof SmilesParser === 'undefined') return;
            this.molecule.clear();
            SmilesParser.parse(input, this.molecule);
            if (!this.molecule.name) {
                this.molecule.name = this._lookupCommonName(input) || '';
            }
        }
        this.renderer.centerMolecule(this.molecule.reactionArrow ? undefined : 1);
        this.changed();
        this._updateNameStatus();
    };

    // =========================================================================
    // Molfile stereochemistry
    // =========================================================================
    //
    // A molfile carries stereo as drawing: wedge and hash bonds at tetrahedral
    // centres, and 2D geometry at double bonds. The editor's own stereo model
    // is the SMILES one (atom.chirality, and / \ marks on the single bonds
    // next to a stereo double bond), which is what the SMILES writer, the CIP
    // labeller and the layout read. _perceiveMolfileStereo translates the
    // first into the second once, when a molfile is read. The wedges stay on
    // their bonds (stereoKind 'wedge') so the drawing looks as it was drawn.

    // A molfile aromatic bond (type 4) is held the way aromatic SMILES is: a
    // single bond between atoms flagged aromatic, which the SMILES writer
    // writes in lower case and the molfile writer kekulises.
    function _markAromaticBond(mol, id1, id2) {
        mol.getAtom(id1).aromatic = true;
        mol.getAtom(id2).aromatic = true;
    }

    // Wedges the layout draws (bond.depictStereo) show atom.chirality for the
    // coordinates they were chosen for. Choose them again after atoms move.
    function _refreshDepictedWedges(mol) {
        var sdg = (typeof SDG !== 'undefined') ? SDG : null;
        if (!sdg || !sdg.NonplanarBonds || !mol || !mol.atoms) return;
        if (typeof Layout !== 'undefined' && Layout.options && Layout.options.assignWedgeDash === false) return;
        for (var i = 0; i < mol.atoms.length; i++) {
            if (mol.atoms[i].chirality) { sdg.NonplanarBonds.assign(mol); return; }
        }
        for (var j = 0; j < mol.bonds.length; j++) {
            if (mol.bonds[j].depictStereo) { sdg.NonplanarBonds.assign(mol); return; }
        }
    }

    // A wedge drawn by hand or read from a file is the drawing's word on the
    // centre at its narrow end, so when atoms move the centre is read again.
    function _rereadDrawnWedges(mol) {
        if (!mol || !mol.bonds) return;
        var seen = {};
        for (var i = 0; i < mol.bonds.length; i++) {
            var b = mol.bonds[i];
            var narrow = (b.stereoKind === 'wedge' && b.stereo) ? b.atom1
                : (b.depictStereoDrawn && b.depictStereo ? b.depictStereoFromAtom : null);
            if (narrow === null || narrow === undefined || b.type !== Molecule.BOND_SINGLE || seen[narrow]) continue;
            seen[narrow] = true;
            var centre = mol.getAtom(narrow);
            var read = centre ? Molecule.wedgeChirality(mol, centre) : '';
            if (read) centre.chirality = read;
        }
    }

    // A valence stated in the file (V2000 vvv, V3000 VAL=) fixes the
    // hydrogen count: valence minus the bond orders read. A bare metal written
    // with valence zero stays without hydrogens. An atom on an aromatic (type
    // 4) bond has no whole bond-order sum, so its count is worked out as usual.
    function _applyStatedValence(mol, stated) {
        for (var id in stated) {
            var atom = mol.getAtom(+id);
            if (atom && !atom.aromatic) atom.hydrogens = Math.max(0, stated[id] - mol.bondOrderSum(atom.id));
        }
    }

    function _perceiveMolfileStereo(mol, unspecifiedDoubleBonds) {
        var i, j;
        // 1. Tetrahedral centres at the narrow end of a wedge or hash.
        for (i = 0; i < mol.bonds.length; i++) {
            var wb = mol.bonds[i];
            if (wb.stereoKind !== 'wedge' || !wb.stereo || wb.type !== Molecule.BOND_SINGLE) continue;
            var centre = mol.getAtom(wb.atom1);
            if (centre && !centre.chirality) centre.chirality = Molecule.wedgeChirality(mol, centre);
        }

        // 2. Double bonds whose 2D geometry fixes cis/trans.
        var ctx = { unspecified: unspecifiedDoubleBonds || {} };
        var stereoBonds = [];
        var endOf = {};          // atom id -> index into stereoBonds
        for (i = 0; i < mol.bonds.length; i++) {
            var info = Molecule.drawnDoubleBond(mol, mol.bonds[i], ctx);
            if (!info.stereo) continue;
            endOf[info.ends[0]] = stereoBonds.length;
            endOf[info.ends[1]] = stereoBonds.length;
            stereoBonds.push(info);
        }
        if (!stereoBonds.length) return;

        // Which single bonds carry a mark: every bond joining two stereo
        // double bonds (a polyene shares them), then, at each end still bare,
        // every heavy substituent that is not on a wedge. Marking both
        // substituents of a ring atom keeps the configuration when the SMILES
        // writer turns one of the two ring bonds into a ring closure, as
        // older SMILES readers take a mark only at one of the two digits.
        // Failing those, one bond (H, or a wedge as a last resort).
        var marked = [];     // { sub, bi, end }
        var isMarked = {};
        function mark(sub, bi, end) {
            if (isMarked[sub.bond.id]) return;
            isMarked[sub.bond.id] = true;
            marked.push({ sub: sub, bi: bi, end: end });
        }
        for (i = 0; i < stereoBonds.length; i++) {
            for (j = 0; j < 2; j++) {
                stereoBonds[i].subs[j].forEach(function(sub) {
                    if (sub.bond.stereoKind !== 'wedge' && (sub.id in endOf) && endOf[sub.id] !== i) mark(sub, i, j);
                });
            }
        }
        for (i = 0; i < stereoBonds.length; i++) {
            for (j = 0; j < 2; j++) {
                var subsJ = stereoBonds[i].subs[j];
                if (subsJ.some(function(s) { return isMarked[s.bond.id]; })) continue;
                var plain = subsJ.filter(function(s) { return s.heavy && s.bond.stereoKind !== 'wedge'; });
                if (plain.length) {
                    for (var pi = 0; pi < plain.length; pi++) mark(plain[pi], i, j);
                    continue;
                }
                var pick = subsJ.slice().sort(function(s, t) {
                    return ((s.bond.stereoKind === 'wedge') - (t.bond.stereoKind === 'wedge')) ||
                           (t.heavy - s.heavy);
                })[0];
                mark(pick, i, j);
            }
        }

        // Orientation of each double bond's marks: flip[i] = +1 or -1. A
        // shared bond ties two double bonds together, so walk them breadth
        // first and let the first double bond in each group set the sense.
        var flip = [];
        var links = stereoBonds.map(function() { return []; });
        marked.forEach(function(m) {
            var other = endOf[m.sub.id];
            if (other === undefined || other === m.bi) return;
            var otherEnd = stereoBonds[other].ends[0] === m.sub.id ? 0 : 1;
            var back = null;
            stereoBonds[other].subs[otherEnd].forEach(function(s) {
                if (s.bond === m.sub.bond) back = s;
            });
            if (!back) return;
            // The bond is "up" from one end exactly when it is "down" from the
            // other, so flip[other] = -flip[bi] * side here * side there.
            var sign = -m.sub.side * back.side;
            links[m.bi].push({ to: other, sign: sign });
            links[other].push({ to: m.bi, sign: sign });
        });
        for (i = 0; i < stereoBonds.length; i++) {
            if (flip[i]) continue;
            flip[i] = 1;
            var queue = [i];
            while (queue.length) {
                var cur = queue.shift();
                links[cur].forEach(function(l) {
                    if (!flip[l.to]) { flip[l.to] = flip[cur] * l.sign; queue.push(l.to); }
                });
            }
        }

        // Write the marks: bond.stereo 1 ('/') means atom2 is up from atom1.
        marked.forEach(function(m) {
            var d = stereoBonds[m.bi].ends[m.end];
            var up = flip[m.bi] * m.sub.side;          // +1: substituent drawn "up" from d
            var bond = m.sub.bond;
            if (bond.stereoKind === 'wedge' && bond.stereo) {
                // The only bond at this end is a wedge. Its centre already has
                // atom.chirality; keep the wedge for the drawing only.
                bond.depictStereo = bond.stereo;
                bond.depictStereoFromAtom = bond.atom1;
                bond.depictStereoDrawn = true;
            }
            bond.stereo = (up * (bond.atom1 === d ? 1 : -1)) > 0 ? Molecule.STEREO_WEDGE : Molecule.STEREO_DASH;
            bond.stereoKind = 'directional';
        });
    }

    // =========================================================================
    // MOL V2000 Parser
    // =========================================================================

    /**
     * Parse a V2000 molfile into a Molecule object.
     * Reads the atom block (including atom-atom mapping column), bond block,
     * and M  CHG / M  ISO property lines.
     *
     * @param {string|string[]} molText  Molfile text or lines from an RXN component
     * @param {Molecule} mol    Target molecule to populate
     */
    MolEditor.prototype._parseMolV2000 = function(molText, mol) {
        var lines = Array.isArray(molText) ? molText : molText.split(/\r\n|\r|\n/);
        if (lines.length < 4) return;

        // Header: line 0 = name, line 1 = program/timestamp stamp, line 2 = comment.
        // FIX: round-trip program (line 1) and comment (line 2) so users do not
        //      lose external authoring metadata when the file is re-saved.
        mol.name    = (lines[0] || '').replace(/\s+$/, '');
        mol.program = (lines[1] || '').replace(/\s+$/, '');
        mol.comment = (lines[2] || '').replace(/\s+$/, '');

        // Counts line (line 3): aaabbblllfffcccsssxxxrrrpppiiimmmvvvvvv
        var countsLine = lines[3] || '';
        var nAtoms = parseInt(countsLine.substring(0, 3).trim(), 10) || 0;
        var nBonds = parseInt(countsLine.substring(3, 6).trim(), 10) || 0;

        // Atom block: lines 4 .. 4+nAtoms-1
        var atomIdxMap = {}; // 1-based index -> atom id
        var statedValence = {}; // atom id -> valence from the vvv field
        var lineIdx = 4;
        for (var i = 0; i < nAtoms; i++) {
            if (lineIdx + i >= lines.length) break;
            var aLine = lines[lineIdx + i];
            if (aLine.length < 34) continue;

            var x = parseFloat(aLine.substring(0, 10).trim()) * 30;
            var y = -parseFloat(aLine.substring(10, 20).trim()) * 30;
            // z = aLine.substring(20, 30) — ignored for 2D
            var sym = aLine.substring(31, 34).trim();

            var atom = mol.addAtom(sym, x, y);
            atomIdxMap[i + 1] = atom.id;

            // FIX: parse mass-difference field (cols 35-36) as an isotope
            // fallback.  Spec value is delta from element nominal mass.
            // M ISO will override later if also present.
            if (aLine.length >= 36) {
                var massDiff = parseInt(aLine.substring(34, 36).trim(), 10) || 0;
                if (massDiff !== 0) {
                    var elem = Molecule.ELEMENTS[atom.symbol];
                    if (elem && elem.mass) atom.isotope = elem.mass + massDiff;
                }
            }

            // Charge field (old-style, columns 37-39)
            if (aLine.length >= 39) {
                var chgCode = parseInt(aLine.substring(36, 39).trim(), 10) || 0;
                // FIX: code 4 is doublet radical (no charge); set radical=2.
                if (chgCode === 4) {
                    atom.radical = 2;
                } else {
                    atom.charge = _molChargeFromCode(chgCode);
                }
            }

            // V2000 codes 1 through 5 mean H0 through H4; zero is unspecified.
            var hCode = parseInt(aLine.substring(42, 45), 10);
            if (hCode >= 1 && hCode <= 5) atom.hydrogens = hCode - 1;

            // Atom-atom mapping (columns 60-63, the mmm field)
            if (aLine.length >= 63) {
                var aam = parseInt(aLine.substring(60, 63).trim(), 10) || 0;
                if (aam > 0) atom.mapNumber = aam;
            }

            // Valence (columns 49-51, the vvv field): 1-14, or 15 for zero.
            if (aLine.length >= 51) {
                var vvv = parseInt(aLine.substring(48, 51).trim(), 10) || 0;
                if (vvv > 0 && vvv <= 15) statedValence[atom.id] = vvv === 15 ? 0 : vvv;
            }
        }

        // Bond block: lines 4+nAtoms .. 4+nAtoms+nBonds-1
        lineIdx = 4 + nAtoms;
        var unspecified = {};
        for (var i = 0; i < nBonds; i++) {
            if (lineIdx + i >= lines.length) break;
            var bLine = lines[lineIdx + i];
            if (bLine.length < 12) continue;

            var a1 = parseInt(bLine.substring(0, 3).trim(), 10);
            var a2 = parseInt(bLine.substring(3, 6).trim(), 10);
            var bt = parseInt(bLine.substring(6, 9).trim(), 10) || 1;
            var stereoCode = parseInt(bLine.substring(9, 12).trim(), 10) || 0;

            // Bond type: 1=single, 2=double, 3=triple, 4=aromatic
            var bondType = (bt >= 1 && bt <= 3) ? bt : Molecule.BOND_SINGLE;
            var id1 = atomIdxMap[a1];
            var id2 = atomIdxMap[a2];
            if (id1 !== undefined && id2 !== undefined) {
                var bond = mol.addBond(id1, id2, bondType);
                if (bond && bt === 4) _markAromaticBond(mol, id1, id2);
                if (bond) {
                    if (stereoCode === 1) bond.stereo = Molecule.STEREO_WEDGE;
                    else if (stereoCode === 6) bond.stereo = Molecule.STEREO_DASH;
                    if (bond.stereo) bond.stereoKind = 'wedge';
                    // 3 on a double bond (crossed) and 4 on a single bond
                    // (wavy) leave the configuration unspecified.
                    if ((stereoCode === 3 && bondType === Molecule.BOND_DOUBLE) ||
                        (stereoCode === 4 && bondType === Molecule.BOND_SINGLE)) unspecified[bond.id] = true;
                }
            }
        }

        // Property lines (M  CHG, M  ISO)
        lineIdx = 4 + nAtoms + nBonds;
        for (var i = lineIdx; i < lines.length; i++) {
            var pLine = lines[i];
            if (pLine.indexOf('M  END') >= 0) break;

            if (pLine.indexOf('A  ') === 0 && i + 1 < lines.length) {
                // Atom alias: A  aaa, then the text. A plain 'R' becomes '*'.
                var alId = atomIdxMap[parseInt(pLine.substring(3, 6).trim(), 10)];
                var alAtom = alId !== undefined ? mol.getAtom(alId) : null;
                if (lines[i + 1].indexOf('M  ') === 0) continue;   // no alias text
                var alText = lines[++i].replace(/\s+$/, '');
                if (alAtom && alText) {
                    alAtom.alias = alText;
                    if (alAtom.symbol === 'R') alAtom.symbol = '*';
                }
                continue;
            }
            if (pLine.indexOf('M  CHG') === 0) {
                var count = parseInt(pLine.substring(6, 9).trim(), 10) || 0;
                for (var ci = 0; ci < count; ci++) {
                    var off = 9 + ci * 8;
                    var idx = parseInt(pLine.substring(off, off + 4).trim(), 10);
                    var chg = parseInt(pLine.substring(off + 4, off + 8).trim(), 10);
                    var aid = atomIdxMap[idx];
                    if (aid !== undefined) {
                        var a = mol.getAtom(aid);
                        if (a) a.charge = chg;
                    }
                }
            } else if (pLine.indexOf('M  ISO') === 0) {
                var count = parseInt(pLine.substring(6, 9).trim(), 10) || 0;
                for (var ci = 0; ci < count; ci++) {
                    var off = 9 + ci * 8;
                    var idx = parseInt(pLine.substring(off, off + 4).trim(), 10);
                    var iso = parseInt(pLine.substring(off + 4, off + 8).trim(), 10);
                    var aid = atomIdxMap[idx];
                    if (aid !== undefined) {
                        var a = mol.getAtom(aid);
                        if (a) a.isotope = iso;
                    }
                }
            } else if (pLine.indexOf('M  RAD') === 0) {
                // FIX: parse radical block.  Format: M  RAD nn8 (idx,rad) pairs.
                // rad: 1=singlet, 2=doublet, 3=triplet.
                var count = parseInt(pLine.substring(6, 9).trim(), 10) || 0;
                for (var ci = 0; ci < count; ci++) {
                    var off = 9 + ci * 8;
                    var idx = parseInt(pLine.substring(off, off + 4).trim(), 10);
                    var rad = parseInt(pLine.substring(off + 4, off + 8).trim(), 10) || 0;
                    var aid = atomIdxMap[idx];
                    if (aid !== undefined) {
                        var a = mol.getAtom(aid);
                        if (a) a.radical = rad;
                    }
                }
            }
            else if (pLine.indexOf('M  RGP') === 0 || pLine.indexOf('M  APO') === 0) {
                // R-group label location (M  RGP aaa rrr) and R-group member
                // attachment point (M  APO aaa vvv: 1, 2, or 3 = both).
                var isRgp = pLine.indexOf('M  RGP') === 0;
                var count = parseInt(pLine.substring(6, 9).trim(), 10) || 0;
                for (var ci = 0; ci < count; ci++) {
                    var off = 9 + ci * 8;
                    var idx = parseInt(pLine.substring(off, off + 4).trim(), 10);
                    var val = parseInt(pLine.substring(off + 4, off + 8).trim(), 10) || 0;
                    var aid = atomIdxMap[idx];
                    var a = aid !== undefined ? mol.getAtom(aid) : null;
                    if (!a) continue;
                    if (isRgp) {
                        if (val >= 1 && val <= 32) { a.symbol = 'R#'; a.rgroup = val; }
                    } else if (val >= 1 && val <= 3) {
                        a.attachPoint = val;
                    }
                }
            }
            else if (pLine.indexOf('M  LOG') === 0) {
                // R-group logic: M  LOG nn1 rrr iii hhh ooo (RGfile root).
                var lgN = parseInt(pLine.substring(9, 13).trim(), 10);
                if (lgN >= 1 && lgN <= 32) {
                    mol.rgroupLogic = mol.rgroupLogic || {};
                    mol.rgroupLogic[lgN] = {
                        thenR: parseInt(pLine.substring(13, 17).trim(), 10) || 0,
                        restH: (parseInt(pLine.substring(17, 21).trim(), 10) || 0) ? 1 : 0,
                        occur: pLine.substring(21).trim() || '>0'
                    };
                }
            }
            // Unknown M  XXX blocks (STY, SAL, ALS, ...) fall through
            // and are silently skipped by the loop, per CTfile spec.
        }

        _applyStatedValence(mol, statedValence);
        // Wedges and 2D geometry -> @/@@ and / \ (after charges and radicals,
        // which set the hydrogen counts the stereo frame depends on).
        _perceiveMolfileStereo(mol, unspecified);
    };

    /**
     * Convert old-style MOL charge code to actual charge value.
     * 0=0, 1=+3, 2=+2, 3=+1, 4=doublet radical, 5=-1, 6=-2, 7=-3
     */
    function _molChargeFromCode(code) {
        switch (code) {
            case 1: return 3;
            case 2: return 2;
            case 3: return 1;
            case 5: return -1;
            case 6: return -2;
            case 7: return -3;
            default: return 0;
        }
    }

    // =========================================================================
    // MOL V3000 Parser
    // =========================================================================

    // Join continued V30 records before interpreting either MOL or RXN counts.
    function joinV30Records(rawLines, start) {
        var lines = rawLines.slice(0, start);
        for (var i = start; i < rawLines.length; i++) {
            var line = rawLines[i];
            if (line.indexOf('M  V30 ') === 0) {
                while (/-\s*$/.test(line) && i + 1 < rawLines.length) {
                    line = line.replace(/-\s*$/, '') + rawLines[++i].replace(/^M  V30 /, '');
                }
            }
            lines.push(line);
        }
        return lines;
    }

    /**
     * Parse a V3000 molfile into a Molecule object.
     * Reads CTAB atom/bond blocks with optional properties (CHG, MASS, AAM).
     *
     * @param {string|string[]} molText  Molfile text or joined records from an RXN component
     * @param {Molecule} mol    Target molecule to populate
     */
    MolEditor.prototype._parseMolV3000 = function(molText, mol) {
        var v3Valence = {}; // atom id -> valence from VAL=

        var lines = Array.isArray(molText) ? molText : joinV30Records(molText.split(/\r\n|\r|\n/), 4);

        // FIX: round-trip program (line 1) and comment (line 2) like V2000.
        mol.name    = (lines[0] || '').replace(/\s+$/, '');
        mol.program = (lines[1] || '').replace(/\s+$/, '');
        mol.comment = (lines[2] || '').replace(/\s+$/, '');

        var inAtomBlock = false;
        var inBondBlock = false;
        var atomIdxMap = {}; // V3000 idx -> atom id
        var unspecified = {};
        var rgroupBlock = 0;  // inside M  V30 BEGIN RGROUP n ... END RGROUP
        var members = [];     // { n, lines } member CTABs of R-group n
        var memberLines = null;

        for (var i = 0; i < lines.length; i++) {
            var line = lines[i];

            // R-group definitions follow the root CTAB. Each member CTAB is
            // collected and read after the root, as a fragment tagged with
            // its R number; it is never merged into the root structure.
            var rgBegin = line.match(/^M  V30 BEGIN RGROUP\s+(\d+)/);
            if (rgBegin) { rgroupBlock = parseInt(rgBegin[1], 10) || -1; continue; }
            if (rgroupBlock) {
                if (line.indexOf('M  V30 END RGROUP') === 0) { rgroupBlock = 0; continue; }
                var rl = line.match(/^M  V30 RLOGIC\s+(-?\d+)\s+(-?\d+)\s*(.*)$/);
                if (rl && rgroupBlock > 0) {
                    mol.rgroupLogic = mol.rgroupLogic || {};
                    mol.rgroupLogic[rgroupBlock] = { thenR: parseInt(rl[1], 10) || 0,
                        restH: parseInt(rl[2], 10) ? 1 : 0, occur: rl[3].trim() || '>0' };
                    continue;
                }
                if (line.indexOf('M  V30 BEGIN CTAB') === 0) { memberLines = [line]; continue; }
                if (memberLines) {
                    memberLines.push(line);
                    if (line.indexOf('M  V30 END CTAB') === 0) {
                        if (rgroupBlock > 0) members.push({ n: rgroupBlock, lines: memberLines });
                        memberLines = null;
                    }
                }
                continue;
            }

            // A one-atom superatom group carries an atom's alias (V3000 has
            // no alias record): M  V30 k SUP 0 ATOMS=(1 a) LABEL=text.
            var supM = line.match(/^M  V30 \d+ SUP \d+ /);
            if (supM) {
                var sf = _v30Fields(line.substring(7)), supAtoms = [], supLabel = '';
                for (var sfi = 3; sfi < sf.length; sfi++) {
                    if (sf[sfi].indexOf('ATOMS=') === 0) supAtoms = _v30List(sf[sfi].substring(6));
                    else if (sf[sfi].indexOf('LABEL=') === 0) supLabel = sf[sfi].substring(6).replace(/^"(.*)"$/, '$1').replace(/""/g, '"');
                }
                var supAtom = supAtoms.length === 1 ? mol.getAtom(atomIdxMap[supAtoms[0]]) : null;
                if (supAtom && supLabel) {
                    supAtom.alias = supLabel;
                    if (supAtom.symbol === 'R') supAtom.symbol = '*';
                }
                continue;
            }
            if (line.indexOf('M  V30 BEGIN ATOM') >= 0) { inAtomBlock = true; continue; }
            if (line.indexOf('M  V30 END ATOM') >= 0)   { inAtomBlock = false; continue; }
            if (line.indexOf('M  V30 BEGIN BOND') >= 0) { inBondBlock = true; continue; }
            if (line.indexOf('M  V30 END BOND') >= 0)   { inBondBlock = false; continue; }

            if (inAtomBlock && line.indexOf('M  V30 ') === 0) {
                // M  V30 idx type x y z aamap [keyword=value ...]
                var parts = _v30Fields(line.substring(7));
                if (parts.length < 5) continue;
                var idx = parseInt(parts[0], 10);
                var sym = parts[1];
                var x = parseFloat(parts[2]) * 30;
                var y = -parseFloat(parts[3]) * 30;

                var atom = mol.addAtom(sym, x, y);
                atomIdxMap[idx] = atom.id;

                // FIX: parts[5] is the positional atom-atom map number per
                //      V3000 spec ('aamap' field).  Only treat it as AAM if
                //      it is a positive integer with no '=' sign.  Previously
                //      this field was silently skipped, so AAMs in spec-
                //      compliant V3000 RXN files were lost.
                var keywordStart = 5;
                if (parts.length > 5 && parts[5].indexOf('=') < 0) {
                    var aamPos = parseInt(parts[5], 10);
                    if (!isNaN(aamPos) && aamPos > 0) atom.mapNumber = aamPos;
                    keywordStart = 6;
                }

                // Parse optional keyword properties: CHG=n, MASS=n, RAD=n,
                //                                    AAM=n (BIME extension), CFG=n
                for (var pi = keywordStart; pi < parts.length; pi++) {
                    var prop = parts[pi];
                    if (prop.indexOf('CHG=') === 0) {
                        atom.charge = parseInt(prop.substring(4), 10) || 0;
                    } else if (prop.indexOf('MASS=') === 0) {
                        atom.isotope = parseInt(prop.substring(5), 10) || 0;
                    } else if (prop.indexOf('AAM=') === 0) {
                        atom.mapNumber = parseInt(prop.substring(4), 10) || 0;
                    } else if (prop.indexOf('HCOUNT=') === 0) {
                        var count = parseInt(prop.substring(7), 10);
                        if (count === -1 || (count >= 1 && count <= 4)) atom.hydrogens = count === -1 ? 0 : count;
                    } else if (prop.indexOf('VAL=') === 0) {
                        // Valence: bonds plus hydrogens; -1 means zero.
                        var v3val = parseInt(prop.substring(4), 10) || 0;
                        if (v3val === -1 || v3val > 0) v3Valence[atom.id] = v3val === -1 ? 0 : v3val;
                    } else if (prop.indexOf('RAD=') === 0) {
                        // FIX: V3000 RAD= per-atom radical multiplicity.
                        // 1=singlet, 2=doublet, 3=triplet (CTfile spec).
                        atom.radical = parseInt(prop.substring(4), 10) || 0;
                    } else if (prop.indexOf('ATTCHPT=') === 0) {
                        // R-group member attachment point: 1 first, 2 second,
                        // -1 both (CTfile). The first BIME release wrote atom
                        // maps under this keyword; any other value is read
                        // that way so those files still load.
                        var apv = parseInt(prop.substring(8), 10) || 0;
                        if (apv === -1) atom.attachPoint = 3;
                        else if (apv === 1 || apv === 2) atom.attachPoint = apv;
                        else if (apv > 2) atom.mapNumber = apv;
                    } else if (prop.indexOf('RGROUPS=') === 0) {
                        var rgv = _v30List(prop.substring(8));
                        if (rgv.length && rgv[0] >= 1 && rgv[0] <= 32) {
                            atom.symbol = 'R#';
                            atom.rgroup = rgv[0];
                        }
                    }
                    // Unknown V3000 atom keywords are ignored silently per spec.
                }
            }

            if (inBondBlock && line.indexOf('M  V30 ') === 0) {
                // M  V30 idx type atom1 atom2 [props...]
                var parts = _v30Fields(line.substring(7));
                if (parts.length < 4) continue;
                var bt = parseInt(parts[1], 10) || 1;
                var a1 = parseInt(parts[2], 10);
                var a2 = parseInt(parts[3], 10);

                var bondType = (bt >= 1 && bt <= 3) ? bt : Molecule.BOND_SINGLE;
                var id1 = atomIdxMap[a1];
                var id2 = atomIdxMap[a2];
                if (id1 !== undefined && id2 !== undefined) {
                    var bond = mol.addBond(id1, id2, bondType);
                    if (bond && bt === 4) _markAromaticBond(mol, id1, id2);
                    // Parse optional bond properties
                    for (var pi = 4; pi < parts.length; pi++) {
                        var prop = parts[pi];
                        if (prop.indexOf('CFG=') === 0) {
                            var cfg = parseInt(prop.substring(4), 10) || 0;
                            if (bond) {
                                if (cfg === 1) bond.stereo = Molecule.STEREO_WEDGE;
                                else if (cfg === 3) bond.stereo = Molecule.STEREO_DASH;
                                if (bond.stereo) bond.stereoKind = 'wedge';
                                // CFG=2: wavy single bond or crossed double bond.
                                if (cfg === 2) unspecified[bond.id] = true;
                            }
                        } else if (prop.indexOf('ENDPTS=') === 0 && bond) {
                            // Multi-centre bond: the endpoint atoms the
                            // substituent may be attached to.
                            var ends = [];
                            var ev = _v30List(prop.substring(7));
                            for (var ei = 0; ei < ev.length; ei++) {
                                if (atomIdxMap[ev[ei]] !== undefined) ends.push(atomIdxMap[ev[ei]]);
                            }
                            if (ends.length) {
                                bond.endpoints = ends;
                                if (!bond.attach) bond.attach = 'ANY';
                            }
                        } else if (prop.indexOf('ATTACH=') === 0 && bond) {
                            var att = prop.substring(7).toUpperCase();
                            if (att === 'ALL' || att === 'ANY') bond.attach = att;
                        }
                    }
                }
            }
        }

        _applyStatedValence(mol, v3Valence);
        _perceiveMolfileStereo(mol, unspecified);

        for (var mbi = 0; mbi < members.length; mbi++) {
            var memberMol = new Molecule();
            this._parseMolV3000('\n\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\n' +
                members[mbi].lines.join('\n') + '\nM  END', memberMol);
            this._addRgroupMember(mol, memberMol, members[mbi].n);
        }
    };

    // Copy a member fragment read from a file into mol, tagged as a member
    // of R-group n, at the coordinates the file gave it.
    MolEditor.prototype._addRgroupMember = function(mol, memberMol, n) {
        var before = mol.atoms.length;
        this._copyMolInto(mol, memberMol, 0, 0);
        for (var i = before; i < mol.atoms.length; i++) mol.atoms[i].rgroupMember = n;
    };

    // V2000 RGfile: $MDL, $HDR (molfile header), the root $CTAB, then per
    // R-group a $RGP block of member $CTABs.
    MolEditor.prototype._parseRgfile = function(text, mol) {
        var lines = text.split(/\r\n|\r|\n/);
        var header = ['', '', ''];
        var i = 0, n = 0;
        function block(from) {
            var out = [];
            for (var k = from; k < lines.length; k++) {
                if (lines[k].indexOf('$END CTAB') === 0) return { lines: out, end: k };
                out.push(lines[k]);
            }
            return { lines: out, end: lines.length };
        }
        for (i = 0; i < lines.length; i++) {
            var ln = lines[i];
            if (ln.indexOf('$HDR') === 0) {
                header = [lines[i + 1] || '', lines[i + 2] || '', lines[i + 3] || ''];
                i += 3;
            } else if (ln.indexOf('$RGP') === 0) {
                n = parseInt((lines[i + 1] || '').trim(), 10) || 0;
                i += 1;
            } else if (ln.indexOf('$END RGP') === 0) {
                n = 0;
            } else if (ln.indexOf('$CTAB') === 0) {
                var b = block(i + 1);
                var body = b.lines.join('\n');
                var isV3 = body.indexOf('V3000') >= 0;
                if (!n) {
                    var rootText = header.join('\n') + '\n' + body;
                    if (isV3) this._parseMolV3000(rootText, mol); else this._parseMolV2000(rootText, mol);
                } else if (n >= 1 && n <= 32) {
                    var member = new Molecule();
                    var memberText = '\n\n\n' + body;
                    if (isV3) this._parseMolV3000(memberText, member); else this._parseMolV2000(memberText, member);
                    this._addRgroupMember(mol, member, n);
                }
                i = b.end;
            }
        }
    };

    // V3000 record fields: whitespace separated, but a parenthesised list
    // (ENDPTS=(3 1 2 3)) or a double-quoted string is one field.
    function _v30Fields(text) {
        var out = [], cur = '', depth = 0, quoted = false;
        for (var i = 0; i < text.length; i++) {
            var ch = text.charAt(i);
            if (quoted) {
                cur += ch;
                if (ch === '"') quoted = false;
                continue;
            }
            if (ch === '"') { quoted = true; cur += ch; continue; }
            if (ch === '(') depth++;
            if (ch === ')' && depth > 0) depth--;
            if (/\s/.test(ch) && depth === 0) {
                if (cur) { out.push(cur); cur = ''; }
                continue;
            }
            cur += ch;
        }
        if (cur) out.push(cur);
        return out;
    }

    // "(3 1 2 3)" -> [1, 2, 3]: the count first, then the values.
    function _v30List(text) {
        var m = String(text).match(/^\(([^)]*)\)/);
        if (!m) return [];
        var nums = m[1].trim().split(/\s+/).map(function(v) { return parseInt(v, 10); });
        var n = nums.shift();
        nums = nums.filter(function(v) { return !isNaN(v); });
        return (n > 0) ? nums.slice(0, n) : [];
    }

    // =========================================================================
    // RXN File Parser
    // =========================================================================

    function rxnCount(field) {
        return /^\s*\d+\s*$/.test(field) ? Number(field) : NaN;
    }

    function molEndIndex(lines) {
        var i = lines.length - 1;
        while (i >= 0 && !lines[i].trim()) i--;
        return i >= 0 && /^M  END[ \t]*$/.test(lines[i]) ? i : -1;
    }

    // The three header lines are free text. Only the fourth line selects
    // the format; for V3000 the actual counts are inside the CTAB.
    function rxnComponentCounts(block) {
        var line = block[3] || '';
        var end = molEndIndex(block);
        if (end < 4) return null;
        if (!/^[\d \t]{6,}(?:V[23]000[ \t]*)?$/.test(line)) return null;
        if (/V3000\s*$/.test(line)) {
            if (block[4].trim() !== 'M  V30 BEGIN CTAB' || block[end - 1].trim() !== 'M  V30 END CTAB') return null;
            var counts = /^M  V30 COUNTS\s+(\d+)\s+(\d+)(?:\s|$)/.exec(block[5]);
            return counts && { v3000: true, atoms: Number(counts[1]), bonds: Number(counts[2]) };
        }
        var atoms = rxnCount(line.slice(0, 3)), bonds = rxnCount(line.slice(3, 6));
        var firstProperty = 4 + atoms + bonds;
        // A further coordinate or bond record means the counts understate the graph.
        if (isNaN(firstProperty) || firstProperty > end || /^\s*[-+.\d]/.test(block[firstProperty])) return null;
        return { v3000: false, atoms: atoms, bonds: bonds };
    }

    /**
     * Parse a $RXN file into the molecule, setting up reaction arrow and
     * preserving atom-atom mapping numbers from the MOL blocks.
     *
     * RXN format:
     *   $RXN
     *   [name line]
     *   [program line]
     *   [comment line]
     *   rrrpppaaa     (counts: reactants, products, optional agents)
     *   $MOL
     *   [MOL block 1 - reactant]
     *   ...
     *   $MOL
     *   [MOL block N - product]
     *   $MOL
     *   [agent blocks, if any, come last]
     *
     * Agents are drawn over the arrow. A named agent with no atoms is
     * displayed as text and keeps its own header for V2000 export.
     *
     * @param {string} rxnText  The full RXN file text
     */
    MolEditor.prototype._parseRxnFile = function(rxnText) {
        var mol = this.molecule;
        // FIX: accept all three line-ending conventions.
        var lines = rxnText.split(/\r\n|\r|\n/);

        // Find $RXN header.  FIX: also detect 'V3000' marker on the same line
        //                   for V3000 RXN files ("$RXN V3000").
        var headerIdx = -1;
        var rxnIsV3000 = false;
        for (var i = 0; i < lines.length; i++) {
            var trimmed = lines[i].trim();
            if (trimmed === '$RXN' || trimmed.indexOf('$RXN') === 0) {
                headerIdx = i;
                if (trimmed.indexOf('V3000') >= 0) rxnIsV3000 = true;
                break;
            }
        }
        var countsIdx = headerIdx + 4;
        if (headerIdx < 0 || countsIdx >= lines.length) throw new Error('Incomplete RXN header');
        if (rxnIsV3000) lines = joinV30Records(lines, countsIdx);
        var countsLine = lines[countsIdx];
        var nReactants, nProducts, nAgents;
        if (rxnIsV3000) {
            var m3 = /^(?:M\s+V30\s+COUNTS\s+)?(\d+)\s+(\d+)(?:\s+(\d+))?$/.exec(countsLine.trim());
            if (!m3) throw new Error('Invalid RXN counts');
            nReactants = Number(m3[1]);
            nProducts = Number(m3[2]);
            nAgents = Number(m3[3] || 0);
        } else {
            nReactants = rxnCount(countsLine.slice(0, 3));
            nProducts = rxnCount(countsLine.slice(3, 6));
            nAgents = rxnCount(countsLine.slice(6, 9).trim() || '0');
            if (isNaN(nReactants + nProducts + nAgents)) throw new Error('Invalid RXN counts');
        }

        // Skip free-text header lines, even if one is literally "$MOL".
        var molBlocks = [];
        var blockStart = -1;
        for (var i = countsIdx + 1; i < lines.length; i++) {
            if (/^\$MOL[ \t]*$/.test(lines[i])) {
                if (blockStart >= 0) {
                    molBlocks.push(lines.slice(blockStart + 1, i));
                }
                blockStart = i;
                i += 3;
            }
        }
        // Last block
        if (blockStart >= 0) {
            molBlocks.push(lines.slice(blockStart + 1));
        }
        // A V3000 RXN (as standard desktop editors write it) has no $MOL
        // blocks: each molecule is a CTAB inside a REACTANT, PRODUCT or AGENT
        // section. Wrap each CTAB as a V3000 molfile for the molfile reader.
        if (rxnIsV3000 && molBlocks.length === 0) {
            if (molEndIndex(lines) <= countsIdx) throw new Error('Missing RXN V3000 terminator');
            var roles = { REACTANT: [], PRODUCT: [], AGENT: [] }, sectionRole = null, ctab = null;
            for (var k = countsIdx + 1; k < lines.length; k++) {
                var ln = lines[k];
                if (ctab) {
                    ctab.push(ln);
                    if (ln.indexOf('M  V30 END CTAB') === 0) { roles[sectionRole].push(ctab); ctab = null; }
                    continue;
                }
                var section = /^M  V30 (BEGIN|END) (REACTANT|PRODUCT|AGENT)\b/.exec(ln);
                if (section) {
                    var opening = section[1] === 'BEGIN';
                    if (opening ? sectionRole : sectionRole !== section[2]) throw new Error('Invalid RXN V3000 role section');
                    sectionRole = opening ? section[2] : null;
                } else if (ln.indexOf('M  V30 BEGIN CTAB') === 0) {
                    if (!sectionRole) throw new Error('RXN V3000 participant has no reaction role');
                    ctab = [ln];
                }
            }
            var asMolfile = function(c) {
                return ['', '  BIME', '', '  0  0  0     0  0            999 V3000'].concat(c, 'M  END');
            };
            if (ctab || sectionRole || roles.REACTANT.length !== nReactants || roles.PRODUCT.length !== nProducts ||
                roles.AGENT.length !== nAgents) {
                throw new Error('RXN V3000 participants do not match the reaction counts');
            }
            molBlocks = roles.REACTANT.concat(roles.PRODUCT, roles.AGENT).map(asMolfile);
        }

        if (!molBlocks.length || molBlocks.length !== nReactants + nProducts + nAgents) {
            throw new Error('RXN participants do not match the reaction counts');
        }
        var components = [], namedAgents = [];
        for (var mi = 0; mi < molBlocks.length; mi++) {
            var role = mi < nReactants ? 'reactant' : (mi < nReactants + nProducts ? 'product' : 'agent');
            var error = 'Invalid RXN ' + role + ' in component ' + (mi + 1);
            var block = molBlocks[mi];
            if (!rxnIsV3000 && /V3000\s*$/.test(block[3])) block = joinV30Records(block, 4);
            var counts = rxnComponentCounts(block);
            if (!counts) throw new Error(error);
            var tmpMol = new Molecule();
            if (counts.v3000) {
                this._parseMolV3000(block, tmpMol);
            } else {
                this._parseMolV2000(block, tmpMol);
            }
            if (tmpMol.atoms.length !== counts.atoms || tmpMol.bonds.length !== counts.bonds ||
                tmpMol.atoms.some(function(a) { return !isFinite(a.x) || !isFinite(a.y); })) {
                throw new Error(error);
            }
            if (!counts.atoms) {
                if (role !== 'agent' || counts.v3000 || !tmpMol.name.trim()) throw new Error(error);
                namedAgents.push({ index: mi - nReactants - nProducts, name: tmpMol.name,
                    program: tmpMol.program, comment: tmpMol.comment });
            } else {
                components.push({ role: role, mol: tmpMol });
            }
        }

        // Replace the drawing only after every declared component has been read.
        if (this.history) this.saveHistory();
        mol.clear();
        mol.name    = lines[headerIdx + 1].replace(/\s+$/, '');
        mol.program = lines[headerIdx + 2].replace(/\s+$/, '');
        mol.comment = lines[headerIdx + 3].replace(/\s+$/, '');
        if (namedAgents.length) mol.rxnNamedAgents = namedAgents;
        var groups = { reactants: [], agents: [], products: [] };
        components.forEach(function(component) {
            var first = mol.atoms.length;
            this._copyMolInto(mol, component.mol, 0, 0);
            groups[component.role + 's'].push(mol.atoms.slice(first).map(function(a) { return a.id; }));
        }, this);
        mol.packReaction(groups, { conditions: namedAgents.map(function(a) { return a.name.trim(); }).join(', ') });
    };

    /**
     * Copy all atoms and bonds from srcMol into destMol with coordinate offsets.
     * Preserves all atom properties including mapNumber.
     */
    MolEditor.prototype._copyMolInto = function(destMol, srcMol, dx, dy) {
        var idMap = {};
        for (var i = 0; i < srcMol.atoms.length; i++) {
            var a = srcMol.atoms[i];
            var newAtom = destMol.addAtom(a.symbol, a.x + dx, a.y + dy);
            newAtom.charge    = a.charge;
            newAtom.isotope   = a.isotope;
            newAtom.mapNumber = a.mapNumber;
            newAtom.hydrogens = a.hydrogens;
            newAtom.aromatic  = a.aromatic;
            newAtom.chirality = a.chirality;
            newAtom.radical   = a.radical || 0;
            newAtom.rgroup    = a.rgroup || 0;
            newAtom.attachPoint = a.attachPoint || 0;
            newAtom.rgroupMember = a.rgroupMember || 0;
            newAtom.alias = a.alias || '';
            idMap[a.id] = newAtom.id;
        }
        // Bonds go in the source order, so each atom keeps its neighbour order
        // and the @/@@ read from the molfile keeps its meaning.
        for (var i = 0; i < srcMol.bonds.length; i++) {
            var b = srcMol.bonds[i];
            var bond = destMol.addBond(idMap[b.atom1], idMap[b.atom2], b.type);
            if (bond) {
                bond.stereo = b.stereo;
                bond.stereoKind = b.stereoKind || '';
                if (b.depictStereo) {
                    bond.depictStereo = b.depictStereo;
                    bond.depictStereoFromAtom = idMap[b.depictStereoFromAtom];
                    bond.depictStereoDrawn = !!b.depictStereoDrawn;
                }
                if (b.endpoints && b.endpoints.length) {
                    bond.endpoints = b.endpoints.map(function(id) { return idMap[id]; })
                        .filter(function(id) { return id !== undefined; });
                    bond.attach = b.attach || 'ANY';
                }
            }
        }
    };

    MolEditor.prototype.options = function(optString) {
        this._parseOptions(optString);
        this.renderer.depictMode = !!this._options.depict;
        this.renderer.showHydrogens = this._options.hydrogens !== false;
        this.renderer.showMapNumbers = true;
        if (this._options.depict) {
            this.renderer.svg.style.cursor = 'default';
        } else {
            this.renderer.svg.style.cursor = 'crosshair';
        }
        this.render();
    };

    MolEditor.prototype._parseOptions = function(optString) {
        if (!optString) return;
        var parts = optString.split(/[,\s]+/);
        for (var i = 0; i < parts.length; i++) {
            var opt = parts[i].trim().toLowerCase();
            // name=number sets a number (minsubfragsize=2); a bare name sets
            // the option on, and a 'no' prefix turns it off.
            var kv = opt.match(/^([a-z][a-z0-9_]*)=(\d+)$/);
            if (kv) {
                this._options[kv[1]] = parseInt(kv[2], 10);
            } else if (opt.indexOf('no') === 0) {
                this._options[opt.substring(2)] = false;
            } else {
                this._options[opt] = true;
            }
        }
    };

    MolEditor.prototype.reset = function() {
        this.saveHistory();
        this.molecule.clear();
        this.changed();
    };

    MolEditor.prototype.clear = function() { this.reset(); };

    MolEditor.prototype.setSize = function(w, h) {
        this._container.style.width = w;
        this._container.style.height = h;
        var drawW = this._drawArea.clientWidth || 500;
        var drawH = this._drawArea.clientHeight || 380;
        this.renderer.setSize(drawW, drawH);
        this.render();
    };

    MolEditor.prototype.repaint = function() { this.render(); };

    /** Fallback for builds without the layout quality module. */
    function countAutoLayoutCrossings(mol) {
        var crossings = 0;
        for (var bi = 0; bi < mol.bonds.length; bi++) {
            var b1 = mol.bonds[bi];
            var a1 = mol.getAtom(b1.atom1), a2 = mol.getAtom(b1.atom2);
            if (!a1 || !a2) continue;
            for (var bj = bi + 1; bj < mol.bonds.length; bj++) {
                var b2 = mol.bonds[bj];
                if (b2.atom1 === b1.atom1 || b2.atom1 === b1.atom2 ||
                    b2.atom2 === b1.atom1 || b2.atom2 === b1.atom2) continue;
                var a3 = mol.getAtom(b2.atom1), a4 = mol.getAtom(b2.atom2);
                if (!a3 || !a4) continue;
                var d1 = (a4.x - a3.x) * (a1.y - a3.y) - (a4.y - a3.y) * (a1.x - a3.x);
                var d2 = (a4.x - a3.x) * (a2.y - a3.y) - (a4.y - a3.y) * (a2.x - a3.x);
                var d3 = (a2.x - a1.x) * (a3.y - a1.y) - (a2.y - a1.y) * (a3.x - a1.x);
                var d4 = (a2.x - a1.x) * (a4.y - a1.y) - (a2.y - a1.y) * (a4.x - a1.x);
                if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
                    ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) {
                    crossings++;
                }
            }
        }
        return crossings;
    }

    /** Regenerate coordinates and preserve each reaction component's centre. */
    MolEditor.prototype._autoLayout = function() {
        if (this.molecule.isEmpty()) return;
        this.saveHistory();

        if (typeof Layout === 'undefined' || !Layout.layout) {
            this.renderer.centerMolecule();
            this.render();
            return;
        }

        var mol = this.molecule;
        // Wedges read from a molfile fit the old coordinates. Their centres
        // carry @/@@ from when the file was read, and the layout draws new
        // wedges from those, so drop the old ones rather than show both.
        mol.bonds.forEach(function(b) {
            var centre = b.stereoKind === 'wedge' && b.stereo ? mol.getAtom(b.atom1) : null;
            if (centre && centre.chirality) { b.stereo = 0; b.stereoKind = ''; }
        });
        // A reaction's sides are defined by component positions relative to
        // its arrow. Keep each component centred where it started when the
        // layout engine repacks the disconnected fragments.
        var reactionCentres = mol.reactionArrow ? mol.getComponents().map(function(ids) {
            var x = 0, y = 0;
            ids.forEach(function(id) { var atom = mol.getAtom(id); x += atom.x; y += atom.y; });
            return { ids: ids, x: x / ids.length, y: y / ids.length };
        }) : null;
        Layout.layout(mol);
        if (reactionCentres) reactionCentres.forEach(function(component) {
            var x = 0, y = 0;
            component.ids.forEach(function(id) { var atom = mol.getAtom(id); x += atom.x; y += atom.y; });
            var dx = component.x - x / component.ids.length;
            var dy = component.y - y / component.ids.length;
            component.ids.forEach(function(id) { var atom = mol.getAtom(id); atom.x += dx; atom.y += dy; });
        });


        // A position-variation substituent is laid out as its own fragment;
        // put it back beside the atoms it may attach to.
        if (mol.multicentreBonds && mol.multicentreBonds().length) {
            mol.placeMulticentreSubstituents();
        }
        _refreshDepictedWedges(mol);

        if (reactionCentres && typeof mol.computeReactionPlusSigns === 'function') {
            mol.reactionPlusSigns = mol.computeReactionPlusSigns(mol.reactionArrow);
        }

        this.renderer.centerMolecule(mol.reactionArrow ? undefined : this.renderer.scale);
        this.render();
        var quality = Layout.quality ? Layout.quality(mol) : {};
        var crossings = typeof quality.crossings === 'number' ? quality.crossings : countAutoLayoutCrossings(mol);
        var note = quality.hardFailures > 0
            ? ' (' + quality.hardFailures + ' quality warnings)'
            : (crossings > 0 ? ' (' + crossings + ' crossings)' : '');
        this.showInfo('Layout applied' + note + ' — Ctrl+Z to undo');
        this._fireCallback('AfterStructureModified');
    };

    /**
     * Zoom to fit the entire molecule in the viewport with padding.
     */
    MolEditor.prototype._zoomToFit = function() {
        if (this.molecule.isEmpty()) return;
        this.renderer.centerMolecule(3);
        this.render();
        this.showInfo('Zoom: ' + Math.round(this.renderer.scale * 100) + '%');
    };

    MolEditor.prototype.totalNumberOfAtoms = function() { return this.molecule.atoms.length; };
    MolEditor.prototype.totalNumberOfBonds = function() { return this.molecule.bonds.length; };

    MolEditor.prototype.getAtom = function(molIdx, atomIdx) {
        var atom = this.molecule.atoms[atomIdx - 1]; // 1-indexed
        if (!atom) return null;
        return {
            x: atom.x, y: atom.y, atom: atom.symbol, charge: atom.charge,
            isotope: atom.isotope, mapNumber: atom.mapNumber,
            numExplicitHydrogens: this.molecule.calcHydrogens(atom.id),
            markingNumber: 0, backGroundColor: 0
        };
    };

    MolEditor.prototype.getBond = function(molIdx, bondIdx) {
        var bond = this.molecule.bonds[bondIdx - 1]; // 1-indexed
        if (!bond) return null;
        return {
            atom1: bond.atom1, atom2: bond.atom2, bondType: bond.type,
            stereo: bond.stereo, reactionComponent: 0, markingNumber: 0, backGroundColor: 0
        };
    };

    MolEditor.prototype.showInfo = function(msg) {
        var info = this._container.querySelector('#bime-info');
        if (info) info.textContent = msg || '';
    };

    /**
     * Validate a SMILES string: parse it and report atom/bond count or error.
     * Returns { valid: bool, atoms: n, bonds: n, smiles: canonicalSmiles, error: string|null }
     */
    MolEditor.prototype.validateSmiles = function(smilesStr) {
        if (!smilesStr || !smilesStr.trim()) return { valid: false, atoms: 0, bonds: 0, smiles: '', error: 'Empty input', warnings: [] };
        try {
            var testMol = new Molecule();
            testMol.parseErrors = [];
            testMol.parseWarnings = [];
            SmilesParser.parse(smilesStr.trim(), testMol);

            // Check for parse errors (fatal)
            if (testMol.parseErrors && testMol.parseErrors.length > 0) {
                return { valid: false, atoms: 0, bonds: 0, smiles: '', error: testMol.parseErrors[0], warnings: testMol.parseWarnings || [] };
            }
            if (testMol.atoms.length === 0) {
                return { valid: false, atoms: 0, bonds: 0, smiles: '', error: 'No atoms parsed', warnings: [] };
            }

            var canonical = SmilesWriter.write(testMol);
            var warnings = testMol.parseWarnings || [];
            return { valid: true, atoms: testMol.atoms.length, bonds: testMol.bonds.length, smiles: canonical, error: null, warnings: warnings };
        } catch (e) {
            return { valid: false, atoms: 0, bonds: 0, smiles: '', error: e.message || 'Parse error', warnings: [] };
        }
    };

    /**
     * Show a SMILES validation prompt inline in the status bar.
     */
    MolEditor.prototype._promptValidateSmiles = function() {
        var self = this;
        var bar = this._statusBar;

        // Build inline input
        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<input id="bime-validate-input" type="text" placeholder="Paste SMILES to validate..." ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:11px;font-family:var(--font-mono,monospace);background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-validate-btn" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer">Check</button>' +
            '<span id="bime-validate-result" style="font-size:11px;font-weight:600"></span>' +
            '<button id="bime-validate-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px" title="Close">&times;</button>' +
            '</div>';

        var input = bar.querySelector('#bime-validate-input');
        var btn = bar.querySelector('#bime-validate-btn');
        var result = bar.querySelector('#bime-validate-result');
        var closeBtn = bar.querySelector('#bime-validate-close');

        function doValidate() {
            var val = input.value.trim();
            var res = self.validateSmiles(val);
            if (res.valid) {
                var msg = '\u2713 Valid \u2014 ' + res.atoms + ' atoms, ' + res.bonds + ' bonds';
                if (res.warnings && res.warnings.length > 0) {
                    result.style.color = '#ca8a04';
                    msg += ' \u26a0 ' + res.warnings[0];
                } else {
                    result.style.color = '#059669';
                }
                result.textContent = msg;
            } else {
                result.style.color = '#dc2626';
                result.textContent = '\u2717 ' + (res.error || 'Invalid');
            }
        }

        function doClose() {
            self._resetStatusBar();
        }

        function doLoadAndClose() {
            var val = input.value.trim();
            var res = self.validateSmiles(val);
            if (res.valid) {
                self.readGenericMolecularInput(val);
                doClose();
            }
        }

        btn.addEventListener('click', doValidate);
        closeBtn.addEventListener('click', doClose);
        input.addEventListener('keydown', function(e) {
            if (e.key === 'Enter') {
                if (e.shiftKey) doLoadAndClose();
                else doValidate();
            }
            if (e.key === 'Escape') doClose();
        });
        input.focus();
    };

    // =========================================================================
    // Status bar utilities
    // =========================================================================

    /** Reset the status bar to its default state. */
    MolEditor.prototype._resetStatusBar = function() {
        this._statusBar.innerHTML = '<span id="bime-info"></span><span style="color:' + BRAND_COLOR + ';font-weight:600;font-size:10px">BIME \u2014 BioInception Molecular Editor</span>';
    };

    // =========================================================================
    // Atom-atom mapping (AAM) \u2014 pure-JS implementation
    //
    // BIME ships a built-in atom-atom mapper that runs entirely in the
    // browser with zero external dependencies and zero external network
    // calls. See editor/RDT.js for the engine.
    // =========================================================================

    // =========================================================================
    // SMARTS substructure search
    // =========================================================================

    /**
     * Show a SMARTS search prompt inline in the status bar.
     */
    MolEditor.prototype._promptSmartsSearch = function() {
        var self = this;
        var bar = this._statusBar;

        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<input id="bime-smarts-input" type="text" placeholder="Paste SMARTS pattern (e.g. [#6]~[#7]) ..." ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:11px;font-family:var(--font-mono,monospace);background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-smarts-btn" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer">Search</button>' +
            '<span id="bime-smarts-result" style="font-size:11px;font-weight:600"></span>' +
            '<button id="bime-smarts-clear" style="padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:10px;font-weight:600" title="Clear highlights">Clear</button>' +
            '<button id="bime-smarts-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px" title="Close">&times;</button>' +
            '</div>';

        var input = bar.querySelector('#bime-smarts-input');
        var btn = bar.querySelector('#bime-smarts-btn');
        var result = bar.querySelector('#bime-smarts-result');
        var clearBtn = bar.querySelector('#bime-smarts-clear');
        var closeBtn = bar.querySelector('#bime-smarts-close');

        function doSearch() {
            var val = input.value.trim();
            if (!val) { result.textContent = ''; return; }
            var count = self.matchSmarts(val);
            if (count > 0) {
                result.style.color = '#059669';
                result.textContent = '\u2713 ' + count + ' match' + (count > 1 ? 'es' : '');
            } else {
                result.style.color = '#dc2626';
                result.textContent = '\u2717 No match';
            }
            self.render();
        }

        function doClear() {
            self._clearSmartsHighlights();
            self.render();
            result.textContent = '';
        }

        function doClose() {
            self._clearSmartsHighlights();
            self.render();
            self._resetStatusBar();
        }

        btn.addEventListener('click', doSearch);
        clearBtn.addEventListener('click', doClear);
        closeBtn.addEventListener('click', doClose);
        input.addEventListener('keydown', function(e) {
            if (e.key === 'Enter') doSearch();
            if (e.key === 'Escape') doClose();
        });
        input.focus();
    };

    /**
     * Clear SMARTS highlighting from all atoms and bonds.
     */
    MolEditor.prototype._clearSmartsHighlights = function() {
        // FIX: preserve sticky AAM map-partner highlights. SMARTS uses
        // (highlighted + bgColor) for matches, while AAM uses
        // (highlighted + mapHighlighted) for sticky pins. Clearing
        // `highlighted` for atoms whose mapHighlighted flag is set
        // would silently drop the user's pinned map-partner view.
        for (var i = 0; i < this.molecule.atoms.length; i++) {
            var a = this.molecule.atoms[i];
            if (!a.mapHighlighted) a.highlighted = false;
            a.bgColor = null;
        }
        for (var i = 0; i < this.molecule.bonds.length; i++) {
            this.molecule.bonds[i].highlighted = false;
            this.molecule.bonds[i].bgColor = null;
        }
    };

    /**
     * Write SMARTS for the current molecule (if it has query constraints).
     * @returns {string} SMARTS pattern
     */
    MolEditor.prototype.smarts = function() {
        if (typeof SmartsWriter !== 'undefined') return SmartsWriter.write(this.molecule);
        return '';
    };

    /**
     * Match a SMARTS string against the current molecule.
     * Highlights matching atoms in teal.
     * @param {string} smartsString
     * @returns {number} number of matches found
     */
    MolEditor.prototype.matchSmarts = function(smartsString) {
        if (typeof SmartsMatch === 'undefined' || typeof SmartsParser === 'undefined') return 0;
        return SmartsMatch.highlightSmarts(this.molecule, smartsString);
    };

    /**
     * Load a SMARTS pattern as a query molecule into the editor.
     * @param {string} smartsString
     */
    MolEditor.prototype.readSmarts = function(smartsString) {
        if (typeof SmartsParser === 'undefined') return;
        var queryMol = SmartsParser.parse(smartsString);
        if (!queryMol) return;
        this.saveHistory();
        this.molecule.clear();
        // Copy query molecule into editor molecule
        var idMap = {};
        for (var i = 0; i < queryMol.atoms.length; i++) {
            var qa = queryMol.atoms[i];
            var a = this.molecule.addAtom(qa.symbol, qa.x, qa.y);
            a.aromatic = qa.aromatic;
            a.queryConstraints = qa.queryConstraints;
            a.isQuery = true;
            if (qa.hydrogens >= 0) a.hydrogens = qa.hydrogens;
            idMap[qa.id] = a.id;
        }
        for (var i = 0; i < queryMol.bonds.length; i++) {
            var qb = queryMol.bonds[i];
            var bond = this.molecule.addBond(idMap[qb.atom1], idMap[qb.atom2], qb.type);
            if (bond) {
                bond.queryType = qb.queryType;
                bond.isQuery = true;
            }
        }
        this.molecule.isQuery = true;
        this.renderer.centerMolecule(1);
        this.changed();
    };

    MolEditor.prototype.getMolecularAreaGraphicsString = function() {
        return this.renderer.getSVGString();
    };

    MolEditor.prototype.hasMolecule = function() { return !this.molecule.isEmpty(); };
    MolEditor.prototype.numberOfMolecules = function() { return this.molecule.getComponents().length; };
    MolEditor.prototype.isDepictMode = function() { return !!this._options.depict; };

    MolEditor.prototype.getSupportedFileFormats = function() {
        return ['SMILES', 'MOL V2000', 'MOL V3000', 'RXN'];
    };

    // =========================================================================
    // Substructure / MCS integration — in-browser only.
    // MCS, substructure search, and Tanimoto similarity via the bundled
    // SMSDMCS / SMSDGraph / SMSDBatch JS modules. Everything runs entirely
    // in the browser.
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // @see https://github.com/asad/SMSD
    // =========================================================================

    /**
     * Find the Maximum Common Substructure between the current molecule and
     * a second molecule given as SMILES.
     * @param {string} smiles2 - SMILES of the second molecule
     * @returns {Promise<Object>} {mcs, atoms1, atoms2, tanimoto}
     */
    MolEditor.prototype.findMCS = function(smiles2, chemOpts, mcsOpts) {
        var self = this;
        var smiles1 = this.smiles();
        if (!smiles1) return Promise.reject(new Error('No molecule in editor'));
        if (!smiles2)  return Promise.reject(new Error('Second SMILES required'));

        // Built-in JavaScript MCS — runs entirely in the browser, no server.
        if (typeof SMSDMCS !== 'undefined' && typeof SMSDGraph !== 'undefined' && SMSDMCS.findMCS) {
            try {
                var mol2 = new Molecule();
                SmilesParser.parse(smiles2, mol2);
                var SG = SMSDGraph.SMSDGraph || SMSDGraph;
                var g1 = new SG(self.molecule);
                var g2 = new SG(mol2);
                var mcsResult = SMSDMCS.findMCS(g1, g2, chemOpts, mcsOpts);
                var rawMapping = mcsResult.mapping || {};
                // v1.4.1 (bug-fix #15): SMSDMCS returns graph-index mappings;
                // translate to atom-IDs so downstream `_applyMCSHighlights`
                // (which keys into `mol.getAtom(id)`) is correct on
                // molecules with non-monotonic atom IDs (after deletes).
                var atomIdMapping = (typeof SMSDMCS.translateToAtomIds === 'function')
                    ? SMSDMCS.translateToAtomIds(rawMapping, g1, g2)
                    : rawMapping;
                var atoms1 = Object.keys(atomIdMapping).map(Number);
                var atoms2 = [];
                for (var ki = 0; ki < atoms1.length; ki++) {
                    atoms2.push(+atomIdMapping[atoms1[ki]]);
                }
                var localData = {
                    mcs: '',
                    atoms1: atoms1,
                    atoms2: atoms2,
                    mapping: atomIdMapping,
                    tanimoto: mcsResult.tanimoto || 0,
                    size: mcsResult.size || 0
                };
                self.clearHighlights();
                self._lastMCSResult = localData;
                self._lastMCSQuery = smiles2;
                self._applyMCSHighlights(localData);
                self.render();
                return Promise.resolve(localData);
            } catch(e) {
                return Promise.reject(new Error('MCS search failed: ' + (e.message || e)));
            }
        }

        return Promise.reject(new Error('MCS search not available (SMSDMCS module missing)'));
    };

    /**
     * Apply MCS highlighting to the current molecule.
     */
    MolEditor.prototype._applyMCSHighlights = function(data) {
        var mcsSmiles = data.mcs || '';
        // Clear previous MCS map numbers
        for (var c = 0; c < this.molecule.atoms.length; c++) {
            this.molecule.atoms[c].mcsMapNumber = 0;
        }

        var matchedAtoms = 0;
        var matchedBonds = 0;
        var mapCounter = 1;
        var mapping = data.mapping || {};

        if (mcsSmiles && typeof SmartsMatch !== 'undefined' && typeof SmartsParser !== 'undefined') {
            var matches = SmartsMatch.matchSmarts(this.molecule, mcsSmiles);
            if (matches && matches.length > 0) {
                var smartsMapping = matches[0];
                var atomSet = {};
                for (var qId in smartsMapping) {
                    if (!smartsMapping.hasOwnProperty(qId)) continue;
                    var targetAtomId = smartsMapping[qId];
                    var atom = this.molecule.getAtom(targetAtomId);
                    if (atom) {
                        atom.bgColor = '#99f6e4';
                        atom.mcsMapNumber = mapCounter++;
                        atomSet[targetAtomId] = true;
                        matchedAtoms++;
                    }
                }
                for (var b = 0; b < this.molecule.bonds.length; b++) {
                    var bond = this.molecule.bonds[b];
                    if (atomSet[bond.atom1] && atomSet[bond.atom2]) {
                        bond.bgColor = '#99f6e4';
                        matchedBonds++;
                    }
                }
            }
        } else if (data.atoms1 && data.atoms1.length > 0) {
            var atomSet2 = {};
            for (var i = 0; i < data.atoms1.length; i++) {
                var idx = data.atoms1[i];
                if (idx < this.molecule.atoms.length) {
                    this.molecule.atoms[idx].bgColor = '#99f6e4';
                    this.molecule.atoms[idx].mcsMapNumber = mapCounter++;
                    atomSet2[this.molecule.atoms[idx].id] = true;
                    matchedAtoms++;
                }
            }
            for (var b = 0; b < this.molecule.bonds.length; b++) {
                var bond = this.molecule.bonds[b];
                if (atomSet2[bond.atom1] && atomSet2[bond.atom2]) {
                    bond.bgColor = '#99f6e4';
                    matchedBonds++;
                }
            }
        }
        data._matchedAtoms = matchedAtoms;
        data._matchedBonds = matchedBonds;
    };

    /**
     * Fingerprint-based similarity search against common molecules library.
     */
    MolEditor.prototype._doSimilaritySearch = function(smiles1, smiles2, resultEl, exportBtn) {
        var self = this;
        var SG = (typeof SMSDGraph !== 'undefined') ? (SMSDGraph.SMSDGraph || SMSDGraph) : null;
        var Batch = (typeof SMSDBatch !== 'undefined') ? SMSDBatch : null;
        if (!SG || !Batch || !Batch.generateFingerprint || !Batch.tanimotoFingerprint) {
            resultEl.style.color = '#dc2626';
            resultEl.textContent = 'Fingerprint search not available';
            return;
        }

        // If smiles2 given, do pairwise similarity
        if (smiles2) {
            var mol1 = this.molecule;
            var mol2 = new Molecule();
            SmilesParser.parse(smiles2, mol2);
            var g1 = new SG(mol1);
            var g2 = new SG(mol2);
            var fp1 = Batch.generateFingerprint(g1);
            var fp2 = Batch.generateFingerprint(g2);
            var tani = Batch.tanimotoFingerprint(fp1, fp2);
            resultEl.style.color = '#059669';
            resultEl.textContent = 'Tanimoto: ' + tani.toFixed(3);
            resultEl.title = 'Path fingerprint similarity (1024-bit)';
            return;
        }

        // Search against common molecules library
        if (typeof COMMON_MOLECULES === 'undefined' || !COMMON_MOLECULES.length) {
            resultEl.style.color = '#dc2626';
            resultEl.textContent = 'No molecule library loaded';
            return;
        }

        var queryMol = this.molecule;
        var gQ = new SG(queryMol);
        var fpQ = Batch.generateFingerprint(gQ);
        var hits = [];
        for (var i = 0; i < COMMON_MOLECULES.length; i++) {
            var entry = COMMON_MOLECULES[i];
            try {
                var m = new Molecule();
                SmilesParser.parse(entry.smiles, m);
                var g = new SG(m);
                var fp = Batch.generateFingerprint(g);
                var score = Batch.tanimotoFingerprint(fpQ, fp);
                if (score > 0.3) {
                    hits.push({ name: entry.name, smiles: entry.smiles, score: score });
                }
            } catch(e) { /* skip invalid */ }
        }
        hits.sort(function(a, b) { return b.score - a.score; });
        var top = hits.slice(0, 10);
        if (top.length === 0) {
            resultEl.style.color = '#ca8a04';
            resultEl.textContent = 'No similar molecules found (threshold 0.3)';
            return;
        }
        resultEl.style.color = '#059669';
        var topNames = top.map(function(h) { return h.name + ' (' + h.score.toFixed(2) + ')'; });
        resultEl.textContent = 'Top: ' + topNames.slice(0, 5).join(', ');
        resultEl.title = top.map(function(h) { return h.name + ': ' + h.score.toFixed(3) + ' [' + h.smiles + ']'; }).join('\n');

        // Make clicking a result load it
        resultEl.style.cursor = 'pointer';
        resultEl.onclick = function() {
            if (top.length > 0) {
                self.readGenericMolecularInput(top[0].smiles);
                self.showInfo('Loaded: ' + top[0].name);
            }
        };
    };

    /**
     * Show similarity search prompt in the status bar.
     */
    MolEditor.prototype._promptSimSearch = function() {
        var self = this;
        var bar = this._statusBar;
        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<input id="bime-sim-input" type="text" placeholder="SMILES to compare (leave empty to search library)..." ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:11px;font-family:var(--font-mono,monospace);background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-sim-btn" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer;white-space:nowrap">Search</button>' +
            '<span id="bime-sim-result" style="font-size:11px;font-weight:600"></span>' +
            '<button id="bime-sim-clear" style="padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:10px;font-weight:600">Clear</button>' +
            '<button id="bime-sim-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px">&times;</button>' +
            '</div>';

        var input = bar.querySelector('#bime-sim-input');
        var btn = bar.querySelector('#bime-sim-btn');
        var result = bar.querySelector('#bime-sim-result');
        var clearBtn = bar.querySelector('#bime-sim-clear');
        var closeBtn = bar.querySelector('#bime-sim-close');

        function doSearch() {
            var smiles1 = self.smiles();
            if (!smiles1) {
                result.style.color = '#dc2626';
                result.textContent = 'Draw a molecule first';
                return;
            }
            result.style.color = '#ca8a04';
            result.textContent = 'Searching...';
            try {
                self._doSimilaritySearch(smiles1, input.value.trim(), result);
            } catch(e) {
                result.style.color = '#dc2626';
                result.textContent = 'Error: ' + (e.message || 'unknown');
            }
        }

        btn.addEventListener('click', doSearch);
        input.addEventListener('keydown', function(e) { if (e.key === 'Enter') doSearch(); });
        clearBtn.addEventListener('click', function() {
            self.clearHighlights();
            self.render();
            result.textContent = '';
        });
        closeBtn.addEventListener('click', function() {
            self.clearHighlights();
            self.render();
            bar.innerHTML = '';
        });
        input.focus();
    };

    /**
     * Toggle display of atom-atom mapping numbers on all atoms.
     */
    MolEditor.prototype.toggleMapNumbers = function() {
        this.renderer.showMapNumbers = !this.renderer.showMapNumbers;
        this.render();
        return this.renderer.showMapNumbers;
    };

    /**
     * Run atom-atom mapping on the current reaction. Requires a
     * reactionArrow on the molecule; otherwise shows
     * an info message and returns. Mutates atom.mapNumber in place and
     * re-renders. The bond-change report is exposed via the status line.
     */
    MolEditor.prototype._runRdtAutoMap = function() {
        if (!this.molecule || !this.molecule.reactionArrow) {
            this.showInfo('Auto-map: draw a reaction arrow first');
            return;
        }
        if (typeof RDT === 'undefined' || !RDT.mapReaction) {
            this.showInfo('Auto-map: RDT module not loaded');
            return;
        }
        var t0 = Date.now();
        var result;
        try {
            var candidate = this.molecule.clone({ preserveIds: true });
            result = RDT.mapReaction(candidate, { timeoutMs: 10000, canonical: true });
        } catch (e) {
            // v1.4.1 (bug-fix #1): bail BEFORE saveHistory so a failed AAM
            // doesn't leave a no-op snapshot atop the undo stack.
            this.showInfo('Auto-map failed: ' + (e.message || e));
            return;
        }
        if (!result || result.status !== 'mapped') {
            var reason = result && result.warnings && result.warnings.join('; ');
            this.showInfo('Auto-map: ' + (reason || 'no mapping found'));
            return;
        }
        this.saveHistory();
        this.molecule.atoms.forEach(function(atom) {
            atom.mapNumber = candidate.getAtom(atom.id).mapNumber;
        });
        var elapsed = Date.now() - t0;
        // v1.4.1 (bug-fix #3): clear stale halo caches BEFORE writing new
        // ones, so a fallback path doesn't leave the previous run's state
        // alongside the current one. Both `subFragments` and `componentPairs`
        // are caches consumers may read independently of the renderer; they
        // must not drift relative to each other or to the live molecule.
        this.molecule.subFragments = [];
        this.molecule.componentPairs = [];
        // Make sure the mapping is visible in the renderer (Number atoms ON).
        this.renderer.showMapNumbers = true;
        // Sync the "Map #" toolbar toggle button state.
        var tmBtn0 = this._toolbarButtons && this._toolbarButtons['togglemap'];
        if (tmBtn0) { tmBtn0.style.opacity = '1'; }
        // v1.4.1 (bug-fix #23): respect a user who has explicitly toggled
        // halos OFF — only force colorAtoms on if it has not been touched
        // (undefined) or is currently true. If the user pressed the Colors
        // button to disable halos, keep their preference.
        if (this.renderer.colorAtoms !== false) { this.renderer.colorAtoms = true; }
        // v1.4.1: populate the renderer's per-atom halo overlay from the AAM
        // result using per-MCS-sub-fragment groups (preserved-bond union-find).
        // Each "sub-fragment" is a maximal connected sub-graph of mapped atoms
        // whose mapped product atoms are also bonded with the same skeleton —
        // that is, a rigid scaffold piece that survived intact through the
        // reaction. Bond-change events break sub-fragments. This produces the
        // RDT-style three-colour visualisation in classic enzyme diagrams
        // (e.g. blue scaffold + green scaffold + orange transferred phosphate).
        var rendererPairs = [];
        var nSubFrags = 0;
        // v1.4.1 (bug-fix #22): allow callers to set MolEditor.options
        // 'minsubfragsize=N' to filter out single-atom sub-fragments and
        // similar clutter. Default 1 (keep all).
        var minSize = 1;
        if (this._options && typeof this._options.minsubfragsize === 'number') {
            minSize = this._options.minsubfragsize;
        }
        // v1.4.1 (bug-fix #18): track whether the sub-fragment derivation
        // succeeded, even when it returned []. A correctly-empty result (zero
        // mapped atoms) should NOT trigger the v1.4.0 fallback — that would
        // paint molecule-pair halos for a reaction the AAM rejected.
        var subFragsSucceeded = false;
        if (typeof RDT.deriveSubFragments === 'function') {
            try {
                var subFrags = RDT.deriveSubFragments(result, { minSize: minSize });
                rendererPairs = subFrags.slice();
                nSubFrags = subFrags.length;
                this.molecule.subFragments = subFrags;
                subFragsSucceeded = true;
            } catch (sfe) {
                // v1.4.1 (bug-fix #17): surface the failure rather than
                // silently swallowing it. A surfaced warning lets users know
                // the renderer has fallen back to component-pair halos.
                if (typeof console !== 'undefined' && console.warn) {
                    console.warn('BIME: RDT.deriveSubFragments failed', sfe);
                }
                rendererPairs = [];
                subFragsSucceeded = false;
            }
        }
        // v1.4.1 fallback: ONLY when sub-fragments truly errored (not when
        // they correctly returned []) does the v1.4.0 component-pair painter
        // kick in — otherwise zero-mapped reactions get spurious halos.
        if (!subFragsSucceeded && typeof RDT.deriveComponentPairs === 'function') {
            try {
                var pal = (typeof Renderer !== 'undefined' && Renderer.COMPONENT_PAIR_PALETTE)
                    ? Renderer.COMPONENT_PAIR_PALETTE : null;
                var atomIdPairs = RDT.deriveComponentPairs(result, pal);
                var compPairs = (result && result.componentPairs) ? result.componentPairs : [];
                rendererPairs = atomIdPairs.slice();
                for (var ci = 0; ci < rendererPairs.length; ci++) {
                    var entry = rendererPairs[ci];
                    var match = null;
                    for (var cj = 0; cj < compPairs.length; cj++) {
                        if (compPairs[cj].reactantCompIdx === entry.reactantComponentIdx &&
                            compPairs[cj].productCompIdx === entry.productComponentIdx) {
                            match = compPairs[cj];
                            break;
                        }
                    }
                    if (match) { entry.paletteIndex = match.paletteIndex; }
                    else { entry.paletteIndex = ci; }
                }
                this.molecule.componentPairs = compPairs;
            } catch (cpe) {
                if (typeof console !== 'undefined' && console.warn) {
                    console.warn('BIME: RDT.deriveComponentPairs failed', cpe);
                }
                rendererPairs = [];
            }
        }
        this.renderer.componentPairs = rendererPairs;
        this.renderer.showComponentPairs = true;
        // v2.0.63: forward the AAM bondChanges array onto the renderer so
        // the RC/BC toggles have data to draw ({type, reactantBond,
        // productBond, atoms} per RDT.annotateBondChanges; the renderer reads
        // that shape). It paints them when showReactionCenter /
        // showBondChanges is on.
        this.renderer.bondChanges = (result && result.bondChanges) || [];
        // Fingerprint the bonds, so the changes are not drawn (or exported)
        // once the structure is edited.
        this.renderer.bondChangesKey = Renderer.bondKey(this.molecule);
        // Sync the toolbar pair-toggle and colors-toggle button states.
        var ppBtn = this._toolbarButtons && this._toolbarButtons['togglepairs'];
        if (ppBtn) { ppBtn.style.opacity = '1'; }
        var caBtn0 = this._toolbarButtons && this._toolbarButtons['togglecolors'];
        if (caBtn0) { caBtn0.style.opacity = this.renderer.colorAtoms ? '1' : '0.4'; }

        this.render();
        var nMapped = 0;
        for (var i = 0; i < this.molecule.atoms.length; i++) {
            if (this.molecule.atoms[i].mapNumber > 0) { nMapped++; }
        }
        var nChanges = (result && result.bondChanges) ? result.bondChanges.length : 0;
        // v1.4.1 (bug-fix #26): the status line distinguishes
        //   "components paired"  — how many reactant molecules pair with how
        //                          many product molecules (whole-molecule
        //                          mapping coverage),
        // from
        //   "rigid sub-fragments" — how many connected mapped sub-graphs
        //                           survived through the reaction without
        //                           any bond change (the colour groups the
        //                           user actually sees on screen).
        // The two numbers usually differ — and disagreeing is the *signal*
        // that the chemistry has bond-change events that subdivided a
        // component pair into more than one rigid piece.
        var nPairs = (result && result.componentPairs)
            ? result.componentPairs.filter(function(p) { return p.paletteIndex >= 0; }).length
            : 0;
        // v1.4.0: surface the normalised confidence in the status line.
        var conf = (result && typeof result.confidence === 'number') ? result.confidence : 0;
        var msg = 'Auto-map · ' + (result.strategy || 'no winner') +
            ' · ' + nPairs + ' comp pair' + (nPairs === 1 ? '' : 's') +
            ' · ' + nSubFrags + ' sub-frag' + (nSubFrags === 1 ? '' : 's') +
            ' · ' + nMapped + ' atoms mapped · ' +
            nChanges + ' bond change' + (nChanges === 1 ? '' : 's') +
            ' · Confidence = ' + conf.toFixed(5) +
            ' · ' + elapsed + ' ms';
        if (result.timedOut) { msg += ' (timed out)'; }
        if (result.warnings && result.warnings.length > 0) {
            msg += ' [' + result.warnings.join('; ') + ']';
        }
        this.showInfo(msg);
        this._fireCallback('AfterStructureModified');
    };

    /**
     * v1.4.0: toggle per-atom halo rendering (the "Color atoms" UI checkbox).
     * Returns the new state. Leaves componentPairs intact so toggling does
     * not lose the pair data — only suppresses the halos visually.
     */
    MolEditor.prototype.toggleColorAtoms = function() {
        if (!this.renderer) return false;
        this.renderer.colorAtoms = !this.renderer.colorAtoms;
        this.render();
        return this.renderer.colorAtoms;
    };

    /**
     * v1.4.0: clear the mol-mol component-pair overlay. Called when the user
     * presses the "Clear" toolbar button or loads a new molecule. Atom maps
     * themselves are not affected — only the visual pair boxes.
     */
    MolEditor.prototype.clearComponentPairs = function() {
        if (this.renderer) {
            this.renderer.componentPairs = [];
            // v2.0.63: drop the parallel RC/BC overlay data.
            this.renderer.bondChanges = [];
            this.render();
        }
    };

    /**
     * v1.4.0: toggle visibility of the mol-mol component-pair overlay
     * without dropping the underlying pair list. Returns the new state.
     */
    MolEditor.prototype.toggleComponentPairs = function() {
        if (!this.renderer) return false;
        this.renderer.showComponentPairs = !this.renderer.showComponentPairs;
        this.render();
        return this.renderer.showComponentPairs;
    };

    /**
     * v2.0.63: AAM visualisation toggles. Each follows the same shape:
     * toggle / set / get a renderer flag, repaint, return the new state.
     * Pre-existing toggles (component pairs, color atoms, show map
     * numbers) were already wired; these add the RC/BC/mapped-atom set.
     */
    MolEditor.prototype.toggleReactionCenter = function() {
        if (!this.renderer) return false;
        this.renderer.showReactionCenter = !this.renderer.showReactionCenter;
        this.render();
        return this.renderer.showReactionCenter;
    };
    MolEditor.prototype.toggleBondChanges = function() {
        if (!this.renderer) return false;
        this.renderer.showBondChanges = !this.renderer.showBondChanges;
        this.render();
        return this.renderer.showBondChanges;
    };
    MolEditor.prototype.toggleMappedAtoms = function() {
        if (!this.renderer) return false;
        this.renderer.showMappedAtoms = !this.renderer.showMappedAtoms;
        this.render();
        return this.renderer.showMappedAtoms;
    };
    /**
     * Set the colours and text the canvas, and the images saved from it, are
     * drawn with: any subset of Molecule.DRAW_STYLE, such as
     * { atoms: { O: '#c00000' }, cleaved: '#ff0000', fontFamily: 'Arial',
     * fontSize: 15 }. Null restores the defaults. Returns the style in use.
     */
    MolEditor.prototype.setStyle = function(overrides) {
        var st = this.renderer.setStyle(overrides);
        this.render();
        return st;
    };

    /** The style the canvas is drawn with (a copy). */
    MolEditor.prototype.getStyle = function() {
        return Molecule.drawStyle(this.renderer.styleOverrides);
    };

    /**
     * v2.0.63: set a custom colour for atoms matched by either element
     * symbol ('C', 'N', 'O', …) or by mapNumber as a string ('1', '2', …).
     * Empty value or `null` removes the override. Returns the new
     * colorOverrides object so callers can chain.
     */
    MolEditor.prototype.setColorOverride = function(key, color) {
        if (!this.renderer) return null;
        if (!this.renderer.colorOverrides) { this.renderer.colorOverrides = {}; }
        if (!color) {
            delete this.renderer.colorOverrides[key];
        } else {
            this.renderer.colorOverrides[key] = color;
        }
        this.render();
        return this.renderer.colorOverrides;
    };
    MolEditor.prototype.clearColorOverrides = function() {
        if (!this.renderer) return null;
        this.renderer.colorOverrides = {};
        this.render();
        return this.renderer.colorOverrides;
    };

    /**
     * Compute Tanimoto similarity between the current molecule and another.
     * Runs entirely in-browser using the bundled SMSDBatch path-fingerprint
     * implementation; no server is contacted.
     * @param {string} smiles2 - SMILES of the second molecule
     * @returns {Promise<Object>} {tanimoto, smiles1, smiles2}
     */
    MolEditor.prototype.similarity = function(smiles2) {
        var smiles1 = this.smiles();
        if (!smiles1) return Promise.reject(new Error('No molecule in editor'));
        if (!smiles2)  return Promise.reject(new Error('Second SMILES required'));

        var SG = (typeof SMSDGraph !== 'undefined') ? (SMSDGraph.SMSDGraph || SMSDGraph) : null;
        var Batch = (typeof SMSDBatch !== 'undefined') ? SMSDBatch : null;
        if (!SG || !Batch || !Batch.generateFingerprint || !Batch.tanimotoFingerprint) {
            return Promise.reject(new Error('Fingerprint similarity not available'));
        }
        try {
            var mol2 = new Molecule();
            SmilesParser.parse(smiles2, mol2);
            var g1 = new SG(this.molecule);
            var g2 = new SG(mol2);
            var fp1 = Batch.generateFingerprint(g1);
            var fp2 = Batch.generateFingerprint(g2);
            var tani = Batch.tanimotoFingerprint(fp1, fp2);
            return Promise.resolve({ tanimoto: tani, smiles1: smiles1, smiles2: smiles2 });
        } catch (e) {
            return Promise.reject(new Error('Similarity failed: ' + (e.message || e)));
        }
    };

    /**
     * Show MCS prompt inline in the status bar.
     * Prompts for a second SMILES and highlights the common substructure
     * using the bundled in-browser SMSDMCS module.
     */
    MolEditor.prototype._promptMCS = function() {
        var self = this;
        var bar = this._statusBar;

        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<select id="bime-mcs-mode" style="padding:1px 4px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:10px;background:var(--color-bg,white);color:var(--color-text,#333);cursor:pointer">' +
            '<option value="default">MCS (all)</option>' +
            '<option value="ring">Ring only</option>' +
            '<option value="chain">Chain only</option>' +
            '<option value="connected">Connected</option>' +
            '<option value="disconnected">Disconnected</option>' +
            '<option value="similarity">Similarity</option>' +
            '</select>' +
            '<input id="bime-mcs-input" type="text" placeholder="Second SMILES (e.g. c1ccccc1O) ..." ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:11px;font-family:var(--font-mono,monospace);background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-mcs-btn" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer;white-space:nowrap">Find MCS</button>' +
            '<span id="bime-mcs-result" style="font-size:11px;font-weight:600"></span>' +
            '<button id="bime-mcs-export" style="display:none;padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:none;color:' + BRAND_COLOR + ';font-size:10px;font-weight:600;cursor:pointer;white-space:nowrap" title="Export MCS with highlights">Export MCS \u25be</button>' +
            '<button id="bime-mcs-clear" style="padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:10px;font-weight:600" title="Clear highlights">Clear</button>' +
            '<button id="bime-mcs-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px" title="Close">&times;</button>' +
            '</div>';

        var modeSelect = bar.querySelector('#bime-mcs-mode');
        var input = bar.querySelector('#bime-mcs-input');
        var btn = bar.querySelector('#bime-mcs-btn');
        var result = bar.querySelector('#bime-mcs-result');
        var exportBtn = bar.querySelector('#bime-mcs-export');
        var clearBtn = bar.querySelector('#bime-mcs-clear');
        var closeBtn = bar.querySelector('#bime-mcs-close');

        // Update button label and placeholder when mode changes
        modeSelect.addEventListener('change', function() {
            if (modeSelect.value === 'similarity') {
                btn.textContent = 'Search';
                input.placeholder = 'Leave empty to search library, or enter SMILES...';
            } else {
                btn.textContent = 'Find MCS';
                input.placeholder = 'Second SMILES (e.g. c1ccccc1O) ...';
            }
        });

        function doMCS() {
            var mode = modeSelect.value;
            var smiles1 = self.smiles();
            if (!smiles1) {
                result.style.color = '#dc2626';
                result.textContent = 'Draw a molecule first';
                exportBtn.style.display = 'none';
                return;
            }

            // Similarity search mode
            if (mode === 'similarity') {
                result.style.color = '#ca8a04';
                result.textContent = 'Searching...';
                exportBtn.style.display = 'none';
                try {
                    self._doSimilaritySearch(smiles1, input.value.trim(), result, exportBtn);
                } catch(e) {
                    result.style.color = '#dc2626';
                    result.textContent = 'Error: ' + (e.message || 'unknown');
                }
                return;
            }

            // MCS modes
            var smiles2 = input.value.trim();
            if (!smiles2) {
                result.style.color = '#dc2626';
                result.textContent = 'Enter a SMILES string';
                exportBtn.style.display = 'none';
                return;
            }

            // Build options based on mode
            var chemOpts = { matchAtomType: true, matchBondType: true };
            var mcsOpts = {};
            if (mode === 'ring') {
                chemOpts.ringMatchesRingOnly = true;
            } else if (mode === 'chain') {
                chemOpts.ringMatchesRingOnly = true;
                mcsOpts._chainOnly = true;
            } else if (mode === 'connected') {
                mcsOpts.connectedOnly = true;
            } else if (mode === 'disconnected') {
                mcsOpts.connectedOnly = false;
                mcsOpts.disconnectedMCS = true;
            }

            result.style.color = '#ca8a04';
            result.textContent = 'Computing MCS...';
            exportBtn.style.display = 'none';

            self.findMCS(smiles2, chemOpts, mcsOpts)
                .then(function(data) {
                    var atomCount = data._matchedAtoms || (data.atoms1 ? data.atoms1.length : 0);
                    var tani = data.tanimoto !== undefined ? data.tanimoto : '';
                    var taniStr = tani !== '' ? ', Tanimoto: ' + (typeof tani === 'number' ? tani.toFixed(2) : tani) : '';
                    result.style.color = '#059669';
                    result.textContent = 'MCS: ' + atomCount + ' atoms' + taniStr;
                    if (data.mcs) {
                        result.title = 'MCS SMILES: ' + data.mcs;
                    }
                    exportBtn.style.display = 'inline-flex';
                })
                .catch(function(err) {
                    result.style.color = '#dc2626';
                    result.textContent = 'MCS error: ' + (err.message || 'unknown');
                });
        }

        // Export MCS dropdown menu
        function showExportMenu() {
            // Remove existing menu
            var old = bar.querySelector('#bime-mcs-export-menu');
            if (old) { old.remove(); return; }

            var menu = document.createElement('div');
            menu.id = 'bime-mcs-export-menu';
            menu.style.cssText = 'position:absolute;bottom:100%;right:auto;z-index:200;background:white;border:1px solid var(--color-border,#e2e8f0);border-radius:6px;box-shadow:0 4px 16px rgba(0,0,0,0.12);padding:4px 0;min-width:140px;';
            var items = [
                { label: 'SVG', format: 'svg' },
                { label: 'PNG', format: 'png' },
                { label: 'Copy MCS SMILES', format: 'smiles' }
            ];
            items.forEach(function(item) {
                var opt = document.createElement('button');
                opt.style.cssText = 'display:block;width:100%;padding:6px 14px;border:none;background:none;text-align:left;cursor:pointer;font-size:11px;font-weight:500;color:#334155;';
                opt.textContent = item.label;
                opt.addEventListener('mouseenter', function() { opt.style.background = '#f0fdfa'; });
                opt.addEventListener('mouseleave', function() { opt.style.background = 'none'; });
                opt.addEventListener('click', function() {
                    menu.remove();
                    self.exportMCS(item.format);
                });
                menu.appendChild(opt);
            });
            exportBtn.style.position = 'relative';
            exportBtn.appendChild(menu);

            // Close menu on outside click
            function closeMenu(e) {
                if (!menu.contains(e.target) && e.target !== exportBtn) {
                    menu.remove();
                    document.removeEventListener('click', closeMenu);
                }
            }
            setTimeout(function() { document.addEventListener('click', closeMenu); }, 0);
        }

        function doClear() {
            self.clearHighlights();
            self.render();
            result.textContent = '';
            exportBtn.style.display = 'none';
            self._lastMCSResult = null;
        }

        function doClose() {
            self.clearHighlights();
            self.render();
            self._lastMCSResult = null;
            self._resetStatusBar();
        }

        btn.addEventListener('click', doMCS);
        exportBtn.addEventListener('click', showExportMenu);
        clearBtn.addEventListener('click', doClear);
        closeBtn.addEventListener('click', doClose);
        input.addEventListener('keydown', function(e) {
            if (e.key === 'Enter') doMCS();
            if (e.key === 'Escape') doClose();
        });
        input.focus();
    };

    /**
     * Back-compat stub. The legacy MCS server was removed in v1.0.3; MCS now
     * runs entirely in the browser via the SMSDMCS module. Always resolves
     * with true if the in-browser module is loaded.
     * @returns {Promise<boolean>}
     */
    MolEditor.prototype.checkSmsdServer = function() {
        var ok = (typeof SMSDMCS !== 'undefined' && typeof SMSDGraph !== 'undefined');
        return Promise.resolve(!!ok);
    };

    // =========================================================================
    // MCS Highlighting + Export
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Clear all bgColor highlights from atoms and bonds.
     * Removes MCS, SMARTS, and any custom highlighting.
     */
    MolEditor.prototype.clearHighlights = function() {
        for (var i = 0; i < this.molecule.atoms.length; i++) {
            this.molecule.atoms[i].highlighted = false;
            this.molecule.atoms[i].bgColor = null;
            this.molecule.atoms[i].mcsMapNumber = 0;
        }
        for (var i = 0; i < this.molecule.bonds.length; i++) {
            this.molecule.bonds[i].highlighted = false;
            this.molecule.bonds[i].bgColor = null;
        }
    };

    /**
     * Export the current molecule with MCS highlights.
     * @param {string} format - 'svg', 'png', or 'smiles'
     * @returns {string|undefined} MCS SMILES when format='smiles', otherwise triggers download
     */
    MolEditor.prototype.exportMCS = function(format) {
        var self = this;
        var data = this._lastMCSResult;

        if (format === 'smiles') {
            var mcsSmiles = data ? (data.mcs || '') : '';
            // Copy to clipboard if available
            if (mcsSmiles && navigator.clipboard) {
                navigator.clipboard.writeText(mcsSmiles).then(function() {
                    self.showInfo('MCS SMILES copied: ' + mcsSmiles);
                }).catch(function() {
                    self.showInfo('MCS SMILES: ' + mcsSmiles);
                });
            } else {
                this.showInfo(mcsSmiles ? 'MCS SMILES: ' + mcsSmiles : 'No MCS result');
            }
            return mcsSmiles;
        }

        if (this.molecule.isEmpty()) {
            this.showInfo('No molecule to export');
            return;
        }

        // Build filename: "mol1_vs_mol2_mcs.ext"
        var name = this._mcsExportFilename(format);

        if (format === 'svg') {
            if (typeof ImageExport !== 'undefined') {
                var svg = this._imageSvg(false);
                ImageExport.downloadSVG(svg, name);
                this.showInfo('Downloaded ' + name);
            } else {
                this.downloadSVG(name);
            }
        } else if (format === 'png') {
            if (typeof ImageExport !== 'undefined') {
                var opts = this._exportOptions();
                opts.scale = 2;
                this.showInfo('Exporting MCS PNG...');
                ImageExport.toPNG(this._displayMoleculeForExport(), opts).then(function(blob) {
                    ImageExport.downloadPNG(blob, name);
                    self.showInfo('Downloaded ' + name + ' (2x)');
                }).catch(function(err) {
                    self.showInfo('PNG export failed: ' + err.message);
                });
            } else {
                this.downloadPNG(name, 2);
            }
        }
    };

    /**
     * Generate a filename for MCS export: "mol1_vs_mol2_mcs.ext"
     * Uses molecule names when available, falls back to truncated SMILES.
     * @param {string} ext - file extension ('svg' or 'png')
     * @returns {string}
     */
    MolEditor.prototype._mcsExportFilename = function(ext) {
        var name1 = this.moleculeName || '';
        var name2 = '';

        // Try to get a human name for the query molecule
        if (this._lastMCSQuery) {
            // Check common molecules DB
            if (typeof COMMON_MOLECULES !== 'undefined' && COMMON_MOLECULES) {
                for (var i = 0; i < COMMON_MOLECULES.length; i++) {
                    if (COMMON_MOLECULES[i].smiles === this._lastMCSQuery) {
                        name2 = COMMON_MOLECULES[i].name;
                        break;
                    }
                }
            }
            if (!name2) {
                var q = this._lastMCSQuery;
                name2 = q.length <= 20 ? q.replace(/[^a-zA-Z0-9]/g, '_') : 'mol2';
            }
        }

        if (!name1) {
            var smi = this.smiles();
            name1 = (smi && smi.length <= 20) ? smi.replace(/[^a-zA-Z0-9]/g, '_') : 'mol1';
        }

        // Sanitise and truncate
        name1 = name1.replace(/[^a-zA-Z0-9_\-]/g, '_').substring(0, 24);
        name2 = name2.replace(/[^a-zA-Z0-9_\-]/g, '_').substring(0, 24);

        return name1 + '_vs_' + name2 + '_mcs.' + ext;
    };

    // =========================================================================
    // IUPAC Name Lookup via NCI Chemical Identifier Resolver
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /** Stored molecule name from last lookup */
    MolEditor.prototype.moleculeName = null;

    // -------------------------------------------------------------------------
    // IUPAC / common-name lookup
    //
    // BIME v1.0.0 forwarded structures to an external name resolver, exfiltrating
    // every drawn SMILES. v1.0.1 removes that channel
    // entirely for privacy and aligns BIME with a "zero external network calls"
    // posture by default.
    //
    // Public methods are kept so existing callers do not crash; they now resolve
    // with empty / no-op values and a clear message instead of issuing a network
    // request.
    // -------------------------------------------------------------------------

    var _NAME_LOOKUP_DISABLED_MSG =
        'IUPAC / common-name lookup is not available in this build.';

    /** @returns {Promise<string>} always rejects in the free tier. */
    MolEditor.prototype.getIUPACName = function() {
        return Promise.reject(new Error(_NAME_LOOKUP_DISABLED_MSG));
    };

    /** @returns {Promise<string[]>} always resolves with an empty list. */
    MolEditor.prototype.getCommonNames = function() {
        return Promise.resolve([]);
    };

    /** Toolbar handler \u2014 informs the user the feature is not available. */
    MolEditor.prototype._lookupIUPACName = function() {
        this._showNameStatus(_NAME_LOOKUP_DISABLED_MSG, '#6b7280');
    };

    /**
     * Display a molecule name in the status bar with a close button.
     */
    MolEditor.prototype._showNameStatus = function(msg, color) {
        var self = this;
        var bar = this._statusBar;
        bar.innerHTML = '';
        var span = document.createElement('span');
        span.style.cssText = 'font-size:11px;font-weight:600;color:' + (color || '#059669') + ';overflow:hidden;text-overflow:ellipsis;white-space:nowrap;flex:1';
        span.title = msg;
        span.textContent = msg;
        bar.appendChild(span);

        var copyBtn = document.createElement('button');
        copyBtn.style.cssText = 'padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:' + BRAND_COLOR + ';cursor:pointer;font-size:10px;font-weight:600;margin-left:0.5rem;white-space:nowrap';
        copyBtn.textContent = 'Copy';
        copyBtn.title = 'Copy name to clipboard';
        copyBtn.addEventListener('click', function() {
            if (navigator.clipboard) {
                navigator.clipboard.writeText(msg).then(function() {
                    copyBtn.textContent = 'Copied!';
                    setTimeout(function() { copyBtn.textContent = 'Copy'; }, 1500);
                });
            }
        });
        bar.appendChild(copyBtn);

        var closeBtn = document.createElement('button');
        closeBtn.style.cssText = 'border:none;background:none;color:var(--color-text-muted);cursor:pointer;font-size:13px;margin-left:0.3rem';
        closeBtn.title = 'Close';
        closeBtn.textContent = '\u00d7';
        closeBtn.addEventListener('click', function() {
            self._resetStatusBar();
        });
        bar.appendChild(closeBtn);
    };

    // =========================================================================
    // SVG Export
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Get the SVG string of the current molecular drawing.
     * @returns {string} SVG markup
     */
    MolEditor.prototype.exportSVG = function() {
        return this.getMolecularAreaGraphicsString();
    };

    /**
     * Trigger a browser download of the molecule as an SVG file.
     * @param {string} [filename='molecule.svg'] download filename
     */
    MolEditor.prototype.downloadSVG = function(filename) {
        filename = filename || 'molecule.svg';
        var svgStr = this.exportSVG();
        if (!svgStr) {
            this.showInfo('No molecule to export');
            return;
        }
        var blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
        var url = URL.createObjectURL(blob);
        var a = document.createElement('a');
        a.href = url;
        a.download = filename;
        a.style.display = 'none';
        document.body.appendChild(a);
        a.click();
        setTimeout(function() {
            document.body.removeChild(a);
            URL.revokeObjectURL(url);
        }, 100);
        this.showInfo('Downloaded ' + filename);
    };

    // =========================================================================
    // PNG Export
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Trigger a browser download of the molecule as a PNG file.
     * @param {string} [filename='molecule.png'] download filename
     * @param {number} [scale=2] resolution multiplier (1, 2, or 4)
     */
    MolEditor.prototype.downloadPNG = function(filename, scale) {
        filename = filename || 'molecule.png';
        scale = scale || 2;
        if (scale < 1) scale = 1;
        if (scale > 4) scale = 4;

        var svgStr = this.exportSVG();
        if (!svgStr) {
            this.showInfo('No molecule to export');
            return;
        }

        var self = this;

        // Parse SVG to get dimensions
        var parser = new DOMParser();
        var svgDoc = parser.parseFromString(svgStr, 'image/svg+xml');
        var svgEl = svgDoc.documentElement;
        var w = parseFloat(svgEl.getAttribute('width')) || this.renderer.width || 500;
        var h = parseFloat(svgEl.getAttribute('height')) || this.renderer.height || 400;

        var canvas = document.createElement('canvas');
        canvas.width = w * scale;
        canvas.height = h * scale;
        var ctx = canvas.getContext('2d');

        // White background
        ctx.fillStyle = '#ffffff';
        ctx.fillRect(0, 0, canvas.width, canvas.height);

        // Render SVG to canvas via Image
        var img = new Image();
        var svgBlob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
        var svgUrl = URL.createObjectURL(svgBlob);

        img.onload = function() {
            ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
            URL.revokeObjectURL(svgUrl);

            // Export as PNG
            canvas.toBlob(function(blob) {
                if (!blob) {
                    self.showInfo('PNG export failed');
                    return;
                }
                var pngUrl = URL.createObjectURL(blob);
                var a = document.createElement('a');
                a.href = pngUrl;
                a.download = filename;
                a.style.display = 'none';
                document.body.appendChild(a);
                a.click();
                setTimeout(function() {
                    document.body.removeChild(a);
                    URL.revokeObjectURL(pngUrl);
                }, 100);
                self.showInfo('Downloaded ' + filename + ' (' + scale + 'x)');
            }, 'image/png');
        };

        img.onerror = function() {
            URL.revokeObjectURL(svgUrl);
            self.showInfo('PNG export failed — SVG rendering error');
        };

        img.src = svgUrl;
    };

    // =========================================================================
    // ImageExport integration
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Get default export options based on current editor state.
     */
    MolEditor.prototype._exportOptions = function() {
        var r = this.renderer;
        return {
            width: r.width || 500,
            height: r.height || 400,
            title: this.moleculeName || '',
            showHydrogens: r.showHydrogens,
            // The image shows what the canvas shows: ring style, map numbers
            // and the atom-mapping overlays that are switched on.
            showAromaticCircles: r.aromaticStyle !== 'kekule',
            showMapNumbers: r.showMapNumbers !== false,
            componentPairs: r.showComponentPairs !== false ? (r.componentPairs || []) : [],
            colorAtoms: r.colorAtoms !== false,
            showMappedAtoms: !!r.showMappedAtoms,
            bondChanges: r.liveBondChanges ? r.liveBondChanges() : (r.bondChanges || []),
            style: r.styleOverrides || undefined,
            showBondChanges: !!r.showBondChanges,
            showReactionCenter: !!r.showReactionCenter,
            // The export stamp's footer names BIME; the older corner text is only
            // drawn when the stamp is not loaded.
            watermark: !(typeof ExportStamp !== 'undefined' && ExportStamp.stampSvg),
            // PNG images carry the same mark as SVG exports: ImageExport.toPNG
            // stamps the SVG with this before rasterising it.
            transformSvg: (typeof ExportStamp !== 'undefined' && ExportStamp.stampSvg) ?
                function(svg) { return ExportStamp.stampSvg(svg); } : null
        };
    };

    MolEditor.prototype._imageSvg = function(print) {
        var opts = this._exportOptions();
        var display = this._displayMoleculeForExport();
        var svg = print ? ImageExport.toPrintSVG(display, opts) : ImageExport.toSVG(display, opts);
        return opts.transformSvg ? opts.transformSvg(svg) : svg;
    };

    /** Download the drawing with the same overlays as Save. */
    MolEditor.prototype._exportSVGWithImageExport = function() {
        if (typeof ImageExport === 'undefined') {
            this.downloadSVG('molecule.svg');
            return;
        }
        if (this.molecule.isEmpty()) {
            this.showInfo('No molecule to export');
            return;
        }
        var svg = this._imageSvg(false);
        var name = this._exportFilename('svg');
        ImageExport.downloadSVG(svg, name);
        this.showInfo('Downloaded ' + name);
    };

    /**
     * Export PNG using ImageExport for high-resolution output.
     */
    MolEditor.prototype._exportPNGWithImageExport = function() {
        var self = this;
        if (typeof ImageExport === 'undefined') {
            self.downloadPNG('molecule.png', 2);
            return;
        }
        if (self.molecule.isEmpty()) {
            self.showInfo('No molecule to export');
            return;
        }
        var opts = self._exportOptions();
        opts.scale = 2;
        var name = self._exportFilename('png');
        self.showInfo('Exporting PNG...');
        ImageExport.toPNG(self._displayMoleculeForExport(), opts).then(function(blob) {
            ImageExport.downloadPNG(blob, name);
            self.showInfo('Downloaded ' + name + ' (2x)');
        }).catch(function(err) {
            self.showInfo('PNG export failed: ' + err.message);
        });
    };

    /**
     * Export print-ready SVG using ImageExport.
     */
    MolEditor.prototype._exportPrintSVG = function() {
        if (typeof ImageExport === 'undefined') {
            this.showInfo('ImageExport not loaded');
            return;
        }
        if (this.molecule.isEmpty()) {
            this.showInfo('No molecule to export');
            return;
        }
        var svg = this._imageSvg(true);
        var name = this._exportFilename('print.svg');
        ImageExport.downloadSVG(svg, name);
        this.showInfo('Downloaded ' + name + ' (print quality)');
    };

    /**
     * Copy molecule as PNG to clipboard using ImageExport.
     */
    MolEditor.prototype._copyToClipboard = function() {
        var self = this;
        if (typeof ImageExport === 'undefined') {
            self.showInfo('ImageExport not loaded');
            return;
        }
        if (self.molecule.isEmpty()) {
            self.showInfo('No molecule to copy');
            return;
        }
        self.showInfo('Copying...');
        ImageExport.copyToClipboard(self.molecule, self._exportOptions(), self._statusBar)
            .then(function() {
                self.showInfo('Copied to clipboard!');
            })
            .catch(function(err) {
                self.showInfo('Copy failed: ' + err.message);
            });
    };

    /**
     * Generate a filename based on molecule name or SMILES.
     */
    MolEditor.prototype._exportFilename = function(ext) {
        var base = this.getMolName() || this.moleculeName || '';
        if (!base) {
            var smi = this.smiles();
            if (smi && smi.length <= 30) {
                base = smi.replace(/[^a-zA-Z0-9]/g, '_');
            } else {
                base = 'molecule';
            }
        }
        base = base.replace(/[^a-zA-Z0-9_\-]/g, '_').substring(0, 48);
        return base + '.' + ext;
    };

    // =========================================================================
    // File tools: Open and Save
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    //
    // Open reads a local file through the same size / type checks and reader
    // as drag-and-drop. Save writes with the existing writers and image
    // export; every text file gets the provenance stamp (ExportStamp
    // .stampText) and every SVG the image stamp (ExportStamp.stampSvg), as the
    // command-line and workbench exports do. A format that cannot hold what
    // is drawn is refused with the reason, never written approximately.
    // =========================================================================

    /** Read a File (from the picker or a drop) into the canvas. */
    MolEditor.prototype._loadMolecularFile = function(file) {
        var self = this;
        return readMolecularTextFile(file, function(text) {
            try {
                self.readGenericMolecularInput(text);
            } catch (err) {
                self.showInfo(err.message);
                return;
            }
            self.showInfo('Loaded: ' + file.name);
        }, function(err) {
            self.showInfo(err && err.message ? err.message : 'Could not read file');
        });
    };

    MolEditor.prototype._openFilePicker = function() {
        if (this._options && this._options.depict) return;
        var self = this;
        var input = document.createElement('input');
        input.type = 'file';
        input.accept = '.mol,.sdf,.rxn,.smi,.smiles,.txt';
        input.setAttribute('aria-hidden', 'true');
        input.style.display = 'none';
        input.addEventListener('change', function() {
            var file = input.files && input.files[0];
            if (file) self._loadMolecularFile(file);
            if (input.parentNode) input.parentNode.removeChild(input);
        });
        this._container.appendChild(input);
        input.click();
    };

    /**
     * The Save formats, in menu order. `available` says whether the current
     * drawing can be written in that format; when it cannot, `reason` says
     * why (shown in the menu and on click).
     */
    MolEditor.prototype.saveFormats = function() {
        var mol = this.molecule;
        var hasMc = !!(mol.multicentreBonds && mol.multicentreBonds().length);
        var hasDefs = !!(mol.hasRgroupDefinitions && mol.hasRgroupDefinitions());
        var list = [
            { id: 'mol2000', label: 'MOL V2000', ext: 'mol' },
            { id: 'mol3000', label: 'MOL V3000', ext: 'mol' }
        ];
        if (hasDefs) list.push({ id: 'rgfile', label: 'RGfile V2000', ext: 'mol' });
        if (mol.reactionArrow) list.push({ id: 'rxn', label: 'RXN reaction', ext: 'rxn' });
        list.push({ id: 'smiles', label: 'SMILES', ext: 'smi' },
                  { id: 'svg', label: 'SVG image', ext: 'svg' },
                  { id: 'png', label: 'PNG image', ext: 'png' });
        list.forEach(function(f) {
            f.available = true;
            f.reason = '';
            if (f.id === 'mol2000' && hasMc) {
                f.available = false;
                f.reason = 'MOL V2000 has no field for a position-variation bond; use MOL V3000';
            }
            if (hasDefs && (f.id === 'mol2000' || f.id === 'rxn' || f.id === 'smiles')) {
                f.available = false;
                f.reason = (f.id === 'smiles' ? 'SMILES' : f.id === 'rxn' ? 'A reaction file' : 'MOL V2000') +
                    ' cannot hold R-group definitions; use MOL V3000 or RGfile';
            }
            if (f.id === 'rgfile' && hasMc) {
                f.available = false;
                f.reason = 'An RGfile (V2000) cannot hold a position-variation bond; use MOL V3000';
            }
        });
        return list;
    };

    /**
     * Build a text file for format 'mol2000' | 'mol3000' | 'rxn' | 'smiles' |
     * 'svg'. Returns { text, filename, mime }. Throws an Error whose message
     * explains why when the drawing cannot be written in that format.
     */
    MolEditor.prototype.buildSaveFile = function(format) {
        var mol = this.molecule;
        if (!mol || mol.isEmpty()) throw new Error('Nothing to save: the canvas is empty');
        var fmt = null;
        var formats = this.saveFormats();
        for (var i = 0; i < formats.length; i++) if (formats[i].id === format) fmt = formats[i];
        if (!fmt) {
            if (format === 'rxn') throw new Error('RXN needs a reaction arrow in the drawing');
            throw new Error('Unknown save format ' + format);
        }
        if (!fmt.available) throw new Error(fmt.reason);
        var text, mime = 'chemical/x-mdl-molfile', stampAs = 'mol';
        if (format === 'mol2000' || format === 'mol3000') {
            if (typeof MolfileWriter === 'undefined') throw new Error('The MOL writer is not loaded');
            text = MolfileWriter.write(mol, format === 'mol3000');
        } else if (format === 'rgfile') {
            if (typeof MolfileWriter === 'undefined') throw new Error('The MOL writer is not loaded');
            text = MolfileWriter.writeRGfile(mol);
        } else if (format === 'rxn') {
            if (typeof MolfileWriter === 'undefined') throw new Error('The RXN writer is not loaded');
            text = this.rxnFile(false);
            mime = 'chemical/x-mdl-rxnfile';
            stampAs = 'rxn';
        } else if (format === 'smiles') {
            if (typeof SmilesWriter === 'undefined') throw new Error('The SMILES writer is not loaded');
            text = SmilesWriter.write(mol);
            if (mol.name) text += ' ' + String(mol.name).replace(/[\r\n]+/g, ' ');
            mime = 'chemical/x-daylight-smiles';
            stampAs = 'smiles';
        } else if (format === 'svg') {
            if (typeof ImageExport === 'undefined') throw new Error('Image export is not loaded');
            text = this._imageSvg(false);
            return { text: text, filename: this._saveFilename('svg'), mime: 'image/svg+xml;charset=utf-8' };
        } else {
            throw new Error('Format ' + format + ' is not a text file');
        }
        if (!text) throw new Error('Could not write ' + fmt.label);
        if (typeof ExportStamp !== 'undefined' && ExportStamp.stampText) {
            try { text = ExportStamp.stampText(stampAs, text); } catch (e) { /* unstamped, as the workbench export */ }
        }
        return { text: text, filename: this._saveFilename(fmt.ext), mime: mime };
    };

    /** Save the drawing in one format: build it, then download it. */
    MolEditor.prototype.saveAs = function(format) {
        var self = this;
        if (format === 'png') {
            if (this.molecule.isEmpty()) { this.showInfo('Nothing to save: the canvas is empty'); return false; }
            if (typeof ImageExport === 'undefined') { this.showInfo('Image export is not loaded'); return false; }
            var opts = this._exportOptions();
            opts.scale = 2;
            var pngName = this._saveFilename('png');
            this.showInfo('Exporting PNG...');
            ImageExport.toPNG(this._displayMoleculeForExport(), opts).then(function(blob) {
                ImageExport.downloadPNG(blob, pngName);
                self.showInfo('Saved ' + pngName);
            }).catch(function(err) {
                self.showInfo('PNG export failed: ' + (err && err.message ? err.message : err));
            });
            return true;
        }
        var file;
        try {
            file = this.buildSaveFile(format);
        } catch (err) {
            this.showInfo(err && err.message ? err.message : String(err));
            return false;
        }
        this._downloadText(file.text, file.filename, file.mime);
        this.showInfo('Saved ' + file.filename);
        return true;
    };

    MolEditor.prototype._downloadText = function(text, filename, mime) {
        var blob = new Blob([text], { type: mime || 'text/plain;charset=utf-8' });
        var url = URL.createObjectURL(blob);
        var a = document.createElement('a');
        a.href = url;
        a.download = filename;
        a.style.display = 'none';
        document.body.appendChild(a);
        a.click();
        setTimeout(function() {
            if (a.parentNode) a.parentNode.removeChild(a);
            URL.revokeObjectURL(url);
        }, 100);
    };

    /** File name: the drawing's name when it has one, else the export name. */
    MolEditor.prototype._saveFilename = function(ext) {
        var name = (this.molecule && this.molecule.name) ? this.molecule.name : '';
        // Without a name, a plain word: a file named after its mangled SMILES reads as noise.
        if (!name) return (this.molecule && this.molecule.reactionArrow ? 'reaction' : 'molecule') + '.' + ext;
        return name.replace(/[^a-zA-Z0-9_\-]/g, '_').substring(0, 48) + '.' + ext;
    };

    /**
     * The molecule handed to image export. Image export draws atom symbols
     * as they are, so a copy is drawn instead when the drawing has R-groups
     * (labelled R1, R2, ...), attachment points (a bond to an AP1 / AP2
     * label), position-variation bonds (a bond into the ring with no '*'
     * label) or notes (each a free text label where it was placed). An
     * ordinary drawing is passed through unchanged. The copy is a picture
     * only; files are always written from the molecule itself.
     */
    MolEditor.prototype._displayMoleculeForExport = function() {
        var mol = this.molecule;
        var special = mol.atoms.some(function(a) { return a.symbol === 'R#' || a.attachPoint || a.rgroupMember; }) ||
            (mol.multicentreBonds && mol.multicentreBonds().length > 0) ||
            (mol.notes && mol.notes.length > 0);
        if (!special) return mol;
        var copy = mol.clone({ preserveIds: true });
        // Notes: image export centres a label on its point, the canvas
        // starts the note text there, so shift by half the text width.
        var scale = (this.renderer && this.renderer.scale) || 1;
        (mol.notes || []).forEach(function(n) {
            if (!n.text) return;
            copy.addAtom(n.text, n.x + (n.text.length * 12 * 0.55) / 2 / scale, n.y - 4 / scale);
        });
        copy.notes = [];
        // R-group members: an "Rn =" label to the left of each member.
        if (copy.hasRgroupDefinitions()) {
            var defs = copy.rgroupDefinitions();
            Object.keys(defs).forEach(function(n) {
                defs[n].forEach(function(ids) {
                    var minX = Infinity, sumY = 0;
                    ids.forEach(function(id) { var at = copy.getAtom(id); if (at.x < minX) minX = at.x; sumY += at.y; });
                    copy.addAtom('R' + n + ' =', minX - Molecule.BOND_LENGTH * 1.2, sumY / ids.length);
                });
            });
            copy.atoms.forEach(function(at) { at.rgroupMember = 0; });
        }
        copy.syncMulticentreStars();
        var stars = {};
        copy.multicentreBonds().forEach(function(b) {
            var st = copy.multicentreStar(b);
            if (st) stars[st.id] = true;
        });
        var atoms = copy.atoms.slice();
        for (var i = 0; i < atoms.length; i++) {
            var a = atoms[i];
            if (a.symbol === 'R#') a.symbol = Molecule.displaySymbol(a);
            if (stars[a.id]) { a.symbol = 'C'; a.hydrogens = 0; }
            if (a.attachPoint) {
                var which = a.attachPoint === 3 ? [1, 2] : [a.attachPoint];
                var angles = copy.freeAngles(a.id, which.length);
                for (var k = 0; k < which.length; k++) {
                    var ap = copy.addAtom('AP' + which[k],
                        a.x + Math.cos(angles[k]) * Molecule.BOND_LENGTH * 0.8,
                        a.y + Math.sin(angles[k]) * Molecule.BOND_LENGTH * 0.8);
                    copy.addBond(a.id, ap.id, Molecule.BOND_SINGLE);
                }
                a.attachPoint = 0;
            }
        }
        return copy;
    };

    MolEditor.prototype._showSaveMenu = function() {
        var self = this;
        this._injectPopupStyles();
        var old = this._container.querySelector('#bime-save-menu');
        if (old) { old.remove(); return; }
        if (this.molecule.isEmpty()) { this.showInfo('Nothing to save: the canvas is empty'); return; }

        var popup = document.createElement('div');
        popup.id = 'bime-save-menu';
        popup.className = 'bime-popup';
        popup.setAttribute('role', 'menu');
        popup.setAttribute('aria-label', 'Save as');
        popup.style.minWidth = '220px';
        var title = document.createElement('div');
        title.className = 'bime-popup-title';
        title.textContent = 'Save as';
        popup.appendChild(title);

        var close = function() {
            if (popup.parentNode) popup.parentNode.removeChild(popup);
            document.removeEventListener('mousedown', outside);
            document.removeEventListener('keydown', esc);
        };
        var outside = function(e) { if (!popup.contains(e.target)) close(); };
        var esc = function(e) { if (e.key === 'Escape') close(); };

        this.saveFormats().forEach(function(f) {
            var item = document.createElement('button');
            item.type = 'button';
            item.className = 'bime-save-item';
            item.setAttribute('role', 'menuitem');
            item.setAttribute('data-format', f.id);
            item.textContent = f.label + ' (.' + f.ext + ')';
            item.style.cssText = 'display:block;width:100%;text-align:left;padding:5px 8px;border:1px solid transparent;border-radius:4px;background:none;cursor:pointer;font-family:inherit;font-size:12px;color:var(--color-text,#334155);';
            if (!f.available) {
                item.setAttribute('aria-disabled', 'true');
                item.style.opacity = '0.5';
                item.title = f.reason;
                var why = document.createElement('div');
                why.style.cssText = 'font-size:10px;color:var(--color-text-muted,#64748b);white-space:normal;';
                why.textContent = f.reason;
                item.appendChild(why);
            }
            item.addEventListener('click', function(e) {
                e.stopPropagation();
                if (!f.available) { self.showInfo(f.reason); return; }
                close();
                self.saveAs(f.id);
            });
            popup.appendChild(item);
        });

        this._container.appendChild(popup);
        var btn = this._toolbarButtons && this._toolbarButtons.save;
        var rect = btn && btn.getBoundingClientRect ? btn.getBoundingClientRect() : this._container.getBoundingClientRect();
        positionPopupWithinViewport(popup, rect);
        setTimeout(function() {
            document.addEventListener('mousedown', outside);
            document.addEventListener('keydown', esc);
        }, 0);
        var first = popup.querySelector('.bime-save-item');
        if (first && first.focus) first.focus();
    };

    // =========================================================================
    // Charge, notes
    // =========================================================================

    /**
     * Raise (+1) or lower (-1) the formal charge of the given atoms, as one
     * undo step. R-group atoms and position-variation centres are skipped.
     * Shared by the Charge tools and the + / - keys.
     */
    MolEditor.prototype.adjustCharge = function(atoms, delta) {
        var targets = (atoms || []).filter(function(a) {
            return a && a.symbol !== 'R#' && a.symbol !== '*';
        });
        if (!targets.length) { this.showInfo('Charge applies to real atoms'); return 0; }
        var step = delta > 0 ? 1 : -1;
        // The CTfile charge range is -15..+15.
        targets = targets.filter(function(a) { return Math.abs((a.charge || 0) + step) <= 15; });
        if (!targets.length) { this.showInfo('Charge is already at the limit (\u00b115)'); return 0; }
        this.saveHistory();
        for (var i = 0; i < targets.length; i++) targets[i].charge = (targets[i].charge || 0) + step;
        var changedCount = targets.length;
        this.changed();
        var one = targets[0];
        var c = one.charge || 0;
        this.showInfo(changedCount === 1
            ? one.symbol + ' charge ' + (c > 0 ? '+' + c : (c < 0 ? '\u2212' + (-c) : '0'))
            : 'Charge ' + (step > 0 ? 'raised' : 'lowered') + ' on ' + changedCount + ' atoms');
        return changedCount;
    };

    /** + / - key: the selected atoms, else the hovered atom, else arm the tool. */
    MolEditor.prototype._applyChargeShortcut = function(delta) {
        var mol = this.molecule;
        var targets = mol.atoms.filter(function(a) { return a.selected; });
        if (!targets.length && this._hoverAtomId != null) {
            var hov = mol.getAtom(this._hoverAtomId);
            if (hov) targets.push(hov);
        }
        if (targets.length) return this.adjustCharge(targets, delta);
        this._setTool(delta > 0 ? 'chargeplus' : 'chargeminus');
        this.showInfo('Charge ' + (delta > 0 ? '+' : '\u2212') + ' tool: click an atom');
        return 0;
    };

    /** Notes and the title are not structure: refresh without the edit rules. */
    MolEditor.prototype.annotationsChanged = function() {
        this.render();
        this._updateCanvasDescription();
        this._fireCallback('AfterStructureModified');
    };

    /**
     * Edit a note's text in the status bar, or (note null) add a new note at
     * pos. An empty text removes the note.
     */
    MolEditor.prototype.editNote = function(note, pos) {
        var self = this;
        var bar = this._statusBar;
        if (!bar) return;
        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<span style="font-size:9px;font-weight:700;letter-spacing:0.04em;text-transform:uppercase;color:var(--color-text-muted,#94a3b8);white-space:nowrap">Note</span>' +
            '<input id="bime-note-input" type="text" maxlength="' + Molecule.MAX_NOTE_LENGTH + '" placeholder="Note text..." aria-label="Note text" ' +
            'value="' + escapeHTML(note ? note.text : '') + '" ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:12px;background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-note-ok" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer">Set</button>' +
            (note ? '<button id="bime-note-del" style="padding:2px 8px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:#dc2626;font-size:11px;font-weight:600;cursor:pointer">Remove</button>' : '') +
            '<button id="bime-note-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px" title="Close">&times;</button>' +
            '</div>';
        var input = bar.querySelector('#bime-note-input');
        function finish() { self._resetStatusBar(); self._updateNameStatus(); }
        function commit(text) {
            text = String(text || '').trim();
            if (note) {
                if (text === note.text) { finish(); return; }
                self.saveHistory();
                if (text) note.text = text.replace(/[\r\n]+/g, ' ').substring(0, Molecule.MAX_NOTE_LENGTH);
                else self.molecule.removeNote(note.id);
            } else if (text && pos) {
                self.saveHistory();
                if (!self.molecule.addNote(pos.x, pos.y, text)) { finish(); self.showInfo('Too many notes'); return; }
            }
            finish();
            self.annotationsChanged();
        }
        bar.querySelector('#bime-note-ok').addEventListener('click', function() { commit(input.value); });
        var del = bar.querySelector('#bime-note-del');
        if (del) del.addEventListener('click', function() { commit(''); });
        bar.querySelector('#bime-note-close').addEventListener('click', finish);
        input.addEventListener('keydown', function(e) {
            if (e.key === 'Enter') commit(input.value);
            if (e.key === 'Escape') finish();
        });
        if (input.focus) input.focus();
        return input;
    };

    // =========================================================================
    // Molecule Name Editing, Auto-naming & API
    // Copyright (c) 2026 BioInception PVT LTD. Apache License 2.0.
    // =========================================================================

    /**
     * Get the current molecule name.
     * @returns {string}
     */
    MolEditor.prototype.getMolName = function() {
        return this.molecule.name || '';
    };

    /**
     * Set the molecule name and re-render.
     * @param {string} name
     */
    MolEditor.prototype.setMolName = function(name) {
        this.molecule.name = name || '';
        this._updateNameStatus();
        this.render();
    };

    /**
     * Try to auto-name the molecule: first from common-molecules DB, then NCI Cactus.
     * @returns {Promise<string>} resolves with the name found (or empty string)
     */
    MolEditor.prototype.autoName = function() {
        var self = this;
        var smi = this.smiles();
        if (!smi) return Promise.resolve('');

        // 1. Try local common-molecules database
        var localName = this._lookupCommonName(smi);
        if (localName) {
            this.molecule.name = localName;
            this._updateNameStatus();
            this.render();
            return Promise.resolve(localName);
        }

        // 2. External name lookup is disabled in BIME v1.0.1 for privacy.
        return this._cactusNameLookup(smi).then(function(name) {
            if (name) {
                self.molecule.name = name;
                self._updateNameStatus();
                self.render();
            }
            return name || '';
        });
    };

    // =========================================================================
    // v1.5.0: unified library search.
    //
    // Single dispatch over the 1181-molecule COMMON_MOLECULES library for all
    // four search modes:
    //
    //   exact         — canonical SMILES equality (case-sensitive after
    //                   round-trip through SmilesWriter.write()).
    //   substructure  — query is a SMARTS subgraph of each library entry
    //                   using SmartsMatch.matchSmarts.
    //   mcs           — Maximum Common Substructure size between query and
    //                   each library entry (maximal-clique via SMSDMCS).
    //                   Score = mcsSize / max(|query|, |entry|).
    //   similarity    — Tanimoto over 1024-bit path fingerprints (existing
    //                   _doSimilaritySearch behaviour, lifted into the API).
    //
    // The library is parsed and indexed on the first call; subsequent calls
    // reuse the cache. Each library entry caches its Molecule, SMSDGraph,
    // canonical SMILES, and fingerprint.
    //
    // Returns a Promise that resolves to an array of hit objects sorted by
    // score descending, capped at options.topN (default 10):
    //
    //   [{ name, smiles, score, mode, mcsSize?, matchCount? }, ...]
    //
    // Promise-based so a future async backend (Web Worker, remote service)
    // can swap in without breaking callers.
    // =========================================================================

    var LIBRARY_CACHE = null; // populated on first searchLibrary call

    function _ringSetForMol(mol, maxSize) {
        var set = {};
        if (!mol || !mol.findRings) return set;
        var rings = [];
        try { rings = mol.findRings(maxSize || 8) || []; } catch (e) { return set; }
        for (var ri = 0; ri < rings.length; ri++) {
            var atoms = rings[ri].atoms || rings[ri];
            for (var rj = 0; rj < atoms.length; rj++) set[atoms[rj]] = true;
        }
        return set;
    }

    function _filterMatchesRingOnly(queryMol, targetMol, matches) {
        if (!matches || !matches.length) return [];
        var qRingSet = _ringSetForMol(queryMol, 8);
        var tRingSet = _ringSetForMol(targetMol, 8);
        var qAtomIds = queryMol.atoms.map(function(a) { return a.id; });
        var keep = [];
        for (var mi = 0; mi < matches.length; mi++) {
            var mp = matches[mi];
            var ok = true;
            for (var qi = 0; qi < qAtomIds.length; qi++) {
                var qid = qAtomIds[qi];
                var tid = mp[qid] !== undefined ? mp[qid] : mp[qi];
                if (tid === undefined) continue;
                if (!!qRingSet[qid] !== !!tRingSet[tid]) { ok = false; break; }
            }
            if (ok) keep.push(mp);
        }
        return keep;
    }

    function _attachLibraryIndexes(cache) {
        var exact = {};
        for (var i = 0; i < cache.length; i++) {
            var entry = cache[i];
            if (!entry || !entry.canonical) continue;
            if (!exact[entry.canonical]) exact[entry.canonical] = [];
            exact[entry.canonical].push(entry);
        }
        cache.exactIndex = exact;
        return cache;
    }

    function _deferSearchStep(fn) {
        if (typeof requestIdleCallback === 'function') {
            requestIdleCallback(function() { fn(); }, { timeout: 80 });
        } else if (typeof setTimeout === 'function') {
            setTimeout(fn, 0);
        } else {
            fn();
        }
    }

    function _sortSearchHits(modeKey, hits) {
        if (modeKey === 'substructure') {
            hits.sort(function(a, b) {
                if (b.matchCount !== a.matchCount) { return b.matchCount - a.matchCount; }
                if (a.smiles.length !== b.smiles.length) { return a.smiles.length - b.smiles.length; }
                return (a.name || '').localeCompare(b.name || '');
            });
        } else if (modeKey !== 'exact') {
            hits.sort(function(a, b) { return b.score - a.score; });
        }
        return hits;
    }

    function _capSearchWorkingSet(modeKey, hits, topN) {
        var keep = Math.max(topN * 4, 32);
        if (hits.length <= keep) return;
        _sortSearchHits(modeKey, hits);
        hits.length = Math.max(topN * 2, 16);
    }

    function _buildLibraryCache() {
        if (LIBRARY_CACHE) return LIBRARY_CACHE;
        if (typeof COMMON_MOLECULES === 'undefined' || !COMMON_MOLECULES ||
            COMMON_MOLECULES.length === 0) {
            return [];
        }
        if (typeof SmilesParser === 'undefined' || typeof SmilesWriter === 'undefined') {
            return [];
        }
        var cache = [];
        var SG = (typeof SMSDGraph !== 'undefined') ? (SMSDGraph.SMSDGraph || SMSDGraph) : null;
        var Batch = (typeof SMSDBatch !== 'undefined') ? SMSDBatch : null;
        for (var i = 0; i < COMMON_MOLECULES.length; i++) {
            var entry = COMMON_MOLECULES[i];
            try {
                var m = new Molecule();
                SmilesParser.parse(entry.smiles, m);
                var canon = '';
                try { canon = SmilesWriter.write(m); } catch (cw) { canon = entry.smiles; }
                var graph = null, fp = null;
                if (SG) {
                    try { graph = new SG(m); } catch (ge) { graph = null; }
                }
                if (graph && Batch && Batch.generateFingerprint) {
                    try { fp = Batch.generateFingerprint(graph); } catch (fe) { fp = null; }
                }
                cache.push({
                    name: entry.name,
                    smiles: entry.smiles,
                    category: entry.category || 'basic',
                    molecule: m,
                    graph: graph,
                    canonical: canon,
                    fingerprint: fp,
                    ringSet: null,
                    heavyAtoms: m.atoms.length
                });
            } catch (e) { /* skip invalid entry */ }
        }
        LIBRARY_CACHE = _attachLibraryIndexes(cache);
        return LIBRARY_CACHE;
    }

    /**
     * Reset the library cache. Useful for tests that mutate COMMON_MOLECULES
     * between runs.
     */
    MolEditor.resetLibraryCache = function() { LIBRARY_CACHE = null; };

    var USER_LIBRARY_LIMIT = 100;

    /**
     * Build a one-off cache for a user-supplied list of [{name, smiles}] entries.
     * Returns the same shape as _buildLibraryCache() so the search loops below
     * don't need a separate code path. Entries with parse errors are silently
     * dropped. The list is capped at USER_LIBRARY_LIMIT (100) to keep MCS
     * search responsive even on the slowest browsers.
     */
    function _buildUserLibraryCache(targets) {
        var out = [];
        if (!Array.isArray(targets) || targets.length === 0) { return out; }
        if (typeof SmilesParser === 'undefined' || typeof SmilesWriter === 'undefined') {
            return out;
        }
        var SG = (typeof SMSDGraph !== 'undefined') ? (SMSDGraph.SMSDGraph || SMSDGraph) : null;
        var Batch = (typeof SMSDBatch !== 'undefined') ? SMSDBatch : null;
        var n = Math.min(targets.length, USER_LIBRARY_LIMIT);
        for (var i = 0; i < n; i++) {
            var entry = targets[i];
            if (!entry || !entry.smiles) { continue; }
            try {
                var m = new Molecule();
                SmilesParser.parse(entry.smiles, m);
                var canon = '';
                try { canon = SmilesWriter.write(m); } catch (cw) { canon = entry.smiles; }
                var graph = null, fp = null;
                if (SG) { try { graph = new SG(m); } catch (ge) { graph = null; } }
                if (graph && Batch && Batch.generateFingerprint) {
                    try { fp = Batch.generateFingerprint(graph); } catch (fe) { fp = null; }
                }
                out.push({
                    name: entry.name || ('entry-' + (i + 1)),
                    smiles: entry.smiles,
                    category: entry.category || 'user',
                    molecule: m,
                    graph: graph,
                    canonical: canon,
                    fingerprint: fp,
                    ringSet: null,
                    heavyAtoms: m.atoms.length
                });
            } catch (e) { /* skip invalid entry */ }
        }
        return _attachLibraryIndexes(out);
    }

    /**
     * Maximum number of molecules a user-supplied library may contain.
     * Excess entries beyond this index are silently dropped at parse time.
     * Exposed so the workbench UI can warn users at upload time.
     */
    MolEditor.USER_LIBRARY_LIMIT = USER_LIBRARY_LIMIT;
    MolEditor.MAX_IMPORT_BYTES = MAX_IMPORT_BYTES;
    MolEditor.stripProvenanceStamp = stripProvenanceStamp;
    MolEditor.validateImportFile = validateMolecularImportFile;
    MolEditor.readMolecularTextFile = readMolecularTextFile;

    /**
     * Search the COMMON_MOLECULES library (or a user-supplied target set)
     * against a query SMILES (or the current canvas if `query` is omitted).
     *
     * @param {string|null} query   SMILES string; null/undefined = use canvas
     * @param {string} mode         'exact' | 'substructure' | 'mcs' | 'similarity'
     * @param {Object} [options]
     *        options.topN          max hits to return (default 10)
     *        options.threshold     similarity / mcs minimum score (default 0.3)
     *        options.timeoutMs     hard cap (default 10000) — only honoured
     *                              by MCS mode (the slow one)
     *        options.targets       (v1.5.0+) user-supplied list of
     *                              [{name, smiles}, ...] to search instead of
     *                              the built-in COMMON_MOLECULES library.
     *                              Capped at MolEditor.USER_LIBRARY_LIMIT (100)
     *                              entries; excess silently dropped to keep
     *                              MCS search responsive.
     * @returns {Promise<Array>}    [{name, smiles, score, mode, ...}, ...]
     */
    MolEditor.prototype.searchLibrary = function(query, mode, options) {
        var self = this;
        options = options || {};
        var topN = options.topN || 10;
        var threshold = (options.threshold !== undefined) ? options.threshold : 0.3;
        var timeoutMs = options.timeoutMs || 10000;
        var modeKey = (mode || 'similarity').toLowerCase();
        if (modeKey !== 'exact' && modeKey !== 'substructure' &&
            modeKey !== 'mcs' && modeKey !== 'similarity') {
            return Promise.reject(new Error('searchLibrary: unknown mode ' + modeKey));
        }

        // Resolve the query SMILES.
        var qSmi = (typeof query === 'string' && query.length > 0) ? query : this.smiles();
        if (!qSmi) { return Promise.reject(new Error('searchLibrary: no query SMILES')); }

        // Pick the target set. options.targets > built-in COMMON_MOLECULES.
        var library;
        if (Array.isArray(options.targets)) {
            library = _buildUserLibraryCache(options.targets);
            if (!library || library.length === 0) {
                return Promise.reject(new Error('searchLibrary: user-supplied targets empty or unparsable'));
            }
        } else {
            library = _buildLibraryCache();
            if (!library || library.length === 0) {
                return Promise.reject(new Error('searchLibrary: COMMON_MOLECULES library not loaded'));
            }
        }

        // Parse the query into a Molecule + graph + canonical + fingerprint.
        var queryMol = new Molecule();
        try { SmilesParser.parse(qSmi, queryMol); }
        catch (pe) { return Promise.reject(new Error('searchLibrary: bad query SMILES: ' + (pe.message || pe))); }
        var SG = (typeof SMSDGraph !== 'undefined') ? (SMSDGraph.SMSDGraph || SMSDGraph) : null;
        var qGraph = SG ? (function() { try { return new SG(queryMol); } catch (e) { return null; } })() : null;
        var qCanon = '';
        try { qCanon = SmilesWriter.write(queryMol); } catch (cw) { qCanon = qSmi; }
        var Batch = (typeof SMSDBatch !== 'undefined') ? SMSDBatch : null;
        var qFp = (qGraph && Batch && Batch.generateFingerprint)
            ? (function() { try { return Batch.generateFingerprint(qGraph); } catch (e) { return null; } })()
            : null;

        var hits = [];
        var t0 = Date.now();
        var yieldEvery = Math.max(0, options.yieldEvery || 0);
        var canYield = yieldEvery > 0 && typeof Promise !== 'undefined';
        function reportProgress(done) {
            if (typeof options.onProgress === 'function') {
                try { options.onProgress(done, library.length); } catch (e) {}
            }
        }
        function finishHits() {
            _sortSearchHits(modeKey, hits);
            return hits.slice(0, topN);
        }

        if (modeKey === 'exact') {
            if (library.exactIndex && library.exactIndex[qCanon]) {
                var exactHits = library.exactIndex[qCanon].map(function(le) {
                    return { name: le.name, smiles: le.smiles, score: 1.0, mode: 'exact' };
                });
                return Promise.resolve(exactHits.slice(0, topN));
            }
            if (canYield) {
                return new Promise(function(resolve) {
                    var i = 0;
                    function step() {
                        var end = Math.min(library.length, i + yieldEvery);
                        for (; i < end; i++) {
                            var le = library[i];
                            if (le.canonical && le.canonical === qCanon) {
                                hits.push({ name: le.name, smiles: le.smiles, score: 1.0, mode: 'exact' });
                            }
                        }
                        reportProgress(i);
                        if (i < library.length) _deferSearchStep(step);
                        else resolve(finishHits());
                    }
                    step();
                });
            }
            for (var i = 0; i < library.length; i++) {
                var le = library[i];
                if (le.canonical && le.canonical === qCanon) {
                    hits.push({ name: le.name, smiles: le.smiles, score: 1.0, mode: 'exact' });
                }
            }
        } else if (modeKey === 'substructure') {
            // Subgraph isomorphism: is the query (treated as SMARTS) a
            // substructure of each library entry? Treat the canonical SMILES
            // as the SMARTS pattern (works for non-aromatic queries; aromatic
            // queries gain the standard SMARTS aromatic-perception semantics).
            if (typeof SmartsMatch === 'undefined' || !SmartsMatch.matchSmarts) {
                return Promise.reject(new Error('searchLibrary: SmartsMatch module not loaded'));
            }
            var smartsQuery = qCanon || qSmi;
            // v1.8.5: optional ringMatchesRingOnly post-filter. When set,
            // a query atom that's in a ring must map to a target atom
            // also in a ring (and vice versa). This avoids false positives
            // like benzene-as-query matching open-chain hexatriene.
            // Implemented as a post-filter on subgraph-isomorphism matches because
            // SmartsMatch's matchSmarts() doesn't natively expose the
            // option — but it does return atom-index mappings, which is
            // all we need to apply the constraint.
            var rrOnly = !!options.ringMatchesRingOnly;
            if (canYield) {
                return new Promise(function(resolve) {
                    var j = 0;
                    function step() {
                        var end = Math.min(library.length, j + yieldEvery);
                        for (; j < end; j++) {
                            var lj = library[j];
                            try {
                                var matches = SmartsMatch.matchSmarts(lj.molecule, smartsQuery);
                                if (rrOnly && matches && matches.length > 0) {
                                    matches = _filterMatchesRingOnly(queryMol, lj.molecule, matches);
                                }
                                if (matches && matches.length > 0) {
                                    hits.push({
                                        name: lj.name,
                                        smiles: lj.smiles,
                                        score: matches.length / Math.max(lj.heavyAtoms, 1),
                                        mode: 'substructure',
                                        matchCount: matches.length
                                    });
                                    _capSearchWorkingSet(modeKey, hits, topN);
                                }
                            } catch (e) { /* skip target on parse error */ }
                        }
                        reportProgress(j);
                        if (j < library.length) _deferSearchStep(step);
                        else resolve(finishHits());
                    }
                    step();
                });
            }
            for (var j = 0; j < library.length; j++) {
                var lj = library[j];
                try {
                    var matches = SmartsMatch.matchSmarts(lj.molecule, smartsQuery);
                    if (rrOnly && matches && matches.length > 0) {
                        matches = _filterMatchesRingOnly(queryMol, lj.molecule, matches);
                    }
                    if (matches && matches.length > 0) {
                        hits.push({
                            name: lj.name,
                            smiles: lj.smiles,
                            score: matches.length / Math.max(lj.heavyAtoms, 1),
                            mode: 'substructure',
                            matchCount: matches.length
                        });
                        _capSearchWorkingSet(modeKey, hits, topN);
                    }
                } catch (e) { /* skip target on parse error */ }
            }
            // Substructure: sort by (matchCount desc, smiles.length asc, name asc).
            // The trailing name comparison gives a strict total order so two
            // hits that tie on matchCount AND smiles.length stay in a
            // reproducible order independent of source iteration order.
            hits.sort(function(a, b) {
                if (b.matchCount !== a.matchCount) { return b.matchCount - a.matchCount; }
                if (a.smiles.length !== b.smiles.length) { return a.smiles.length - b.smiles.length; }
                return (a.name || '').localeCompare(b.name || '');
            });
        } else if (modeKey === 'mcs') {
            if (typeof SMSDMCS === 'undefined' || !SMSDMCS.findMCS || !qGraph) {
                return Promise.reject(new Error('searchLibrary: SMSDMCS module not loaded'));
            }
            // v1.8.5: ringMatchesRingOnly is already supported by SMSDMCS
            // (see editor/SMSDMCS.js:287). Just thread the option through.
            var mcsCfg = { timeoutMs: 1000 };
            if (options.ringMatchesRingOnly) mcsCfg.ringMatchesRingOnly = true;
            if (canYield) {
                return new Promise(function(resolve) {
                    var k = 0;
                    function step() {
                        var end = Math.min(library.length, k + yieldEvery);
                        for (; k < end; k++) {
                            if ((Date.now() - t0) > timeoutMs) { k = library.length; break; }
                            var lk = library[k];
                            if (!lk.graph) { continue; }
                            try {
                                var mcs = SMSDMCS.findMCS(qGraph, lk.graph, undefined, mcsCfg);
                                var size = (mcs && mcs.size) ? mcs.size : 0;
                                var denom = Math.max(qGraph.n || 1, lk.heavyAtoms || 1);
                                var score = size / denom;
                                if (score >= threshold) {
                                    hits.push({
                                        name: lk.name,
                                        smiles: lk.smiles,
                                        score: score,
                                        mode: 'mcs',
                                        mcsSize: size
                                    });
                                    _capSearchWorkingSet(modeKey, hits, topN);
                                }
                            } catch (e) { /* skip on MCS error */ }
                        }
                        reportProgress(k);
                        if (k < library.length) _deferSearchStep(step);
                        else resolve(finishHits());
                    }
                    step();
                });
            }
            for (var k = 0; k < library.length; k++) {
                if ((Date.now() - t0) > timeoutMs) { break; }
                var lk = library[k];
                if (!lk.graph) { continue; }
                try {
                    var mcs = SMSDMCS.findMCS(qGraph, lk.graph, undefined, mcsCfg);
                    var size = (mcs && mcs.size) ? mcs.size : 0;
                    var denom = Math.max(qGraph.n || 1, lk.heavyAtoms || 1);
                    var score = size / denom;
                    if (score >= threshold) {
                        hits.push({
                            name: lk.name,
                            smiles: lk.smiles,
                            score: score,
                            mode: 'mcs',
                            mcsSize: size
                        });
                        _capSearchWorkingSet(modeKey, hits, topN);
                    }
                } catch (e) { /* skip on MCS error */ }
            }
            hits.sort(function(a, b) { return b.score - a.score; });
        } else { // similarity
            if (!qFp) {
                return Promise.reject(new Error('searchLibrary: fingerprint not available'));
            }
            if (canYield) {
                return new Promise(function(resolve) {
                    var l = 0;
                    function step() {
                        var end = Math.min(library.length, l + yieldEvery);
                        for (; l < end; l++) {
                            var ll = library[l];
                            if (!ll.fingerprint) { continue; }
                            try {
                                var tani = Batch.tanimotoFingerprint(qFp, ll.fingerprint);
                                if (tani >= threshold) {
                                    hits.push({
                                        name: ll.name,
                                        smiles: ll.smiles,
                                        score: tani,
                                        mode: 'similarity'
                                    });
                                    _capSearchWorkingSet(modeKey, hits, topN);
                                }
                            } catch (e) { /* skip */ }
                        }
                        reportProgress(l);
                        if (l < library.length) _deferSearchStep(step);
                        else resolve(finishHits());
                    }
                    step();
                });
            }
            for (var l = 0; l < library.length; l++) {
                var ll = library[l];
                if (!ll.fingerprint) { continue; }
                try {
                    var tani = Batch.tanimotoFingerprint(qFp, ll.fingerprint);
                    if (tani >= threshold) {
                        hits.push({
                            name: ll.name,
                            smiles: ll.smiles,
                            score: tani,
                            mode: 'similarity'
                        });
                        _capSearchWorkingSet(modeKey, hits, topN);
                    }
                } catch (e) { /* skip */ }
            }
            hits.sort(function(a, b) { return b.score - a.score; });
        }

        // Cap at topN; resolve.
        return Promise.resolve(finishHits());
    };

    /**
     * v1.5.0: highlight the part of the currently-loaded molecule that
     * matched a search hit. Called by the workbench after readGenericMolecularInput
     * loads a hit's SMILES so the user sees which atoms made it match.
     *
     * @param {string} mode   'substructure' | 'mcs' | 'exact' | 'similarity'
     * @param {string} querySmiles  the original search query
     * @returns {number}      count of atoms highlighted (0 = no highlight applied)
     *
     * Behaviour by mode:
     *   substructure  — runs SmartsMatch.highlightMatches with the query as the
     *                    SMARTS pattern; sets atom.highlighted on every atom in
     *                    the first match. Returns the matched-atom count.
     *   mcs           — runs SMSDMCS.findMCS between the query and the loaded
     *                    molecule, then highlights MCS atoms via bgColor (uses
     *                    the existing _applyMCSHighlights pipeline).
     *   exact         — sets atom.highlighted on every atom (whole-molecule
     *                    match — every atom contributed).
     *   similarity    — no-op (similarity is a whole-molecule property; per-
     *                    atom contributions to a Tanimoto score aren't
     *                    well-defined for a path fingerprint and would
     *                    mislead more than help).
     */
    MolEditor.prototype.highlightSearchMatch = function(mode, querySmiles, options) {
        if (!this.molecule || !this.molecule.atoms) { return 0; }
        options = options || {};
        var modeKey = (mode || '').toLowerCase();
        // v1.5.2 finesse: timestamp the new highlight pass so the Renderer
        // can fire a one-shot reveal animation only on freshly matched
        // atoms/bonds (not on every re-render). The `searchMatchKind` flag
        // lets the renderer paint a richer ring/halo without changing
        // existing bgColor semantics.
        var nowTs = (typeof Date !== 'undefined' && Date.now) ? Date.now() : 0;
        // Reset prior highlights first.
        for (var i = 0; i < this.molecule.atoms.length; i++) {
            var a = this.molecule.atoms[i];
            a.highlighted = false;
            a.bgColor = null;
            a.searchMatchKind = null;
            a.searchMatchTs = 0;
        }
        for (var b = 0; b < this.molecule.bonds.length; b++) {
            this.molecule.bonds[b].highlighted = false;
            this.molecule.bonds[b].bgColor = null;
            this.molecule.bonds[b].searchMatchKind = null;
            this.molecule.bonds[b].searchMatchTs = 0;
        }
        var n = 0;
        if (modeKey === 'similarity') {
            // No per-atom highlight semantics for path-fingerprint Tanimoto;
            // ranking by score on the search panel is the right signal.
            this.render();
            return 0;
        }
        if (modeKey === 'exact') {
            for (var k = 0; k < this.molecule.atoms.length; k++) {
                var aEx = this.molecule.atoms[k];
                aEx.highlighted = true;
                aEx.searchMatchKind = 'exact';
                aEx.searchMatchTs = nowTs;
                n++;
            }
            // Also flag every bond so the bond ring/glow lights up.
            for (var bEx = 0; bEx < this.molecule.bonds.length; bEx++) {
                this.molecule.bonds[bEx].searchMatchKind = 'exact';
                this.molecule.bonds[bEx].searchMatchTs = nowTs;
                this.molecule.bonds[bEx].highlighted = true;
            }
            this.render();
            return n;
        }
        if (modeKey === 'substructure') {
            if (typeof SmartsMatch === 'undefined' || !SmartsMatch.matchSmarts) {
                this.render();
                return 0;
            }
            try {
                var queryMolForRings = null;
                var matches = SmartsMatch.matchSmarts(this.molecule, querySmiles);
                if (options.ringMatchesRingOnly && matches && matches.length > 0) {
                    queryMolForRings = new Molecule();
                    SmilesParser.parse(querySmiles, queryMolForRings);
                    matches = _filterMatchesRingOnly(queryMolForRings, this.molecule, matches);
                }
                if (matches && matches.length > 0) {
                    var first = matches[0];
                    for (var qId in first) {
                        if (!first.hasOwnProperty(qId)) { continue; }
                        var atomId = first[qId];
                        var atom = this.molecule.getAtom(atomId);
                        if (atom) {
                            atom.highlighted = true;
                            atom.bgColor = '#99f6e4';
                            atom.searchMatchKind = 'substructure';
                            atom.searchMatchTs = nowTs;
                            n++;
                        }
                    }
                    // Highlight bonds between matched atoms too.
                    var matchedSet = {};
                    for (var qId2 in first) {
                        if (first.hasOwnProperty(qId2)) { matchedSet[first[qId2]] = true; }
                    }
                    for (var bi = 0; bi < this.molecule.bonds.length; bi++) {
                        var bond = this.molecule.bonds[bi];
                        if (matchedSet[bond.atom1] && matchedSet[bond.atom2]) {
                            bond.bgColor = '#99f6e4';
                            bond.highlighted = true;
                            bond.searchMatchKind = 'substructure';
                            bond.searchMatchTs = nowTs;
                        }
                    }
                }
            } catch (e) { /* leave highlights cleared on error */ }
            this.render();
            return n;
        }
        if (modeKey === 'mcs') {
            if (typeof SMSDMCS === 'undefined' || !SMSDMCS.findMCS ||
                typeof SMSDGraph === 'undefined') {
                this.render();
                return 0;
            }
            try {
                var queryMol = new Molecule();
                SmilesParser.parse(querySmiles, queryMol);
                var SG = SMSDGraph.SMSDGraph || SMSDGraph;
                var gQ = new SG(queryMol);
                var gT = new SG(this.molecule);
                var mcsCfg = { timeoutMs: 2000 };
                if (options.ringMatchesRingOnly) mcsCfg.ringMatchesRingOnly = true;
                var mcs = SMSDMCS.findMCS(gQ, gT, undefined, mcsCfg);
                var rawMapping = (mcs && mcs.mapping) ? mcs.mapping : {};
                var atomIdMapping = (typeof SMSDMCS.translateToAtomIds === 'function')
                    ? SMSDMCS.translateToAtomIds(rawMapping, gQ, gT)
                    : rawMapping;
                var matchedSetMcs = {};
                var mapCounter = 1;
                for (var qk in atomIdMapping) {
                    if (!atomIdMapping.hasOwnProperty(qk)) { continue; }
                    var tId = +atomIdMapping[qk];
                    var tAtom = this.molecule.getAtom(tId);
                    if (tAtom) {
                        tAtom.bgColor = '#99f6e4';
                        tAtom.mcsMapNumber = mapCounter++;
                        tAtom.highlighted = true;
                        tAtom.searchMatchKind = 'mcs';
                        tAtom.searchMatchTs = nowTs;
                        matchedSetMcs[tId] = true;
                        n++;
                    }
                }
                for (var bj = 0; bj < this.molecule.bonds.length; bj++) {
                    var bnd = this.molecule.bonds[bj];
                    if (matchedSetMcs[bnd.atom1] && matchedSetMcs[bnd.atom2]) {
                        bnd.bgColor = '#99f6e4';
                        bnd.highlighted = true;
                        bnd.searchMatchKind = 'mcs';
                        bnd.searchMatchTs = nowTs;
                    }
                }
            } catch (e) { /* leave highlights cleared on error */ }
            this.render();
            return n;
        }
        this.render();
        return 0;
    };

    /**
     * Look up a SMILES in the COMMON_MOLECULES database (if loaded).
     * Compares canonical SMILES for an exact match.
     * @param {string} inputSmiles
     * @returns {string|null} molecule name or null
     */
    MolEditor.prototype._lookupCommonName = function(inputSmiles) {
        if (typeof COMMON_MOLECULES === 'undefined' || !COMMON_MOLECULES) return null;
        if (!inputSmiles || inputSmiles.indexOf('>') !== -1 ||
            typeof SmilesWriter === 'undefined' || typeof SmilesParser === 'undefined') return null;

        function key(smiles) {
            try {
                var mol = SmilesParser.parse(smiles, null, { skipLayout: true });
                if (mol && mol.atoms.length && !mol.parseErrors.length) return SmilesWriter.write(mol);
            } catch (e) { /* Ignore unreadable library entries. */ }
            return null;
        }

        var query = key(inputSmiles);
        if (!query) return null;
        if (!MolEditor._cmIndex) {
            var names = Object.create(null);
            for (var k = 0; k < COMMON_MOLECULES.length; k++) {
                var entry = COMMON_MOLECULES[k];
                var canon = key(entry.smiles);
                if (!canon) continue;
                // Different names for the same key are ambiguous, not a guess.
                names[canon] = canon in names && names[canon] !== entry.name ? null : entry.name;
            }
            MolEditor._cmIndex = names;
        }
        return MolEditor._cmIndex[query] || null;
    };

    /**
     * No-op stub. Was previously a fire-and-forget call to NCI Cactus that
     * exfiltrated drawn SMILES on every load. Kept as a public-API-compatible
     * stub; equivalent functionality may be provided by a future component.
     */
    MolEditor.prototype._asyncCactusName = function() { /* disabled in v1.0.1 */ };

    /**
     * No-op stub (was: NCI Cactus IUPAC lookup). Always resolves with ''.
     * Public callers from older BIME embeds keep
     * working without errors.
     * @returns {Promise<string>}
     */
    MolEditor.prototype._cactusNameLookup = function(/* smi */) {
        return Promise.resolve('');
    };

    /**
     * Toggle molecule name visibility (click) or look up name if none set.
     * Called from the "Name" toolbar button action.
     */
    MolEditor.prototype._toggleOrEditMolName = function() {
        if (this.molecule.name) {
            // Toggle visibility
            this.renderer.showMolName = !this.renderer.showMolName;
            this.render();
            this.showInfo(this.renderer.showMolName ? 'Name shown: ' + this.molecule.name : 'Name hidden');
        } else {
            // No name set yet — do IUPAC lookup (legacy behaviour)
            this._lookupIUPACName();
        }
    };

    /**
     * Update the status bar to show the molecule name (if set).
     */
    MolEditor.prototype._updateNameStatus = function() {
        if (this.molecule.name) {
            this.showInfo(this.molecule.name);
        } else {
            this.showInfo('');
        }
    };

    /**
     * Open an inline text input in the status bar for editing the molecule name.
     */
    MolEditor.prototype._editMolNameInline = function() {
        var self = this;
        var bar = this._statusBar;

        bar.innerHTML = '<div style="display:flex;align-items:center;gap:0.4rem;flex:1">' +
            '<span style="font-size:9px;font-weight:700;letter-spacing:0.04em;text-transform:uppercase;color:var(--color-text-muted,#94a3b8);white-space:nowrap">Name</span>' +
            '<input id="bime-name-input" type="text" placeholder="Enter molecule name..." ' +
            'value="' + escapeHTML(this.molecule.name || '') + '" ' +
            'style="flex:1;padding:2px 6px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;font-size:12px;font-weight:600;background:var(--color-bg,white);color:var(--color-text,#333)">' +
            '<button id="bime-name-ok" style="padding:2px 8px;border:1px solid ' + BRAND_COLOR + ';border-radius:4px;background:' + BRAND_COLOR + ';color:white;font-size:11px;font-weight:600;cursor:pointer">Set</button>' +
            '<button id="bime-name-auto" style="padding:2px 8px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:none;color:' + BRAND_COLOR + ';font-size:11px;font-weight:600;cursor:pointer" title="Auto-lookup name">Auto</button>' +
            '<button id="bime-name-close" style="padding:2px 6px;border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:13px" title="Close">&times;</button>' +
            '</div>';

        var input = bar.querySelector('#bime-name-input');
        var okBtn = bar.querySelector('#bime-name-ok');
        var autoBtn = bar.querySelector('#bime-name-auto');
        var closeBtn = bar.querySelector('#bime-name-close');

        function doSet() {
            var typed = input.value.trim().replace(/[\r\n]+/g, ' ');
            if (typed !== (self.molecule.name || '')) self.saveHistory();
            self.molecule.name = typed;
            // A typed name belongs to the drawing: later edits keep it.
            self.molecule.nameLocked = !!typed;
            self.renderer.showMolName = !!typed;
            self.render();
            self._updateCanvasDescription();
            self._fireCallback('AfterStructureModified');
            doClose();
        }

        function doClose() {
            self._resetStatusBar();
            self._updateNameStatus();
        }

        function doAuto() {
            input.value = 'Looking up...';
            self.autoName().then(function(name) {
                input.value = name || '(not found)';
            });
        }

        okBtn.addEventListener('click', doSet);
        autoBtn.addEventListener('click', doAuto);
        closeBtn.addEventListener('click', doClose);
        input.addEventListener('keydown', function(e) {
            if (e.key === 'Enter') doSet();
            if (e.key === 'Escape') doClose();
        });
        input.focus();
        input.select();
    };

    // Stub methods (log warning on first call)
    var _stubs = ['setAtomBackgroundColors', 'resetAtomColors', 'setBondBackgroundColors', 'resetBondColors',
        'setAtomToHighLight', 'setBondToHighLight', 'setTemplate', 'setSubstituent', 'addClickHandler',
        'setMenuXShortcuts', 'setMolecularAreaScale', 'setAtomMolecularAreaFontSize',
        'setMolecularAreaLineWidth', 'setAntialias', 'setCopyToClipboardFormat',
        'setMarkerMenuBackGroundColorPalette', 'setAction', 'setAtomAdditionalData',
        'getAtomAdditionalData', 'setBondAdditionalData', 'getBondAdditionalData',
        'nonisomericSmiles', 'getCreationIndex', 'getParentContainer',
        'setUserInterfaceBackgroundColor', 'setVisible', 'isVisible'];

    _stubs.forEach(function(name) {
        if (!MolEditor.prototype[name]) {
            MolEditor.prototype[name] = function() {
                // Silent stub
                return null;
            };
        }
    });

    // =========================================================================
    // v1.4.3: Customize panel — let the user show/hide groups + buttons,
    // reorder them by drag-and-drop (or up/down arrows as fallback), and
    // pick which atom-bar elements appear. Preferences persist to
    // localStorage via ToolbarPrefs.save() and re-apply on every editor
    // build.
    // =========================================================================

    // =========================================================================
    // v2.4.4 — discoverable keyboard-shortcut cheat-sheet.
    //
    // A web survey of mainstream chemistry editors found that hiding hotkeys
    // frustrates users; the antidote is a single, always-reachable reference.
    // Pressing `?` (or the "Shortcuts" toolbar button) opens an accessible
    // modal listing every shortcut. The dialog mirrors the Customize panel's
    // a11y contract (role=dialog / aria-modal / aria-labelledby, focus moved
    // in, Tab trapped, Esc and backdrop-click close, focus restored) — itself
    // the v2.3.4 lens-dialog pattern. The shortcuts AUGMENT clicking; nothing
    // here removes a button.
    // =========================================================================

    /**
     * The shortcut catalogue, grouped for display. Data-driven so the overlay
     * renderer stays trivial and the set is easy to audit/test. `keys` is an
     * array of key-cap strings rendered as <kbd>; `desc` is the action.
     */
    MolEditor.prototype._shortcutGroups = function() {
        return [
            { title: 'Bonds', rows: [
                { keys: ['1'], desc: 'Single-bond tool' },
                { keys: ['2'], desc: 'Double-bond tool' },
                { keys: ['3'], desc: 'Triple-bond tool' }
            ] },
            { title: 'Atoms', rows: [
                { keys: ['C'], desc: 'Carbon' },
                { keys: ['N'], desc: 'Nitrogen' },
                { keys: ['O'], desc: 'Oxygen' },
                { keys: ['S'], desc: 'Sulfur' },
                { keys: ['P'], desc: 'Phosphorus' },
                { keys: ['F'], desc: 'Fluorine' },
                { keys: ['I'], desc: 'Iodine' },
                { keys: ['H'], desc: 'Hydrogen' },
                { keys: ['B'], desc: 'Boron' },
                { keys: ['Shift', 'C'], desc: 'Chlorine' },
                { keys: ['Shift', 'B'], desc: 'Bromine' }
            ], note: 'With an atom hovered or selected, the letter changes that atom; otherwise it arms the atom tool.' },
            { title: 'Charge', rows: [
                { keys: ['+'], desc: 'Raise the charge of the hovered or selected atom' },
                { keys: ['-'], desc: 'Lower the charge of the hovered or selected atom' }
            ], note: 'With no atom hovered or selected, the key arms the Charge tool.' },
            { title: 'Edit', rows: [
                { keys: ['Esc'], desc: 'Return to the Select tool' },
                { keys: ['Del'], desc: 'Delete the selection or the atom/bond under the cursor' },
                { keys: ['Backspace'], desc: 'Delete (same as Del)' },
                { keys: ['Ctrl', 'Z'], desc: 'Undo' },
                { keys: ['Ctrl', 'Shift', 'Z'], desc: 'Redo' },
                { keys: ['Ctrl', 'Y'], desc: 'Redo (alternative)' },
                { keys: ['Ctrl', 'A'], desc: 'Select all' }
            ], note: 'Use Cmd in place of Ctrl on macOS.' },
            { title: 'Help', rows: [
                { keys: ['?'], desc: 'Open this keyboard-shortcuts list' }
            ] }
        ];
    };

    /**
     * Open the cheat-sheet. Idempotent (a second `?` while open is a no-op).
     */
    MolEditor.prototype._showShortcutHelp = function() {
        if (this._shortcutOverlay) { return; }
        var self = this;
        var previousFocus = (typeof document !== 'undefined') ? document.activeElement : null;

        var overlay = document.createElement('div');
        overlay.className = 'bime-shortcuts-overlay';
        overlay.setAttribute('role', 'dialog');
        overlay.setAttribute('aria-modal', 'true');
        overlay.style.cssText = 'position:fixed;inset:0;background:rgba(0,0,0,0.45);z-index:9999;display:flex;align-items:center;justify-content:center;padding:1rem;';

        var card = document.createElement('div');
        card.className = 'bime-shortcuts-card';
        card.tabIndex = -1;
        card.style.cssText = 'background:var(--color-bg,white);border:1px solid var(--color-border,#e2e8f0);border-radius:8px;box-shadow:0 12px 36px rgba(0,0,0,0.20);max-width:560px;width:100%;max-height:85vh;display:flex;flex-direction:column;overflow:hidden;';

        // Header with title + close button.
        var head = document.createElement('div');
        head.style.cssText = 'padding:12px 16px;border-bottom:1px solid var(--color-border,#e2e8f0);display:flex;align-items:center;justify-content:space-between;background:var(--color-surface,#f8fafc);';
        var title = document.createElement('h3');
        title.id = 'bime-shortcuts-title';
        title.style.cssText = 'margin:0;font-size:14px;font-weight:600;color:var(--color-text,#334155);';
        title.textContent = 'Keyboard shortcuts';
        overlay.setAttribute('aria-labelledby', title.id);
        var closeBtn = document.createElement('button');
        closeBtn.type = 'button';
        closeBtn.className = 'bime-shortcuts-close';
        closeBtn.setAttribute('aria-label', 'Close keyboard shortcuts');
        closeBtn.textContent = '×';
        closeBtn.style.cssText = 'border:none;background:none;color:var(--color-text-muted,#64748b);cursor:pointer;font-size:18px;line-height:1;padding:0 4px;';
        head.appendChild(title);
        head.appendChild(closeBtn);
        card.appendChild(head);

        // Scrollable body — one section per group, each a definition-style list.
        var body = document.createElement('div');
        body.style.cssText = 'padding:12px 16px;overflow-y:auto;flex:1;font-size:12px;color:var(--color-text,#334155);';
        var groups = self._shortcutGroups();
        groups.forEach(function(group) {
            var h = document.createElement('div');
            h.style.cssText = 'font-size:11px;font-weight:700;color:var(--color-text-muted,#94a3b8);text-transform:uppercase;letter-spacing:0.04em;margin:10px 0 4px;';
            h.textContent = group.title;
            body.appendChild(h);
            group.rows.forEach(function(row) {
                var line = document.createElement('div');
                line.style.cssText = 'display:flex;align-items:baseline;gap:8px;padding:3px 0;';
                var keysWrap = document.createElement('span');
                keysWrap.style.cssText = 'flex:0 0 130px;display:flex;flex-wrap:wrap;gap:3px;';
                row.keys.forEach(function(k, idx) {
                    if (idx > 0) {
                        var plus = document.createElement('span');
                        plus.textContent = '+';
                        plus.style.cssText = 'color:var(--color-text-muted,#94a3b8);';
                        keysWrap.appendChild(plus);
                    }
                    var kbd = document.createElement('kbd');
                    kbd.textContent = k;
                    kbd.style.cssText = 'display:inline-block;min-width:18px;text-align:center;padding:1px 6px;border:1px solid var(--color-border,#cbd5e1);border-bottom-width:2px;border-radius:4px;background:var(--color-surface,#f8fafc);font-family:inherit;font-size:11px;color:var(--color-text,#334155);';
                    keysWrap.appendChild(kbd);
                });
                var desc = document.createElement('span');
                desc.style.cssText = 'flex:1;color:var(--color-text,#334155);';
                desc.textContent = row.desc;
                line.appendChild(keysWrap);
                line.appendChild(desc);
                body.appendChild(line);
            });
            if (group.note) {
                var note = document.createElement('div');
                note.style.cssText = 'font-size:11px;color:var(--color-text-muted,#94a3b8);margin:2px 0 2px;font-style:italic;';
                note.textContent = group.note;
                body.appendChild(note);
            }
        });
        card.appendChild(body);

        // Footer: a small reminder that the shortcuts add to, never replace,
        // pointing-and-clicking (the toolbar buttons stay available).
        var foot = document.createElement('div');
        foot.style.cssText = 'padding:8px 16px;border-top:1px solid var(--color-border,#e2e8f0);background:var(--color-surface,#f8fafc);font-size:11px;color:var(--color-text-muted,#94a3b8);';
        foot.textContent = 'Every shortcut has a matching toolbar button — the keys are a faster path, not the only one.';
        card.appendChild(foot);

        overlay.appendChild(card);
        document.body.appendChild(overlay);
        this._shortcutOverlay = overlay;

        var close = function() { self._closeShortcutHelp(previousFocus); };
        closeBtn.addEventListener('click', close);
        overlay.addEventListener('click', function(e) {
            if (e.target === overlay) { close(); }
        });
        // Esc closes; Tab is trapped inside the card (WCAG 2.4.3 / 4.1.2).
        self._shortcutKeyHandler = function(e) {
            if (e.key === 'Escape' || e.keyCode === 27) { e.preventDefault(); close(); return; }
            if (e.key !== 'Tab' && e.keyCode !== 9) return;
            var focusables = Array.prototype.slice.call(card.querySelectorAll(
                'button,input,select,textarea,a[href],[tabindex]:not([tabindex="-1"])'
            )).filter(function(el) {
                return !el.disabled && el.offsetParent !== null;
            });
            if (focusables.length === 0) { e.preventDefault(); card.focus(); return; }
            var first = focusables[0];
            var last = focusables[focusables.length - 1];
            if (e.shiftKey && document.activeElement === first) {
                e.preventDefault();
                last.focus();
            } else if (!e.shiftKey && document.activeElement === last) {
                e.preventDefault();
                first.focus();
            }
        };
        document.addEventListener('keydown', self._shortcutKeyHandler, true);
        setTimeout(function() {
            var f = card.querySelector('button,input,select,textarea,[tabindex]:not([tabindex="-1"])');
            (f || card).focus();
        }, 0);
    };

    /**
     * Tear down the cheat-sheet overlay and restore focus to the element that
     * was focused before it opened.
     */
    MolEditor.prototype._closeShortcutHelp = function(previousFocus) {
        if (this._shortcutOverlay && this._shortcutOverlay.parentNode) {
            this._shortcutOverlay.parentNode.removeChild(this._shortcutOverlay);
        }
        this._shortcutOverlay = null;
        if (this._shortcutKeyHandler) {
            document.removeEventListener('keydown', this._shortcutKeyHandler, true);
            this._shortcutKeyHandler = null;
        }
        if (previousFocus && typeof previousFocus.focus === 'function') {
            try { previousFocus.focus(); } catch (fe) {}
        }
    };

    /**
     * Open the Customize panel as a modal overlay. The panel is rebuilt
     * from scratch on each open so it always reflects the latest prefs.
     */
    MolEditor.prototype._openCustomizePanel = function() {
        if (this._customizeOverlay) { return; }
        var self = this;
        var hasPrefs = (typeof ToolbarPrefs !== 'undefined');
        if (!hasPrefs) {
            this.showInfo('Customize: ToolbarPrefs module not loaded');
            return;
        }
        var current = ToolbarPrefs.load() || ToolbarPrefs.snapshot(TOOLBAR_GROUPS, ATOM_BAR);
        // Working copy that gets mutated as the user toggles things.
        var draft = JSON.parse(JSON.stringify(current));
        // Groups added since the preferences were saved are listed too (the
        // toolbar already shows them at the end), so they can be hidden or
        // moved like the rest.
        for (var cg = 0; cg < TOOLBAR_GROUPS.length; cg++) {
            var cgid = TOOLBAR_GROUPS[cg].id;
            if (draft.groupOrder.indexOf(cgid) < 0) draft.groupOrder.push(cgid);
            if (!draft.groups[cgid]) {
                draft.groups[cgid] = { hidden: false, items: TOOLBAR_GROUPS[cg].items.map(function(it) { return it.id; }), hiddenItems: [] };
            }
        }

        // Build overlay backdrop.
        var overlay = document.createElement('div');
        var previousFocus = document.activeElement;
        overlay.className = 'bime-customize-overlay';
        overlay.setAttribute('role', 'dialog');
        overlay.setAttribute('aria-modal', 'true');
        overlay.style.cssText = 'position:fixed;inset:0;background:rgba(0,0,0,0.45);z-index:9999;display:flex;align-items:center;justify-content:center;padding:1rem;';

        var card = document.createElement('div');
        card.className = 'bime-customize-card';
        card.tabIndex = -1;
        card.style.cssText = 'background:var(--color-bg,white);border:1px solid var(--color-border,#e2e8f0);border-radius:8px;box-shadow:0 12px 36px rgba(0,0,0,0.20);max-width:560px;width:100%;max-height:85vh;display:flex;flex-direction:column;overflow:hidden;';

        // Header
        var head = document.createElement('div');
        head.style.cssText = 'padding:12px 16px;border-bottom:1px solid var(--color-border,#e2e8f0);display:flex;align-items:center;justify-content:space-between;background:var(--color-surface,#f8fafc);';
        var title = document.createElement('h3');
        title.id = 'bime-customize-title';
        title.style.cssText = 'margin:0;font-size:14px;font-weight:600;color:var(--color-text,#334155);';
        title.textContent = 'Customize toolbar';
        overlay.setAttribute('aria-labelledby', title.id);
        var hint = document.createElement('span');
        hint.style.cssText = 'font-size:11px;color:var(--color-text-muted,#94a3b8);';
        hint.textContent = 'drag rows to reorder · click checkboxes to show/hide';
        head.appendChild(title);
        head.appendChild(hint);
        card.appendChild(head);

        // Scrollable body
        var body = document.createElement('div');
        body.style.cssText = 'padding:12px 16px;overflow-y:auto;flex:1;font-size:12px;color:var(--color-text,#334155);';
        card.appendChild(body);

        self._renderCustomizeBody(body, draft);

        // Footer with Save / Reset / Cancel buttons.
        var foot = document.createElement('div');
        foot.style.cssText = 'padding:10px 16px;border-top:1px solid var(--color-border,#e2e8f0);display:flex;gap:8px;justify-content:flex-end;background:var(--color-surface,#f8fafc);';
        function mkBtn(label, primary) {
            var b = document.createElement('button');
            b.type = 'button';
            b.textContent = label;
            b.style.cssText = 'padding:6px 14px;border-radius:5px;font-size:12px;font-weight:600;cursor:pointer;border:1px solid ' +
                (primary ? BRAND_COLOR : 'var(--color-border,#e2e8f0)') + ';background:' +
                (primary ? BRAND_COLOR : 'var(--color-bg,white)') + ';color:' +
                (primary ? 'white' : 'var(--color-text,#334155)') + ';';
            return b;
        }
        var resetBtn = mkBtn('Reset to defaults', false);
        var cancelBtn = mkBtn('Cancel', false);
        var saveBtn = mkBtn('Save', true);
        foot.appendChild(resetBtn);
        foot.appendChild(cancelBtn);
        foot.appendChild(saveBtn);
        card.appendChild(foot);

        overlay.appendChild(card);
        document.body.appendChild(overlay);
        this._customizeOverlay = overlay;

        // Wire buttons.
        var close = function() {
            if (self._customizeOverlay) {
                self._customizeOverlay.parentNode.removeChild(self._customizeOverlay);
                self._customizeOverlay = null;
            }
            if (self._customizeKeyHandler) {
                document.removeEventListener('keydown', self._customizeKeyHandler);
                self._customizeKeyHandler = null;
            }
            if (previousFocus && typeof previousFocus.focus === 'function') {
                try { previousFocus.focus(); } catch (fe) {}
            }
        };
        cancelBtn.addEventListener('click', close);
        overlay.addEventListener('click', function(e) {
            if (e.target === overlay) { close(); }
        });
        self._customizeKeyHandler = function(e) {
            if (e.key === 'Escape') { e.preventDefault(); close(); return; }
            if (e.key !== 'Tab') return;
            var focusables = Array.prototype.slice.call(card.querySelectorAll(
                'button,input,select,textarea,a[href],[tabindex]:not([tabindex="-1"])'
            )).filter(function(el) {
                return !el.disabled && el.offsetParent !== null;
            });
            if (focusables.length === 0) {
                e.preventDefault();
                card.focus();
                return;
            }
            var first = focusables[0];
            var last = focusables[focusables.length - 1];
            if (e.shiftKey && document.activeElement === first) {
                e.preventDefault();
                last.focus();
            } else if (!e.shiftKey && document.activeElement === last) {
                e.preventDefault();
                first.focus();
            }
        };
        document.addEventListener('keydown', self._customizeKeyHandler);
        setTimeout(function() {
            var first = card.querySelector('button,input,select,textarea,[tabindex]:not([tabindex="-1"])');
            (first || card).focus();
        }, 0);

        resetBtn.addEventListener('click', function() {
            ToolbarPrefs.reset();
            draft = ToolbarPrefs.snapshot(TOOLBAR_GROUPS, ATOM_BAR);
            self._renderCustomizeBody(body, draft);
            self.showInfo('Toolbar customization reset to defaults');
        });
        saveBtn.addEventListener('click', function() {
            var ok = ToolbarPrefs.save(draft);
            if (!ok) {
                self.showInfo('Customize: could not save preferences (storage unavailable)');
                return;
            }
            close();
            self._rebuildToolbar();
            self.showInfo('Toolbar customization saved');
        });
    };

    /**
     * Render the editable rows for groups + items + atom-bar into a scroll
     * body. Every interaction mutates `draft` in place; the caller commits
     * by calling ToolbarPrefs.save(draft).
     */
    MolEditor.prototype._renderCustomizeBody = function(body, draft) {
        var self = this;
        body.innerHTML = '';

        // -------------- Groups + items section --------------
        var hGroups = document.createElement('div');
        hGroups.style.cssText = 'font-size:11px;font-weight:700;color:var(--color-text-muted,#94a3b8);text-transform:uppercase;letter-spacing:0.04em;margin-bottom:6px;';
        hGroups.textContent = 'Groups & buttons';
        body.appendChild(hGroups);

        var groupsList = document.createElement('div');
        groupsList.style.cssText = 'display:flex;flex-direction:column;gap:4px;margin-bottom:14px;';
        body.appendChild(groupsList);

        function rebuildGroups() {
            groupsList.innerHTML = '';
            draft.groupOrder.forEach(function(gid, gIdx) {
                var canon = null;
                for (var i = 0; i < TOOLBAR_GROUPS.length; i++) {
                    if (TOOLBAR_GROUPS[i].id === gid) { canon = TOOLBAR_GROUPS[i]; break; }
                }
                if (!canon) { return; }
                var pg = draft.groups[gid] || { hidden: false, items: [] };
                var row = self._mkCustomizeGroupRow(canon, pg, draft, gIdx, rebuildGroups);
                groupsList.appendChild(row);
            });
        }
        rebuildGroups();

        // -------------- Atom bar section --------------
        var hAtoms = document.createElement('div');
        hAtoms.style.cssText = 'font-size:11px;font-weight:700;color:var(--color-text-muted,#94a3b8);text-transform:uppercase;letter-spacing:0.04em;margin-bottom:6px;';
        hAtoms.textContent = 'Atom bar';
        body.appendChild(hAtoms);

        var atomList = document.createElement('div');
        atomList.style.cssText = 'display:flex;flex-wrap:wrap;gap:6px;';
        body.appendChild(atomList);

        function rebuildAtoms() {
            atomList.innerHTML = '';
            ATOM_BAR.forEach(function(sym) {
                var on = draft.atomBar.indexOf(sym) >= 0;
                var pill = document.createElement('button');
                pill.type = 'button';
                pill.textContent = sym;
                pill.title = on ? 'Click to hide ' + sym : 'Click to show ' + sym;
                pill.setAttribute('aria-pressed', on ? 'true' : 'false');
                pill.style.cssText = 'padding:4px 10px;font-size:12px;font-weight:700;border-radius:14px;cursor:pointer;border:1px solid ' +
                    (on ? BRAND_COLOR : 'var(--color-border,#e2e8f0)') + ';background:' +
                    (on ? BRAND_COLOR : 'var(--color-bg,white)') + ';color:' +
                    (on ? 'white' : 'var(--color-text,#334155)') + ';';
                pill.addEventListener('click', function() {
                    var idx = draft.atomBar.indexOf(sym);
                    if (idx >= 0) { draft.atomBar.splice(idx, 1); }
                    else {
                        // Insert at the position matching ATOM_BAR canonical order.
                        var canonIdx = ATOM_BAR.indexOf(sym);
                        var insertAt = draft.atomBar.length;
                        for (var k = 0; k < draft.atomBar.length; k++) {
                            if (ATOM_BAR.indexOf(draft.atomBar[k]) > canonIdx) {
                                insertAt = k; break;
                            }
                        }
                        draft.atomBar.splice(insertAt, 0, sym);
                    }
                    rebuildAtoms();
                });
                atomList.appendChild(pill);
            });
        }
        rebuildAtoms();
    };

    /**
     * Build a single row in the Customize panel for one toolbar group.
     * Drag-and-drop reorders the row; up/down arrows are an a11y fallback.
     * A summary line shows the buttons in the group with checkboxes for
     * show/hide.
     */
    MolEditor.prototype._mkCustomizeGroupRow = function(canon, pg, draft, gIdx, rebuild) {
        var self = this;
        var row = document.createElement('div');
        row.draggable = true;
        row.style.cssText = 'border:1px solid var(--color-border,#e2e8f0);border-radius:6px;padding:8px 10px;background:var(--color-bg,white);cursor:grab;';

        // Header row: drag handle + group name + visibility checkbox + reorder arrows.
        var head = document.createElement('div');
        head.style.cssText = 'display:flex;align-items:center;gap:8px;';
        var handle = document.createElement('span');
        handle.textContent = '☰'; // hamburger / drag handle glyph
        handle.style.cssText = 'color:var(--color-text-muted,#94a3b8);cursor:grab;user-select:none;font-size:12px;';
        handle.title = 'Drag to reorder';
        head.appendChild(handle);

        var name = document.createElement('strong');
        name.textContent = canon.label || canon.id;
        name.style.cssText = 'font-size:13px;font-weight:600;flex:1;';
        head.appendChild(name);

        // Visibility checkbox for the WHOLE group
        var vis = document.createElement('label');
        vis.style.cssText = 'display:inline-flex;align-items:center;gap:4px;font-size:11px;color:var(--color-text-muted,#94a3b8);cursor:pointer;';
        var visBox = document.createElement('input');
        visBox.type = 'checkbox';
        visBox.checked = !pg.hidden;
        visBox.addEventListener('change', function() {
            pg.hidden = !visBox.checked;
        });
        vis.appendChild(visBox);
        var visLbl = document.createElement('span');
        visLbl.textContent = 'visible';
        vis.appendChild(visLbl);
        head.appendChild(vis);

        function arrowBtn(text, fn, title) {
            var b = document.createElement('button');
            b.type = 'button';
            b.textContent = text;
            b.title = title;
            b.setAttribute('aria-label', title);
            b.style.cssText = 'width:22px;height:22px;border:1px solid var(--color-border,#e2e8f0);border-radius:4px;background:var(--color-bg,white);cursor:pointer;font-size:11px;color:var(--color-text,#334155);';
            b.addEventListener('click', fn);
            return b;
        }
        head.appendChild(arrowBtn('↑', function() {
            if (gIdx > 0) {
                var s = draft.groupOrder.splice(gIdx, 1)[0];
                draft.groupOrder.splice(gIdx - 1, 0, s);
                rebuild();
            }
        }, 'Move group up'));
        head.appendChild(arrowBtn('↓', function() {
            if (gIdx < draft.groupOrder.length - 1) {
                var s = draft.groupOrder.splice(gIdx, 1)[0];
                draft.groupOrder.splice(gIdx + 1, 0, s);
                rebuild();
            }
        }, 'Move group down'));
        row.appendChild(head);

        // Body: per-button checkboxes + reorder arrows.
        var bodyDiv = document.createElement('div');
        bodyDiv.style.cssText = 'margin-top:6px;display:flex;flex-direction:column;gap:3px;padding-left:18px;';
        function rebuildItems() {
            bodyDiv.innerHTML = '';
            if (!Array.isArray(pg.hiddenItems)) { pg.hiddenItems = []; }
            (canon.items || []).forEach(function(item) {
                var on = (pg.hiddenItems.indexOf(item.id) < 0);
                var line = document.createElement('div');
                line.style.cssText = 'display:flex;align-items:center;gap:6px;font-size:11px;';
                var lbl = document.createElement('label');
                lbl.style.cssText = 'display:inline-flex;align-items:center;gap:4px;flex:1;cursor:pointer;';
                var cb = document.createElement('input');
                cb.type = 'checkbox';
                cb.checked = on;
                cb.addEventListener('change', function() {
                    if (cb.checked) {
                        // Visible: ensure in items + remove from hiddenItems.
                        var hk = pg.hiddenItems.indexOf(item.id);
                        if (hk >= 0) { pg.hiddenItems.splice(hk, 1); }
                        if (pg.items.indexOf(item.id) < 0) { pg.items.push(item.id); }
                    } else {
                        // Hidden: add to hiddenItems + remove from items.
                        if (pg.hiddenItems.indexOf(item.id) < 0) { pg.hiddenItems.push(item.id); }
                        var k = pg.items.indexOf(item.id);
                        if (k >= 0) { pg.items.splice(k, 1); }
                    }
                    rebuildItems();
                });
                lbl.appendChild(cb);
                var span = document.createElement('span');
                span.textContent = item.label || item.id;
                lbl.appendChild(span);
                line.appendChild(lbl);
                if (on) {
                    line.appendChild(arrowBtn('↑', function() {
                        var k = pg.items.indexOf(item.id);
                        if (k > 0) {
                            var s = pg.items.splice(k, 1)[0];
                            pg.items.splice(k - 1, 0, s);
                            rebuildItems();
                        }
                    }, 'Move button up'));
                    line.appendChild(arrowBtn('↓', function() {
                        var k = pg.items.indexOf(item.id);
                        if (k >= 0 && k < pg.items.length - 1) {
                            var s = pg.items.splice(k, 1)[0];
                            pg.items.splice(k + 1, 0, s);
                            rebuildItems();
                        }
                    }, 'Move button down'));
                }
                bodyDiv.appendChild(line);
            });
        }
        rebuildItems();
        row.appendChild(bodyDiv);

        // Drag-and-drop reordering of group rows.
        row.addEventListener('dragstart', function(e) {
            row.style.opacity = '0.5';
            try { e.dataTransfer.setData('text/plain', String(gIdx)); } catch (err) {}
            try { e.dataTransfer.effectAllowed = 'move'; } catch (err) {}
        });
        row.addEventListener('dragend', function() { row.style.opacity = '1'; });
        row.addEventListener('dragover', function(e) { e.preventDefault(); try { e.dataTransfer.dropEffect = 'move'; } catch (err) {} });
        row.addEventListener('drop', function(e) {
            e.preventDefault();
            row.style.opacity = '1';
            var srcIdx;
            try { srcIdx = parseInt(e.dataTransfer.getData('text/plain'), 10); } catch (err) { srcIdx = -1; }
            if (isNaN(srcIdx) || srcIdx < 0 || srcIdx === gIdx) { return; }
            var s = draft.groupOrder.splice(srcIdx, 1)[0];
            draft.groupOrder.splice(gIdx, 0, s);
            rebuild();
        });

        return row;
    };

    /**
     * Tear down the existing toolbar DOM and rebuild from current
     * TOOLBAR_GROUPS + ATOM_BAR + saved prefs. Called after the user saves
     * a new layout in the Customize panel.
     */
    MolEditor.prototype._rebuildToolbar = function() {
        if (!this._toolbar || !this._atomBar) { return; }
        this._toolbarPrefs = (typeof ToolbarPrefs !== 'undefined') ? ToolbarPrefs.load() : null;
        // Empty existing children. v1.5.2: also clear the left rail if present.
        // v1.8.42: preserve the rail's top/bottom dock containers while
        // clearing their generated toolbar groups.
        while (this._toolbar.firstChild) { this._toolbar.removeChild(this._toolbar.firstChild); }
        if (this._toolbarRow2) {
            while (this._toolbarRow2.firstChild) { this._toolbarRow2.removeChild(this._toolbarRow2.firstChild); }
        }
        if (this._leftRailTop || this._leftRailBottom) {
            if (this._leftRailTop) {
                while (this._leftRailTop.firstChild) { this._leftRailTop.removeChild(this._leftRailTop.firstChild); }
            }
            if (this._leftRailBottom) {
                while (this._leftRailBottom.firstChild) { this._leftRailBottom.removeChild(this._leftRailBottom.firstChild); }
            }
        } else if (this._leftRail) {
            while (this._leftRail.firstChild) { this._leftRail.removeChild(this._leftRail.firstChild); }
        }
        while (this._atomBar.firstChild) { this._atomBar.removeChild(this._atomBar.firstChild); }
        this._buildToolbar();
        this._atomBarButtons = {};
        this._buildAtomBar();
        if (this._currentToolName) {
            // Re-highlight the active tool button if present in the new layout.
            var btn = this._toolbarButtons[this._currentToolName];
            if (btn) { btn.classList.add('active'); btn.setAttribute('aria-pressed', 'true'); }
        }
    };

    // =========================================================================
    // Global export
    // =========================================================================
    global.MolEditor = MolEditor;

})(typeof window !== 'undefined' ? window : this);
