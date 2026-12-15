/**
 * Canonical browser/editor source load order for BIME.
 *
 * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * Licensed under the Apache License, Version 2.0 - see LICENSE.txt
 *
 * This list feeds source-mode pages and dist bundles. Keep ordering changes
 * here so the build, pages, and release tests cannot drift independently.
 */
'use strict';

/** Each module belongs to one block. Preserve dependency order across profiles. */
var MODULES = {
    'XmlUtil.js': 'structure',
    'CurlyArrowEndpoint.js': 'drawing',
    'Molecule.js': 'structure',
    'Layout.js': 'drawing',
    'Templates.js': 'drawing',
    'MetaboliteLibrary.js': 'library',
    'SmilesParser.js': 'structure',
    'SmilesWriter.js': 'drawing',
    'MolfileWriter.js': 'drawing',
    'Renderer.js': 'drawing',
    'History.js': 'drawing',
    'Tools.js': 'drawing',
    'CIPStereo.js': 'drawing',
    'SmartsParser.js': 'drawing',
    'SmartsMatch.js': 'drawing',
    'SmartsWriter.js': 'drawing',
    'Smirks.js': 'transforms',
    'ImageExport.js': 'drawing',
    'ExportStamp.js': 'structure',
    'ToolbarPrefs.js': 'drawing',
    'MolEditor.js': 'drawing',
    'SMSDVersion.js': 'drawing',
    'SMSDGraph.js': 'drawing',
    'SMSDVF2.js': 'mapping',
    'SMSDMCS.js': 'mapping',
    'SMSDRings.js': 'drawing',
    'SMSDBatch.js': 'mapping',
    'SMSDLayout.js': 'drawing',
    'SDGLayout.js': 'drawing',
    'sdg/Congestion.js': 'drawing',
    'sdg/LayoutQuality.js': 'drawing',
    'sdg/HydrogenPlacer.js': 'drawing',
    'sdg/OverlapResolver.js': 'drawing',
    'sdg/AtomPlacer.js': 'drawing',
    'sdg/RingPlacer.js': 'drawing',
    'sdg/MacroCycleLayout.js': 'drawing',
    'sdg/IdentityTemplateLibrary.js': 'drawing',
    'sdg/TemplateHandler.js': 'drawing',
    'sdg/LayoutRefiner.js': 'drawing',
    'sdg/CorrectGeometricConfiguration.js': 'drawing',
    'sdg/NonplanarBonds.js': 'drawing',
    'sdg/StructureDiagramGenerator.js': 'drawing',
    'MLDepict.js': 'drawing',
    'ml-depict-weights.js': 'drawing',
    'RDT.js': 'mapping',
    'AtomTrace.js': 'library',
    'PageFormats.js': 'library',
    'CanvasView.js': 'drawing',
    'CanvasSurface.js': 'library',
    'FocusLens.js': 'library'
};
var FILES = Object.keys(MODULES);
var PROFILES = {
    parse: ['structure'],
    reaction: ['structure', 'drawing'],
    core: ['structure', 'drawing', 'mapping', 'library', 'transforms']
};

/** Only named blocks enter reduced builds. Unclassified blocks stay private. */
function filesFor(profile) {
    if (profile === 'full') return FILES.slice();
    if (!Object.prototype.hasOwnProperty.call(PROFILES, profile)) {
        throw new Error('Unknown editor profile: ' + profile);
    }
    return FILES.filter(function(file) { return PROFILES[profile].indexOf(MODULES[file]) !== -1; });
}

function scriptTags(version) {
    return FILES.map(function (file) {
        var suffix = version ? '?v=' + version : '';
        return '<script src="editor/' + file + suffix + '"></script>';
    }).join('\n');
}

module.exports = {
    FILES: FILES,
    filesFor: filesFor,
    scriptTags: scriptTags
};
