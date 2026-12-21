/**
 * MolfileWriter.js — Molecule graph → MOL V2000/V3000 file format
 * * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
 * All rights reserved. Licensed under the Apache License, Version 2.0 — see LICENSE.txt
 * If you use BIME, please cite: S. A. Rahman, BIME: BioInception Molecular Editor (2026)
 */
(function(global) {
    'use strict';

    function write(mol, v3000) {
        if (v3000) return writeV3000(mol);
        return writeV2000(mol);
    }

    // Aromatic rings read from SMILES are stored as single bonds on aromatic
    // atoms. A MOL or RXN file has no aromatic-atom flag, so writing those bonds
    // as single would describe a saturated ring. Give each aromatic atom that
    // still needs a double bond one, by a perfect matching over the aromatic
    // subgraph (the same search ImageExport uses to draw Kekule rings). If a
    // ring cannot be kekulised, its aromatic bonds are written as MDL type 4
    // (aromatic) instead of a false single bond. Returns bond id -> order.
    function kekuleOrders(mol) {
        var VAL = { C: 4, N: 3, O: 2, S: 2, P: 3, B: 3, Se: 2, As: 3, Te: 2 };
        var need = {}, needList = [], anyAromatic = false;
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            if (!a.aromatic) { continue; }
            anyAromatic = true;
            if (VAL[a.symbol] === undefined) { continue; }
            var deficit = VAL[a.symbol] - mol.bondOrderSum(a.id) - mol.calcHydrogens(a.id) - Math.abs(a.charge || 0);
            if (deficit >= 1) { need[a.id] = true; needList.push(a.id); }
        }
        var orders = {};
        if (!anyAromatic) { return orders; }
        needList.sort(function (x, y) { return x - y; });
        var matched = {}, used = {};
        function tryMatch(idx) {
            while (idx < needList.length && matched[needList[idx]] !== undefined) { idx++; }
            if (idx >= needList.length) { return true; }
            var a = needList[idx];
            var bs = mol.getBondsOfAtom(a).slice().sort(function (b1, b2) { return b1.otherAtom(a) - b2.otherAtom(a); });
            for (var k = 0; k < bs.length; k++) {
                var bd = bs[k];
                if (bd.type !== Molecule.BOND_SINGLE || (bd.endpoints && bd.endpoints.length)) { continue; }
                var other = bd.otherAtom(a);
                if (!need[other] || matched[other] !== undefined) { continue; }
                matched[a] = bd.id; matched[other] = bd.id; used[bd.id] = true;
                if (tryMatch(idx + 1)) { return true; }
                delete matched[a]; delete matched[other]; delete used[bd.id];
            }
            return false;
        }
        if (tryMatch(0)) {
            for (var id in used) { orders[id] = Molecule.BOND_DOUBLE; }
            return orders;
        }
        for (var j = 0; j < mol.bonds.length; j++) {
            var b = mol.bonds[j];
            var a1 = mol.getAtom(b.atom1), a2 = mol.getAtom(b.atom2);
            if (b.type === Molecule.BOND_SINGLE && a1 && a2 && a1.aromatic && a2.aromatic) { orders[b.id] = 4; }
        }
        return orders;
    }

    // A perfect matching alone does not make a ring aromatic. Outside the
    // perceived aromatic system its doubles would be read as localised bonds.
    // Keep the flagged ring system in type 4 form, stopping at linking bonds.
    function molfileOrders(mol) {
        var orders = kekuleOrders(mol);
        var perceived, pending = [];
        for (var i = 0; i < mol.bonds.length; i++) {
            var b = mol.bonds[i];
            if (orders[b.id] !== Molecule.BOND_DOUBLE) continue;
            if (!perceived) perceived = Molecule.perceiveAromaticity(mol);
            if (!perceived[b.atom1] || !perceived[b.atom2]) pending.push(b.atom1, b.atom2);
        }
        while (pending.length) {
            var id = pending.pop();
            var bonds = mol.getBondsOfAtom(id);
            for (var j = 0; j < bonds.length; j++) {
                var bond = bonds[j];
                if (bond.type !== Molecule.BOND_SINGLE || orders[bond.id] === 4) continue;
                var other = bond.otherAtom(id);
                if (!mol.getAtom(other).aromatic || !Molecule.inRingSmallerThan(mol, bond, mol.atoms.length + 1)) continue;
                orders[bond.id] = 4;
                pending.push(other);
            }
        }
        return orders;
    }

    // The MDL valence field, for an atom whose hydrogen count is not the one
    // a reader would work out from its bonds as written (a bare metal [Zn], a
    // [CH2] that is not a radical): written bond orders plus hydrogens. null
    // when the reader's own count is right, a bond is written aromatic, or
    // the value does not fit the field (15 there means zero).
    function statedValence(mol, a, kekule) {
        if (!(a.hydrogens >= 0)) return null;
        var bonds = mol.getBondsOfAtom(a.id), types = [], sum = 0, i;
        for (i = 0; i < bonds.length; i++) {
            var o = kekule[bonds[i].id] || bonds[i].type;
            if (o > 3) return null;
        }
        for (i = 0; i < bonds.length; i++) {
            types.push(bonds[i].type);
            bonds[i].type = kekule[bonds[i].id] || bonds[i].type;
            sum += bonds[i].type;
        }
        var saved = a.hydrogens, savedAromatic = a.aromatic;
        a.hydrogens = -1;
        a.aromatic = false;
        var inferred = mol.calcHydrogens(a.id);
        a.hydrogens = saved;
        a.aromatic = savedAromatic;
        for (i = 0; i < bonds.length; i++) bonds[i].type = types[i];
        return inferred === saved || sum + saved >= 15 ? null : sum + saved;
    }

    // Type 4 bonds have no integral order from which to recover a stated
    // hydrogen count. Keep it in the atom field instead of the valence.
    function aromaticHydrogens(mol, atom, orders) {
        if (!atom.aromatic || !(atom.hydrogens >= 0 && atom.hydrogens <= 4)) return null;
        var aromatic = mol.getBondsOfAtom(atom.id).some(function(b) { return orders[b.id] === 4; });
        return aromatic ? atom.hydrogens : null;
    }

    function v2000Counts(atoms, bonds) {
        return pad(atoms, 3) + pad(bonds, 3) + '  0  0  0  0  0  0  0  0999 V2000';
    }

    function writeV2000(mol) {
        var lines = [];

        // FIX: V2000 format supports max 999 atoms/bonds; fall back to V3000 for larger molecules
        if (mol.atoms.length > 999 || mol.bonds.length > 999 || hasLargeAtomMap(mol)) {
            return writeV3000(mol);
        }
        // A multi-centre (position-variation) bond has no V2000 form; V3000
        // writes it exactly (ENDPTS=, ATTACH=), so write that rather than a
        // V2000 file that would join the substituent to a '*' atom.
        if (!canWriteV2000(mol)) {
            return writeV3000(mol);
        }

        // Header.  FIX: round-trip mol.program (line 2) and mol.comment (line 3)
        //          when set.  Otherwise emit a BIME stamp and a blank line.
        //          Spec caps each header line at 80 chars.
        lines.push(truncate(mol.name || '', 80));
        lines.push(truncate(mol.program || ('  BIME    ' + timestamp() + '2D'), 80));
        lines.push(truncate(mol.comment || '', 80));

        // Counts line
        lines.push(v2000Counts(mol.atoms.length, mol.bonds.length));

        // Atom block
        var atomIdxMap = {};
        var kekule = molfileOrders(mol);
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            atomIdxMap[a.id] = i + 1;
            var aam = a.mapNumber || 0;
            var val = statedValence(mol, a, kekule);
            var h = aromaticHydrogens(mol, a, kekule);
            lines.push(
                padF(a.x / 30, 10, 4) + padF(-a.y / 30, 10, 4) + padF(0, 10, 4) + ' ' +
                padR(molSymbol(a), 3) + ' 0' +
                pad(chargeToMol(a.charge), 3) + '  0' + pad(h === null ? 0 : h + 1, 3) +
                '  0' + pad(val === null ? 0 : (val === 0 ? 15 : val), 3) +
                '  0  0  0' + pad(aam, 3) + '  0'
            );
        }

        // Bond block
        var plan = stereoPlan(mol);
        for (var i = 0; i < mol.bonds.length; i++) {
            var b = mol.bonds[i];
            var order = kekule[b.id] || b.type;
            // MOL bond-stereo field 4 has different semantics for single vs
            // double bonds.  Single bonds: 1=wedge-up, 6=wedge-down (3D config).
            // Double bonds: 0 = E/Z as drawn, 3 = cis or trans, either.
            var w = molfileWedge(b, plan);
            var stereo = order === Molecule.BOND_SINGLE ? w.stereo
                : (order === Molecule.BOND_DOUBLE && plan.crossed[b.id] ? 3 : 0);
            lines.push(
                pad(atomIdxMap[w.first], 3) + pad(atomIdxMap[w.second], 3) +
                pad(order, 3) + pad(stereo, 3) + '  0  0  0'
            );
        }

        // Atom aliases (A  aaa, then the text on the next line).
        mol.atoms.forEach(function(a) {
            if (!a.alias) return;
            lines.push('A  ' + pad(atomIdxMap[a.id], 3));
            lines.push(truncate(String(a.alias).replace(/[\r\n]+/g, ' '), 80));
        });

        // Properties
        // FIX: V2000 M CHG/ISO lines allow max 8 entries per line; split into chunks
        var charged = mol.atoms.filter(function(a) { return a.charge !== 0; });
        for (var ci = 0; ci < charged.length; ci += 8) {
            var chunk = charged.slice(ci, ci + 8);
            var line = 'M  CHG' + pad(chunk.length, 3);
            chunk.forEach(function(a) {
                line += pad(atomIdxMap[a.id], 4) + pad(a.charge, 4);
            });
            lines.push(line);
        }

        // Isotopes
        var isotoped = mol.atoms.filter(function(a) { return a.isotope > 0; });
        for (var ii = 0; ii < isotoped.length; ii += 8) {
            var chunk = isotoped.slice(ii, ii + 8);
            var line = 'M  ISO' + pad(chunk.length, 3);
            chunk.forEach(function(a) {
                line += pad(atomIdxMap[a.id], 4) + pad(a.isotope, 4);
            });
            lines.push(line);
        }

        // FIX: write radical multiplicity (M  RAD lines).  Without this, an
        // atom with radical=1/2/3 round-trips through MOL silently as a
        // closed-shell species, breaking radical fidelity.
        var radicaled = mol.atoms.filter(function(a) { return a.radical > 0; });
        for (var ri = 0; ri < radicaled.length; ri += 8) {
            var chunk = radicaled.slice(ri, ri + 8);
            var line = 'M  RAD' + pad(chunk.length, 3);
            chunk.forEach(function(a) {
                line += pad(atomIdxMap[a.id], 4) + pad(a.radical, 4);
            });
            lines.push(line);
        }

        // R-group labels (M  RGP, up to 8 per line) and R-group member
        // attachment points (M  APO, value 1, 2 or 3 = both; written two per
        // line, the count the CTfile layout gives for this line).
        pushAtomPairs(lines, 'M  RGP', mol.atoms.filter(function(a) { return a.symbol === 'R#' && a.rgroup > 0; }),
            atomIdxMap, function(a) { return a.rgroup; }, 8);
        pushAtomPairs(lines, 'M  APO', mol.atoms.filter(function(a) { return a.attachPoint > 0; }),
            atomIdxMap, function(a) { return a.attachPoint; }, 2);

        lines.push('M  END');
        return lines.join('\n');
    }

    function pushAtomPairs(lines, tag, atoms, atomIdxMap, valueOf, perLine) {
        for (var i = 0; i < atoms.length; i += perLine) {
            var chunk = atoms.slice(i, i + perLine);
            var line = tag + pad(chunk.length, 3);
            for (var k = 0; k < chunk.length; k++) {
                line += pad(atomIdxMap[chunk[k].id], 4) + pad(valueOf(chunk[k]), 4);
            }
            lines.push(line);
        }
    }

    // True when every feature of the drawing has a V2000 molfile form
    // (R-group definitions need an RGfile; position variation needs V3000).
    function canWriteV2000(mol) {
        for (var i = 0; i < mol.bonds.length; i++) {
            if (mol.bonds[i].endpoints && mol.bonds[i].endpoints.length) return false;
        }
        if (mol.hasRgroupDefinitions && mol.hasRgroupDefinitions()) return false;
        return true;
    }

    // The symbol a molfile records: R# for an R-group atom.
    function molSymbol(a) {
        return a.symbol === 'R#' ? 'R#' : a.symbol;
    }

    // V3000 lines hold at most 80 characters; a longer record continues on
    // the next line after a trailing '-' (CTfile V3000 continuation rule).
    function v30(lines, body) {
        var line = 'M  V30 ' + body;
        while (line.length > 80) {
            lines.push(line.substring(0, 79) + '-');
            line = 'M  V30 ' + line.substring(79);
        }
        lines.push(line);
    }

    function writeV3000(mol) {
        var lines = [];
        // FIX: round-trip mol.program/comment header lines like V2000 does.
        lines.push(truncate(mol.name || '', 80));
        lines.push(truncate(mol.program || ('  BIME    ' + timestamp() + '2D'), 80));
        lines.push(truncate(mol.comment || '', 80));
        lines.push('  0  0  0  0  0  0  0  0  0  0999 V3000');
        if (mol.hasRgroupDefinitions && mol.hasRgroupDefinitions()) {
            // Root CTAB, then one RGROUP block per defined R number, each
            // holding its member CTABs (CTfile V3000 Rgroup block).
            var problem = mol.checkRgroupDefinitions();
            if (problem) throw new Error(problem);
            v3000Ctab(mol.subMolecule(mol.rootAtomIds()), lines);
            var defs = mol.rgroupDefinitions();
            Object.keys(defs).map(Number).sort(function(a, b) { return a - b; }).forEach(function(n) {
                var lg = rgroupLogicOf(mol, n);
                lines.push('M  V30 BEGIN RGROUP ' + n);
                v30(lines, 'RLOGIC ' + lg.thenR + ' ' + lg.restH + ' ' + lg.occur);
                defs[n].forEach(function(ids) { v3000Ctab(mol.subMolecule(ids), lines); });
                lines.push('M  V30 END RGROUP');
            });
            lines.push('M  END');
            return lines.join('\n');
        }
        v3000Ctab(mol, lines);
        lines.push('M  END');
        return lines.join('\n');
    }

    function rgroupLogicOf(mol, n) {
        var lg = (mol.rgroupLogic && mol.rgroupLogic[n]) || {};
        var occur = String(lg.occur || '>0').replace(/\s+/g, '');
        return { thenR: lg.thenR || 0, restH: lg.restH ? 1 : 0, occur: occur || '>0' };
    }

    // The CTAB block, BEGIN CTAB through END CTAB.
    function v3000Ctab(mol, lines) {
        lines.push('M  V30 BEGIN CTAB');
        lines.push('M  V30 COUNTS ' + mol.atoms.length + ' ' + mol.bonds.length + ' 0 0 0');

        lines.push('M  V30 BEGIN ATOM');
        var atomIdxMap = {};
        var kekule = molfileOrders(mol);
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            atomIdxMap[a.id] = i + 1;
            // index type x y z aamap: aamap is a required positional field,
            // so keyword properties never sit where a reader expects it.
            var line = (i + 1) + ' ' + molSymbol(a) + ' ' +
                (a.x / 30).toFixed(4) + ' ' + (-a.y / 30).toFixed(4) + ' 0 ' + (a.mapNumber > 0 ? a.mapNumber : 0);
            if (a.charge !== 0) line += ' CHG=' + a.charge;
            if (a.isotope > 0) line += ' MASS=' + a.isotope;
            if (a.mapNumber > 0) line += ' AAM=' + a.mapNumber;
            // FIX: emit V3000 RAD= per-atom radical multiplicity so radicals
            // round-trip through V3000.  Spec: 1=singlet, 2=doublet, 3=triplet.
            if (a.radical > 0) line += ' RAD=' + a.radical;
            var val3 = statedValence(mol, a, kekule);
            if (val3 !== null) line += ' VAL=' + (val3 === 0 ? -1 : val3);
            var h = aromaticHydrogens(mol, a, kekule);
            if (h !== null) line += ' HCOUNT=' + (h === 0 ? -1 : h);
            if (a.symbol === 'R#' && a.rgroup > 0) line += ' RGROUPS=(1 ' + a.rgroup + ')';
            // ATTCHPT: 1 first, 2 second, -1 both.
            if (a.attachPoint > 0) line += ' ATTCHPT=' + (a.attachPoint === 3 ? -1 : a.attachPoint);
            v30(lines, line);
        }
        lines.push('M  V30 END ATOM');

        lines.push('M  V30 BEGIN BOND');
        var plan = stereoPlan(mol);
        for (var i = 0; i < mol.bonds.length; i++) {
            var b = mol.bonds[i];
            var order = kekule[b.id] || b.type;
            // V3000 CFG= on a single bond: 1 = wedge-up, 3 = wedge-down. On a
            // double bond: none = E/Z as drawn, 2 = cis or trans, either.
            var cfg = '';
            var w = molfileWedge(b, plan);
            if (order === Molecule.BOND_SINGLE) {
                cfg = w.stereo === 1 ? ' CFG=1' : (w.stereo === 6 ? ' CFG=3' : '');
            } else if (order === Molecule.BOND_DOUBLE && plan.crossed[b.id]) {
                cfg = ' CFG=2';
            }
            if (b.endpoints && b.endpoints.length) {
                // Multi-centre bond: atom1 is the '*' atom, ENDPTS lists the
                // atoms the substituent may sit on.
                var star = mol.multicentreStar(b);
                var other = b.otherAtom(star.id);
                var ends = b.endpoints.map(function(id) { return atomIdxMap[id]; });
                v30(lines, (i + 1) + ' ' + b.type + ' ' + atomIdxMap[star.id] + ' ' + atomIdxMap[other] +
                    ' ENDPTS=(' + ends.length + ' ' + ends.join(' ') + ') ATTACH=' + (b.attach || 'ANY'));
                continue;
            }
            lines.push('M  V30 ' + (i + 1) + ' ' + order + ' ' + atomIdxMap[w.first] + ' ' + atomIdxMap[w.second] + cfg);
        }
        lines.push('M  V30 END BOND');
        // V3000 has no atom alias record: each alias is written as a
        // one-atom superatom group labelled with it.
        var aliased = mol.atoms.filter(function(a) { return a.alias; });
        if (aliased.length) {
            lines.push('M  V30 BEGIN SGROUP');
            aliased.forEach(function(a, k) {
                var label = String(a.alias).replace(/[\r\n\t]+/g, ' ');
                if (/[\s"]/.test(label)) label = '"' + label.replace(/"/g, '""') + '"';
                v30(lines, (k + 1) + ' SUP 0 ATOMS=(1 ' + atomIdxMap[a.id] + ') LABEL=' + label);
            });
            lines.push('M  V30 END SGROUP');
        }
        lines.push('M  V30 END CTAB');
    }

    /**
     * V2000 RGfile: the root structure and each R-group's member fragments,
     * as $MDL ... $END MOL (CTfile RGfile layout). Throws when the drawing
     * holds something V2000 cannot (a position-variation bond) or a member
     * that is bonded to the root.
     */
    function writeRGfile(mol) {
        if (!mol.hasRgroupDefinitions || !mol.hasRgroupDefinitions()) {
            throw new Error('An RGfile needs at least one R-group definition (member fragment)');
        }
        for (var i = 0; i < mol.bonds.length; i++) {
            if (mol.bonds[i].endpoints && mol.bonds[i].endpoints.length) {
                throw new Error('An RGfile (V2000) cannot hold a position-variation bond; save as MOL V3000');
            }
        }
        var problem = mol.checkRgroupDefinitions();
        if (problem) throw new Error(problem);
        var defs = mol.rgroupDefinitions();
        var numbers = Object.keys(defs).map(Number).sort(function(a, b) { return a - b; });
        function ctabBody(sub) {
            if (sub.atoms.length > 999 || sub.bonds.length > 999) {
                throw new Error('An RGfile block holds at most 999 atoms; save as MOL V3000');
            }
            return writeV2000(sub).split('\n').slice(3);
        }
        var root = ctabBody(mol.subMolecule(mol.rootAtomIds()));
        // M  LOG (one R-group per line) goes with the root's properties.
        var logs = numbers.map(function(n) {
            var lg = rgroupLogicOf(mol, n);
            return 'M  LOG  1' + pad(n, 4) + pad(lg.thenR, 4) + pad(lg.restH, 4) + '   ' + lg.occur;
        });
        root.splice.apply(root, [root.length - 1, 0].concat(logs));
        var out = ['$MDL  REV  1 ' + timestamp(), '$MOL', '$HDR',
            truncate(mol.name || '', 80),
            truncate(mol.program || ('  BIME    ' + timestamp() + '2D'), 80),
            truncate(mol.comment || '', 80),
            '$END HDR', '$CTAB'].concat(root, ['$END CTAB']);
        numbers.forEach(function(n) {
            out.push('$RGP', pad(n, 4));
            defs[n].forEach(function(ids) {
                out.push('$CTAB');
                Array.prototype.push.apply(out, ctabBody(mol.subMolecule(ids)));
                out.push('$END CTAB');
            });
            out.push('$END RGP');
        });
        out.push('$END MOL');
        return out.join('\n');
    }

    function writeSDF(mol) {
        var molblock = writeV2000(mol);
        var sdf = molblock;
        // FIX: emit > <NAME> and > <COMMENT> data fields when set, each
        //      followed by the spec-required blank line.  Multiple fields
        //      can stack before the $$$$ terminator.
        if (mol.name) {
            sdf += '\n> <NAME>\n' + sanitizeDataFieldValue(mol.name, 1000) + '\n';
        }
        if (mol.comment) {
            sdf += '\n> <COMMENT>\n' + sanitizeDataFieldValue(mol.comment, 1000) + '\n';
        }
        sdf += '\n$$$$\n';
        return sdf;
    }

    // Stereochemistry is written as each molfile block's drawing (see
    // stereoPlan), so an RXN file needs nothing more. The drawing argument
    // is kept for callers of writeRXNFromDrawing.
    function writeRXN(mol, v3000, drawing) {
        if (!mol || !mol.reactionArrow) return '';
        if (mol.hasRgroupDefinitions && mol.hasRgroupDefinitions()) {
            throw new Error('RXN export cannot hold R-group definitions; save the drawing as MOL V3000 or RGfile.');
        }
        var sides = splitReactionComponents(mol);
        var namedAgents = mol.rxnNamedAgents || [];
        var agentCount = sides.agents.length + namedAgents.length;
        function oversized(component) {
            return component.mol.atoms.length > 999 || component.mol.bonds.length > 999;
        }
        var needsV3000 = hasLargeAtomMap(mol) || !canWriteV2000(mol) ||
            sides.reactants.length > 999 || sides.products.length > 999 || agentCount > 999 ||
            sides.reactants.some(oversized) || sides.products.some(oversized) || sides.agents.some(oversized);
        var useV3000 = !!v3000 || needsV3000;
        if (useV3000 && namedAgents.length) {
            throw new Error('RXN V3000 cannot preserve named agents without atoms. ' + (needsV3000
                ? 'This reaction requires V3000. Replace the named agents with structures in the source file and reopen it.'
                : 'Save as RXN V2000 instead.'));
        }
        var lines = [
            useV3000 ? '$RXN V3000' : '$RXN',
            truncate(mol.name || '', 80),
            truncate(mol.program || ('  BIME    ' + timestamp() + '2D'), 80),
            truncate(mol.comment || '', 80),
            // Agents follow reactants and products; a reaction without them
            // keeps the two-count line that older readers expect.
            useV3000
                ? 'M  V30 COUNTS ' + sides.reactants.length + ' ' + sides.products.length + ' ' + agentCount
                : pad(sides.reactants.length, 3) + pad(sides.products.length, 3) +
                  (agentCount ? pad(agentCount, 3) : '')
        ];
        if (useV3000) {
            // A V3000 RXN holds each molecule as a CTAB block inside its role
            // section, not as $MOL molfiles.
            [['REACTANT', sides.reactants], ['PRODUCT', sides.products], ['AGENT', sides.agents]].forEach(function(pair) {
                if (pair[0] === 'AGENT' && !pair[1].length) return;
                lines.push('M  V30 BEGIN ' + pair[0]);
                pair[1].forEach(function(component) {
                    lines.push.apply(lines, ctabLines(writeV3000(component.mol)));
                });
                lines.push('M  V30 END ' + pair[0]);
            });
            lines.push('M  END');
            return lines.join('\n');
        }
        // Only stored headers are participants; free text on the arrow is not.
        namedAgents.forEach(function(agent) {
            sides.agents.splice(agent.index, 0, { header: agent });
        });
        sides.reactants.concat(sides.products, sides.agents).forEach(function(component) {
            lines.push('$MOL');
            var header = component.header;
            if (header) {
                lines.push(truncate(header.name, 80), truncate(header.program, 80), truncate(header.comment, 80),
                    v2000Counts(0, 0), 'M  END');
            } else {
                lines.push(writeV2000(component.mol));
            }
        });
        return lines.join('\n');
    }

    // The "M  V30 BEGIN CTAB" ... "M  V30 END CTAB" lines of a V3000 molfile.
    function ctabLines(molfile) {
        var lines = molfile.split('\n');
        var start = -1, end = -1;
        for (var i = 0; i < lines.length; i++) {
            if (start < 0 && lines[i].indexOf('M  V30 BEGIN CTAB') === 0) start = i;
            if (lines[i].indexOf('M  V30 END CTAB') === 0) end = i;
        }
        return start >= 0 && end >= start ? lines.slice(start, end + 1) : [];
    }

    function splitReactionComponents(mol) {
        var sides = mol.reactionSides();
        function mols(list) {
            return list.map(function(ids) { return componentToMol(mol, ids); })
                .filter(function(c) { return c && c.ids.length > 0; });
        }
        return { reactants: mols(sides.reactants), agents: mols(sides.agents), products: mols(sides.products) };
    }

    function componentToMol(src, ids) {
        var idSet = {};
        var out = new global.Molecule();
        out.name = src.name || '';
        out.program = src.program || '';
        out.comment = src.comment || '';
        var idMap = {};
        var avgX = 0;
        var avgY = 0;
        for (var i = 0; i < ids.length; i++) idSet[ids[i]] = true;
        ids.forEach(function(id) {
            var a = src.getAtom(id);
            if (!a) return;
            var copy = out.addAtom(a.symbol, a.x, a.y);
            copy.charge = a.charge || 0;
            copy.isotope = a.isotope || 0;
            copy.mapNumber = a.mapNumber || 0;
            copy.hydrogens = a.hydrogens;
            copy.aromatic = !!a.aromatic;
            copy.chirality = a.chirality || '';
            copy.radical = a.radical || 0;
            copy.rgroup = a.rgroup || 0;
            copy.attachPoint = a.attachPoint || 0;
            copy.alias = a.alias || '';
            idMap[a.id] = copy.id;
            avgX += a.x;
            avgY += a.y;
        });
        src.bonds.forEach(function(b) {
            if (!idSet[b.atom1] || !idSet[b.atom2]) return;
            var bond = out.addBond(idMap[b.atom1], idMap[b.atom2], b.type);
            if (bond) {
                bond.stereo = b.stereo || 0;
                bond.stereoKind = b.stereoKind || '';
                bond.cipLabel = b.cipLabel || '';
                if (b.endpoints && b.endpoints.length) {
                    bond.endpoints = b.endpoints.filter(function(e) { return idSet[e]; })
                        .map(function(e) { return idMap[e]; });
                    if (b.attach) bond.attach = b.attach;
                }
            }
        });
        return {
            mol: out,
            ids: ids,
            avgX: ids.length ? avgX / ids.length : 0,
            avgY: ids.length ? avgY / ids.length : 0
        };
    }

    // The wedge a bond is written with (0, 1 up or 6 down), and which atom
    // goes first (the narrow end), as stereoPlan chose it.
    function molfileWedge(b, plan) {
        return plan.wedge[b.id] || { stereo: 0, first: b.atom1, second: b.atom2 };
    }

    // How the editor's stereo (atom.chirality, / \ marks) is written as a
    // molfile drawing, which a reader turns back into the same stereo:
    //   - each stereocentre gets one wedge or hash, narrow end on the centre,
    //     chosen so that Molecule.wedgeChirality reads its @/@@ back. A wedge
    //     already drawn there that shows the configuration is kept; one that
    //     does not is replaced. A wedge that would read as a stereocentre
    //     the editor does not have is written plain; one that reads as
    //     nothing is written as drawn. / \ marks are never written as wedges.
    //   - a double bond keeps its drawn geometry where the marks fix E/Z, and
    //     is crossed (either) where they do not but the drawing would.
    // Throws when the drawing cannot hold the stereo: a centre no wedge can
    // show, or a double bond drawn against its marks or drawn straight.
    function stereoPlan(mol) {
        var plan = { wedge: {}, crossed: {} };
        var used = {};
        var index = {};
        mol.atoms.forEach(function(a, i) { index[a.id] = i + 1; });
        function fail(what) {
            throw new Error(what + ' Clean the drawing, or redraw that part.');
        }

        // 1. Tetrahedral centres.
        mol.atoms.forEach(function(atom) {
            if (atom.chirality !== '@' && atom.chirality !== '@@') return;
            // A radical with fewer than three drawn neighbours and one H
            // has no tetrahedral configuration to encode in a wedge.
            if (atom.radical && mol.degree(atom.id) < 3 && mol.calcHydrogens(atom.id) <= 1) return;
            var own = mol.getBondsOfAtom(atom.id).filter(function(b) { return Molecule.drawnWedgeZ(b, atom.id); });
            if (own.length && Molecule.wedgeChirality(mol, atom) === atom.chirality) {
                own.forEach(function(b) {
                    used[b.id] = true;
                    plan.wedge[b.id] = { stereo: Molecule.drawnWedgeZ(b, atom.id) > 0 ? 1 : 6,
                                         first: atom.id, second: b.otherAtom(atom.id) };
                });
                return;
            }
            var best = null;
            mol.getBondsOfAtom(atom.id).forEach(function(b) {
                if (b.type !== Molecule.BOND_SINGLE || used[b.id]) return;
                var other0 = b.otherAtom(atom.id);
                if (Molecule.drawnWedgeZ(b, other0) && mol.getAtom(other0).chirality) return;  // another centre's wedge
                var other = b.otherAtom(atom.id);
                var volume = Molecule.wedgeVolume(mol, atom, function(id) { return id === other ? 1 : 0; });
                if (Math.abs(volume) < 0.05) return;
                var o = mol.getAtom(other);
                var score = Math.min(Math.abs(volume), 1) +
                    (b.depictStereo && b.depictStereoFromAtom === atom.id ? 4 : 0) +  // the wedge on screen
                    (Molecule.inRingSmallerThan(mol, b, 64) ? 0 : 2) +
                    (o.chirality ? 0 : 1) + (mol.degree(other) === 1 ? 0.5 : 0);
                if (!best || score > best.score) {
                    best = { bond: b, other: other, score: score,
                             up: (volume < 0 ? '@' : '@@') === atom.chirality };
                }
            });
            if (!best) fail('The configuration at ' + atom.symbol + index[atom.id] + ' cannot be shown with a wedge as drawn.');
            used[best.bond.id] = true;
            plan.wedge[best.bond.id] = { stereo: best.up ? 1 : 6, first: atom.id, second: best.other };
        });

        // A wedge drawn where no stereocentre can be read is written as drawn:
        // a reader finds nothing there either.
        mol.bonds.forEach(function(b) {
            if (plan.wedge[b.id] || b.stereoKind !== 'wedge' || !b.stereo || b.type !== Molecule.BOND_SINGLE) return;
            var narrow = mol.getAtom(b.atom1);
            if (!narrow || narrow.chirality || Molecule.wedgeChirality(mol, narrow)) return;
            plan.wedge[b.id] = { stereo: b.stereo === Molecule.STEREO_WEDGE ? 1 : 6, first: b.atom1, second: b.atom2 };
        });

        // 2. Double bonds.
        var ctx = {};
        mol.bonds.forEach(function(db) {
            if (db.type !== Molecule.BOND_DOUBLE) return;
            var drawn = Molecule.drawnDoubleBond(mol, db, ctx);
            var a = mol.getAtom(db.atom1).symbol + index[db.atom1] + '=' + mol.getAtom(db.atom2).symbol + index[db.atom2];
            if (!drawn.stereo) {
                if (drawn.straight && hasMarks(db)) fail('The double bond ' + a + ' is drawn straight, so its E/Z cannot be read from the drawing.');
                return;
            }
            var s0 = drawn.subs[0][0], s1 = drawn.subs[1][0];
            var marked = Molecule.markedRelation(mol, db, s0.id, s1.id);
            if (!marked) { plan.crossed[db.id] = true; return; }
            var shown = s0.side === s1.side ? 'cis' : 'trans';
            if (shown !== marked) fail('The double bond ' + a + ' is drawn ' + shown + ' but its stereo is ' + marked + '.');
        });
        function hasMarks(db) {
            return [db.atom1, db.atom2].every(function(end) {
                return mol.getBondsOfAtom(end).some(function(b) {
                    return b !== db && b.stereoKind === 'directional' && (b.stereo === 1 || b.stereo === 6);
                });
            });
        }
        return plan;
    }

    function hasLargeAtomMap(mol) {
        if (!mol || !mol.atoms) return false;
        for (var i = 0; i < mol.atoms.length; i++) {
            if ((mol.atoms[i].mapNumber || 0) > 999) return true;
        }
        return false;
    }

    // Helpers
    function pad(num, width) {
        var s = '' + num;
        while (s.length < width) s = ' ' + s;
        return s;
    }

    // FIX: clip header strings to spec maximum (80 chars) and strip any
    //      embedded newlines / SDF delimiters that would otherwise corrupt
    //      the line layout when the MOL block is embedded in an SDF.
    function truncate(str, maxLen) {
        if (str === null || str === undefined) return '';
        var s = ('' + str).replace(/\$\$\$\$/g, '').replace(/[\r\n]+/g, ' ');
        if (s.length > maxLen) s = s.substring(0, maxLen);
        return s;
    }

    function sanitizeDataFieldValue(str, maxLen) {
        if (str === null || str === undefined) return '';
        var s = ('' + str).replace(/\$\$\$\$/g, '').replace(/[\r\n]+/g, ' ');
        if (s.length > maxLen) s = s.substring(0, maxLen);
        return s;
    }

    function padR(str, width) {
        while (str.length < width) str = str + ' ';
        return str;
    }

    function padF(num, width, decimals) {
        var s = num.toFixed(decimals);
        while (s.length < width) s = ' ' + s;
        return s;
    }

    function chargeToMol(charge) {
        if (charge === 0) return 0;
        if (charge === 1) return 3;
        if (charge === 2) return 2;
        if (charge === 3) return 1;
        if (charge === -1) return 5;
        if (charge === -2) return 6;
        if (charge === -3) return 7;
        return 0;
    }

    function timestamp() {
        var d = new Date();
        return pad(d.getMonth() + 1, 2).replace(/ /g, '0') +
               pad(d.getDate(), 2).replace(/ /g, '0') +
               pad(d.getFullYear() % 100, 2).replace(/ /g, '0') +
               pad(d.getHours(), 2).replace(/ /g, '0') +
               pad(d.getMinutes(), 2).replace(/ /g, '0');
    }

    global.MolfileWriter = {
        write: write, writeSDF: writeSDF, writeRXN: writeRXN,
        canWriteV2000: canWriteV2000,
        writeRGfile: writeRGfile,
        // Smirks.js kekulises a copy before rewriting it, so a pattern that
        // changes a bond order inside an aromatic ring has real bond orders
        // to change. Same perfect matching the molfile writers use.
        kekuleOrders: kekuleOrders,
        writeRXNFromDrawing: function(mol, v3000) { return writeRXN(mol, v3000, true); }
    };

})(typeof window !== 'undefined' ? window : this);
