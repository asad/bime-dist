/**
 * Smirks.js — reaction SMARTS and SMIRKS: read, write, match and apply
 *
 * Copyright (c) 2026 BioInception PVT LTD
 * Algorithm Copyright (c) 2026 Syed Asad Rahman
 * Licensed under the Apache License, Version 2.0 — see LICENSE.txt
 *
 * A reaction SMARTS is "reactants>agents>products", each side an ordinary
 * SMARTS pattern. When its atoms carry map numbers that say which product
 * atom each reactant atom becomes, it is a SMIRKS — a transform:
 *
 *   C=C>>CC                              a reaction SMARTS: matching only
 *   [C:1]=[C:2]>>[C:1][C:2]              a SMIRKS: hydrogenate a double bond
 *   [C:1][Cl]>>[C:1][OH]                 replace a chloride with a hydroxyl
 *
 *   Smirks.parse(str)              read a pattern, with its errors
 *   Smirks.write(template)         write it back out
 *   Smirks.match(mol, str)         the reactant side's matches in a molecule
 *   Smirks.apply(mol, str, opts)   the molecules the transform produces
 *   Smirks.matchReaction(rxn, str) whether a mapped reaction follows it
 *
 * What a transform does with each atom:
 *   - an atom the reactant side matched and the product side carries (the
 *     same map number on both sides) stays, and takes the properties the
 *     product side states;
 *   - an atom the reactant side matched that the product side does not
 *     carry is removed, whether or not it has a map number, so a leaving
 *     group written unmapped goes as it should;
 *   - an atom the product side adds is created.
 * Anything the pattern does not match is left exactly as it was.
 *
 * Afterwards the product is settled: stereochemistry the change has made
 * untrue is dropped, and aromaticity is worked out again from the rings
 * that are now there rather than taken from the pattern's word for it.
 *
 * Applying is deterministic: matches are taken in the order the matcher
 * finds them, duplicate products are dropped by canonical SMILES, and the
 * count is bounded (maxProducts, default 100).
 *
 * The agents field is read and written, but neither applying nor matching
 * looks at it: a pattern's agents are not required to be present.
 */
(function(global) {
    'use strict';

    // -----------------------------------------------------------------------
    // Reading
    // -----------------------------------------------------------------------

    // Split a reaction pattern at its top-level '>' signs, never inside a
    // bracket atom or a branch. 'A>>B' gives ['A', '', 'B'].
    function splitArrows(str) {
        var parts = [], bracket = 0, paren = 0, start = 0;
        for (var i = 0; i < str.length; i++) {
            var c = str[i];
            if (c === '[') bracket++;
            else if (c === ']') bracket = Math.max(0, bracket - 1);
            else if (c === '(') paren++;
            else if (c === ')') paren = Math.max(0, paren - 1);
            else if (c === '>' && bracket === 0 && paren === 0) {
                parts.push(str.substring(start, i));
                start = i + 1;
            }
        }
        parts.push(str.substring(start));
        return parts;
    }

    // Map numbers of one side: mapNumber -> query atom id. A number used
    // twice on the same side is an error: it would not say which atom it is.
    function mapIndex(mol, side, errors, ids) {
        var index = {};
        if (!mol) return index;
        var count = ids ? ids.length : mol.atoms.length;
        for (var i = 0; i < count; i++) {
            var a = ids ? mol.getAtom(ids[i]) : mol.atoms[i];
            var n = a.mapNumber || 0;
            if (n <= 0) continue;
            if (index[n] !== undefined) {
                errors.push('Atom map number ' + n + ' is used twice on the ' + side + ' side');
                continue;
            }
            index[n] = a.id;
        }
        return index;
    }

    function unmappedCount(mol) {
        if (!mol) return 0;
        var n = 0;
        for (var i = 0; i < mol.atoms.length; i++) {
            if (!(mol.atoms[i].mapNumber > 0)) n++;
        }
        return n;
    }

    function parseSide(text, side, errors) {
        if (!text || !text.trim()) return null;
        if (typeof SmartsParser === 'undefined') {
            errors.push('SmartsParser is not loaded');
            return null;
        }
        if (/\[[^\[\]$]*@/.test(text)) {
            errors.push('Tetrahedral stereo is not supported on the ' + side + ' side');
            return null;
        }
        var mol = SmartsParser.parse(text);
        if (!mol) {
            errors.push('The ' + side + ' side could not be read: ' + text);
            return null;
        }
        var own = mol.parseErrors || [];
        for (var i = 0; i < own.length; i++) {
            errors.push('In the ' + side + ' side: ' + own[i]);
        }
        return mol;
    }

    /**
     * Read a reaction SMARTS / SMIRKS string.
     * @param {string} str
     * @returns {Object} { reactants, agents, products, rMap, pMap, errors,
     *                     hasTransform }
     */
    function parse(str) {
        var t = {
            reactants: null, agents: null, products: null,
            rMap: {}, pMap: {}, errors: [], hasTransform: false,
            source: typeof str === 'string' ? str : ''
        };
        if (typeof str !== 'string' || !str.trim()) {
            t.errors.push('An empty reaction pattern');
            return t;
        }
        var fields = splitArrows(str.trim());
        if (fields.length !== 3) {
            t.errors.push('A reaction pattern is reactants>>products or ' +
                'reactants>agents>products');
            return t;
        }
        t.reactants = parseSide(fields[0], 'reactant', t.errors);
        t.agents    = parseSide(fields[1], 'agent', t.errors);
        t.products  = parseSide(fields[2], 'product', t.errors);
        if (!t.reactants) t.errors.push('The reaction pattern has no reactant side');
        t.rMap = mapIndex(t.reactants, 'reactant', t.errors);
        t.pMap = mapIndex(t.products, 'product', t.errors);

        // A transform needs at least one map number on both sides: that is
        // what says which reactant atom each product atom came from.
        for (var n in t.rMap) {
            if (t.pMap[n] !== undefined) { t.hasTransform = true; break; }
        }
        return t;
    }

    // A template from parse(), or an error saying it is not one.
    function asTemplate(str) {
        if (typeof str === 'string') return parse(str);
        if (str && str.errors && str.rMap && str.pMap) return str;
        return { reactants: null, agents: null, products: null, rMap: {}, pMap: {},
                 hasTransform: false, source: '',
                 errors: ['Give a pattern string, or a template from Smirks.parse'] };
    }

    /**
     * Write a template back to a reaction SMARTS string.
     * @param {Object} t — a template from parse()
     * @returns {string}
     */
    function write(t) {
        if (!t) return '';
        if (typeof SmartsWriter === 'undefined') return t.source || '';
        function side(mol) {
            return (mol && mol.atoms.length) ? SmartsWriter.write(mol) : '';
        }
        return side(t.reactants) + '>' + side(t.agents) + '>' + side(t.products);
    }

    // -----------------------------------------------------------------------
    // Copying molecules, keeping track of which atom became which
    // -----------------------------------------------------------------------

    // Copying follows Atom.prototype.clone and Bond.prototype.clone exactly,
    // so the two cannot drift apart: clone() makes the copy, and every field
    // but the identity is carried onto the atom the molecule registered.
    function copyAtomInto(out, src) {
        var proto = src.clone();
        var a = out.addAtom(proto.symbol, proto.x, proto.y);
        for (var key in proto) {
            if (!proto.hasOwnProperty(key) || key === 'id') continue;
            a[key] = proto[key];
        }
        a.selected = false;
        a.highlighted = false;
        return a;
    }

    function copyBondInto(out, src, id1, id2, idMap) {
        if (id1 === undefined || id2 === undefined) return null;
        var proto = src.clone();
        var b = out.addBond(id1, id2, proto.type);
        if (!b) return null;
        for (var key in proto) {
            if (!proto.hasOwnProperty(key)) continue;
            if (key === 'id' || key === 'atom1' || key === 'atom2') continue;
            b[key] = proto[key];
        }
        b.selected = false;
        b.highlighted = false;
        // A position-variation bond lists the atoms its substituent may sit
        // on. Those ids must be the copy's, never the original's.
        if (b.endpoints && b.endpoints.length && idMap) {
            b.endpoints = b.endpoints.map(function(id) {
                return (idMap[id] !== undefined) ? idMap[id] : id;
            });
        }
        return b;
    }

    function copyMoleculeFields(out, src) {
        out.program = src.program;
        out.comment = src.comment;
        out.rgroupLogic = JSON.parse(JSON.stringify(src.rgroupLogic || {}));
        out.notes = (src.notes || []).map(function(n) {
            return { id: n.id, x: n.x, y: n.y, text: n.text };
        });
    }

    // A copy of a molecule, with idMap (old id -> new id) so a match found
    // on the original can be followed into the copy.
    function copyWithMap(src) {
        var out = new Molecule();
        copyMoleculeFields(out, src);
        var idMap = {};
        for (var i = 0; i < src.atoms.length; i++) {
            idMap[src.atoms[i].id] = copyAtomInto(out, src.atoms[i]).id;
        }
        for (var j = 0; j < src.bonds.length; j++) {
            var b = src.bonds[j];
            copyBondInto(out, b, idMap[b.atom1], idMap[b.atom2], idMap);
        }
        return { mol: out, idMap: idMap };
    }

    // Just the given atoms of a molecule, and the bonds between them, as a
    // molecule of their own. backMap goes from the copy back to the source.
    function subMolecule(src, atomIds) {
        var wanted = {};
        for (var i = 0; i < atomIds.length; i++) wanted[atomIds[i]] = true;
        var out = new Molecule();
        var idMap = {}, backMap = {};
        for (var j = 0; j < src.atoms.length; j++) {
            var a = src.atoms[j];
            if (!wanted[a.id]) continue;
            var na = copyAtomInto(out, a);
            idMap[a.id] = na.id;
            backMap[na.id] = a.id;
        }
        for (var k = 0; k < src.bonds.length; k++) {
            var b = src.bonds[k];
            if (!wanted[b.atom1] || !wanted[b.atom2]) continue;
            copyBondInto(out, b, idMap[b.atom1], idMap[b.atom2], idMap);
        }
        return { mol: out, idMap: idMap, backMap: backMap };
    }

    // -----------------------------------------------------------------------
    // What a product-side query atom says about the atom it produces
    // -----------------------------------------------------------------------

    // The value of the first plainly stated (not negated) constraint of a
    // type, or undefined when the pattern does not mention it. Only what a
    // pattern states is applied; everything else is inherited unchanged.
    function stated(atom, type) {
        var cs = atom.queryConstraints || [];
        for (var i = 0; i < cs.length; i++) {
            if (cs[i].type === type && !cs[i].negate) {
                return cs[i].value !== undefined ? cs[i].value : true;
            }
        }
        return undefined;
    }

    function productSymbol(qa) {
        var sym = qa.symbol;
        if (!sym || sym === '*') return '';
        return sym;
    }

    // Apply a product-side atom's stated properties to a real atom. The
    // aromatic flag set here only steers the bond handling that follows;
    // settle() works the final aromaticity out from the rings themselves.
    //
    // Hydrogens are decided later, in settle(): a count the pattern states is
    // used as written, and otherwise the atom keeps the count it had unless
    // the rewrite really changed it. Clearing it here would strip the N-H
    // from every pyrrole-type ring, whose hydrogen the valence model cannot
    // work out again (Molecule.AROMATIC_VALENCE holds the pyridine value).
    function applyProductProps(atom, qa, opts, changed) {
        if (!atom) return;
        var sym = productSymbol(qa);
        if (sym && sym !== atom.symbol) {
            atom.symbol = sym;
            if (changed) changed[atom.id] = true;
        }

        var charge = stated(qa, 'charge');
        if (charge !== undefined && charge !== atom.charge) {
            atom.charge = charge;
            if (changed) changed[atom.id] = true;
        }

        var isotope = stated(qa, 'isotope');
        if (isotope !== undefined) atom.isotope = isotope;

        if (stated(qa, 'aromatic') !== undefined) atom.aromatic = true;
        else if (stated(qa, 'aliphatic') !== undefined) atom.aromatic = false;
        else if (sym) atom.aromatic = !!qa.aromatic;

        var h = stated(qa, 'hCount');
        if (h !== undefined) atom.hydrogens = h;

        if (opts && opts.mapNumbers && qa.mapNumber > 0) atom.mapNumber = qa.mapNumber;
    }

    // What a product-side bond asks for.
    //   order     the order to set, or 0 to leave a bond that is already
    //             there exactly as it is
    //   fresh     the order to give the bond when it has to be made, or 0
    //             when the pattern does not say enough to make one
    //   aromatic  mark both ends aromatic
    //
    // A bond written ':' , or written bare between two aromatic atoms, is
    // left at the order it has: an aromatic ring drawn in Kekule form keeps
    // its alternating bonds instead of being flattened to all single.
    function productBondAsk(qb, arom1, arom2) {
        switch (qb.queryType || 'default') {
            case 'single':
                return { order: Molecule.BOND_SINGLE, fresh: Molecule.BOND_SINGLE, aromatic: false };
            case 'double':
                return { order: Molecule.BOND_DOUBLE, fresh: Molecule.BOND_DOUBLE, aromatic: false };
            case 'triple':
                return { order: Molecule.BOND_TRIPLE, fresh: Molecule.BOND_TRIPLE, aromatic: false };
            case 'aromatic':
                return { order: 0, fresh: Molecule.BOND_SINGLE, aromatic: true };
            case 'default':
                if (arom1 && arom2) {
                    return { order: 0, fresh: Molecule.BOND_SINGLE, aromatic: false };
                }
                return { order: Molecule.BOND_SINGLE, fresh: Molecule.BOND_SINGLE, aromatic: false };
            default:
                // 'any', or a negated kind: enough to keep a bond, never
                // enough to make one.
                return { order: 0, fresh: 0, aromatic: false };
        }
    }

    // -----------------------------------------------------------------------
    // Matching
    // -----------------------------------------------------------------------

    /**
     * The reactant side's matches in a molecule.
     * @param {Molecule} target
     * @param {string|Object} str — a pattern or a template from parse()
     * @returns {Array} atom mappings, query atom id -> target atom id
     */
    function match(target, str) {
        var t = asTemplate(str);
        if (t.errors.length || !t.reactants) return [];
        if (typeof SmartsMatch === 'undefined') return [];
        return SmartsMatch.match(target, t.reactants);
    }

    /**
     * Whether a molecule holds the reactant side at all.
     */
    function hasMatch(target, str) {
        var t = asTemplate(str);
        if (t.errors.length || !t.reactants) return false;
        if (typeof SmartsMatch === 'undefined') return false;
        return SmartsMatch.hasMatch(target, t.reactants);
    }

    // -----------------------------------------------------------------------
    // Applying a transform
    // -----------------------------------------------------------------------

    function bondKeyOf(a, b) {
        return (a < b) ? (a + ':' + b) : (b + ':' + a);
    }

    // The map-number pairs the product side joins with a bond.
    function productBondIndex(t) {
        var index = {};
        if (!t.products) return index;
        for (var i = 0; i < t.products.bonds.length; i++) {
            var b = t.products.bonds[i];
            var a1 = t.products.getAtom(b.atom1), a2 = t.products.getAtom(b.atom2);
            if (!a1 || !a2) continue;
            if (a1.mapNumber > 0 && a2.mapNumber > 0) {
                index[bondKeyOf(a1.mapNumber, a2.mapNumber)] = b;
            }
        }
        return index;
    }

    /** A disconnected query can also match neighbours. A new bond must be absent at the site. */
    function newBondPairs(t, added) {
        var pairs = [];
        if (!t.products) return pairs;
        for (var i = 0; i < t.products.bonds.length; i++) {
            var bond = t.products.bonds[i];
            var from = t.rMap[t.products.getAtom(bond.atom1).mapNumber];
            var to = t.rMap[t.products.getAtom(bond.atom2).mapNumber];
            if (from === undefined || to === undefined) {
                if (added) added.push([bond.atom1, bond.atom2]);
            } else if (!t.reactants.getBondBetween(from, to)) {
                pairs.push([from, to]);
            }
        }
        return pairs;
    }

    function alreadyBonded(mol, mapping, pairs) {
        for (var i = 0; i < pairs.length; i++) {
            if (mol.getBondBetween(mapping[pairs[i][0]], mapping[pairs[i][1]])) return true;
        }
        return false;
    }

    function hasDoubleBond(mol, atomId) {
        var bonds = mol.getBondsOfAtom(atomId);
        for (var i = 0; i < bonds.length; i++) {
            if (bonds[i].type === Molecule.BOND_DOUBLE) return true;
        }
        return false;
    }

    // Kekulise the copy before rewriting it. An aromatic ring held as all
    // single bonds plus flags gives a pattern no bond order to change, so a
    // dearomatising pattern could only assert a ring that is not there.
    // false means no clean alternating assignment was found, which is the
    // signal to refuse a rewrite that reaches into such a ring.
    function kekulise(mol) {
        // Without the writer there is nothing to kekulise with, which is the
        // same position as a ring that will not alternate: safe to read,
        // refused to rewrite.
        if (typeof MolfileWriter === 'undefined' || !MolfileWriter.kekuleOrders) return false;
        var orders;
        try { orders = MolfileWriter.kekuleOrders(mol) || {}; } catch (e) { return false; }
        var clean = true;
        for (var id in orders) {
            if (orders[id] !== Molecule.BOND_DOUBLE) { clean = false; continue; }
            var b = mol.getBond(parseInt(id, 10));
            if (b) b.type = Molecule.BOND_DOUBLE;
        }
        return clean;
    }

    // An atom the rewrite has left carrying more bonds than its element can:
    // the hydrogen count clamps at zero, so an impossible valence would
    // otherwise go out unremarked. Uses the same table as the H count.
    function valenceFault(mol, atom) {
        var vals = Molecule.STANDARD_VALENCES && Molecule.STANDARD_VALENCES[atom.symbol];
        if (!vals || !vals.length) return '';
        var h = (atom.hydrogens >= 0) ? atom.hydrogens : mol.calcHydrogens(atom.id);
        var used = mol.bondOrderSum(atom.id) + h;
        // A positive charge on a main-group atom makes room for one more
        // bond (ammonium, oxonium); a negative one does not take any away.
        var allowed = vals[vals.length - 1] + (atom.charge > 0 ? atom.charge : 0);
        if (used > allowed) {
            return atom.symbol + ' is left with ' + used + ' bonds counting hydrogens, ' +
                'more than the ' + allowed + ' it can carry';
        }
        return '';
    }

    // After the edit: settle the hydrogens, drop the stereochemistry the
    // change has made untrue, and work the aromaticity out again rather than
    // take the pattern's word for it — a pattern cannot make a ring aromatic
    // that is not one, nor break one that still is.
    function settle(mol, info) {
        for (var k = 0; k < mol.bonds.length; k++) {
            var b = mol.bonds[k];
            if (info.changedBonds[b.id]) {
                b.stereo = 0;
                b.stereoKind = '';
                b.cipLabel = '';
            }
            // An E/Z label says nothing about a bond that is not double.
            if (b.cipLabel && b.type !== Molecule.BOND_DOUBLE) b.cipLabel = '';
            // A single bond's / or \ only means something beside a double
            // bond. Where one still stands the mark is load-bearing for its
            // geometry, so it goes only when none is left at either end.
            if (b.stereoKind === 'directional' && b.type === Molecule.BOND_SINGLE &&
                !hasDoubleBond(mol, b.atom1) && !hasDoubleBond(mol, b.atom2)) {
                b.stereo = 0;
                b.stereoKind = '';
            }
        }

        var arom = (Molecule.perceiveAromaticity ? Molecule.perceiveAromaticity(mol) : null) || {};
        for (var i = 0; i < mol.atoms.length; i++) {
            var a = mol.atoms[i];
            a.aromatic = !!arom[a.id];
            if (!info.touched[a.id]) continue;

            // An R/S label says nothing once the pattern has changed the atom.
            a.cipLabel = '';
            // A parity is written against the order the neighbours sit in.
            // Making or breaking a bond here reorders them, and the shift
            // depends on where the old bond sat, so the parity no longer
            // means anything: undefined is right, a guess is not.
            if (info.bondChangedAtoms[a.id]) a.chirality = '';

            // Hydrogens: a stated count stands as written; an atom the
            // rewrite really changed works its count out again; an atom it
            // only passed over keeps the count it came with, which is what
            // holds the N-H on a pyrrole-type ring.
            if (!info.statedH[a.id] &&
                (info.changedAtoms[a.id] || info.bondChangedAtoms[a.id])) {
                a.hydrogens = -1;
            }
        }
    }

    // Work one match of the reactant side into a product molecule.
    function transform(target, t, mapping, opts) {
        var copy = copyWithMap(target);
        var mol = copy.mol;
        var info = { touched: {}, changedBonds: {}, changedAtoms: {},
                     bondChangedAtoms: {}, statedH: {} };

        // Where each mapped reactant atom went in the copy.
        var site = {};
        for (var n in t.rMap) {
            var tid = mapping[t.rMap[n]];
            if (tid === undefined) return { error: 'The match is missing atom map number ' + n };
            site[n] = copy.idMap[tid];
        }

        // Give the pattern real bond orders to work on before it starts. When
        // no alternating form can be found, the ring keeps its flag form:
        // that is still fine to read from, and only a pattern that goes on to
        // change a bond there is refused, at the end.
        var wasAromatic = {};
        for (var wa = 0; wa < mol.atoms.length; wa++) {
            if (mol.atoms[wa].aromatic) wasAromatic[mol.atoms[wa].id] = true;
        }
        var kekuleOk = kekulise(mol);

        // Every atom the reactant side matched that the product side does
        // not carry is removed, with its bonds — including an atom with no
        // map number, since a leaving group is as often written unmapped.
        for (var r = 0; r < t.reactants.atoms.length; r++) {
            var ra = t.reactants.atoms[r];
            var rm = ra.mapNumber || 0;
            if (rm > 0 && t.pMap[rm] !== undefined) continue;
            var goneId = copy.idMap[mapping[ra.id]];
            if (goneId !== undefined && mol.getAtom(goneId)) {
                // The neighbours lose a bond, so their own neighbour order
                // changes with it.
                var left = mol.getNeighbors(goneId);
                for (var ln = 0; ln < left.length; ln++) {
                    info.bondChangedAtoms[left[ln]] = true;
                    info.touched[left[ln]] = true;
                }
                mol.removeAtom(goneId);
            }
            if (rm > 0) delete site[rm];
        }

        // Removing a bond can take a lone position-variation atom with it,
        // so see what is still standing before going on.
        for (var s in site) {
            if (!mol.getAtom(site[s])) delete site[s];
        }

        // Bonds the product side does not keep are broken.
        var pBonds = productBondIndex(t);
        for (var i = 0; i < t.reactants.bonds.length; i++) {
            var rb = t.reactants.bonds[i];
            var ra1 = t.reactants.getAtom(rb.atom1), ra2 = t.reactants.getAtom(rb.atom2);
            if (!ra1 || !ra2) continue;
            var m1 = ra1.mapNumber, m2 = ra2.mapNumber;
            if (!(m1 > 0) || !(m2 > 0)) continue;           // an end has gone already
            if (site[m1] === undefined || site[m2] === undefined) continue;
            if (pBonds[bondKeyOf(m1, m2)]) continue;        // kept
            var old = mol.getBondBetween(site[m1], site[m2]);
            if (old) {
                info.bondChangedAtoms[site[m1]] = true;
                info.bondChangedAtoms[site[m2]] = true;
                mol.removeBond(old.id);
            }
        }

        // Check again: breaking a bond can also strand an atom.
        for (var s2 in site) {
            if (!mol.getAtom(site[s2])) delete site[s2];
        }

        var fresh = {};
        if (t.products) {
            // New atoms are placed in the target's frame, not the pattern's:
            // shift the pattern by the average offset of the atoms that stay.
            var dx = 0, dy = 0, anchors = 0;
            for (var a3 in site) {
                var pq3 = (t.pMap[a3] !== undefined) ? t.products.getAtom(t.pMap[a3]) : null;
                var ta3 = mol.getAtom(site[a3]);
                if (pq3 && ta3) { dx += ta3.x - pq3.x; dy += ta3.y - pq3.y; anchors++; }
            }
            if (anchors) { dx /= anchors; dy /= anchors; } else { dx = 0; dy = 0; }

            for (var j = 0; j < t.products.atoms.length; j++) {
                var pa = t.products.atoms[j];
                var pm = pa.mapNumber || 0;
                if (pm > 0 && site[pm] !== undefined) continue;   // already there
                var sym = productSymbol(pa);
                if (!sym) {
                    return { error: 'The product side adds an atom with no element: ' +
                        'give it a symbol, as in [OH] or C' };
                }
                var na = mol.addAtom(sym, pa.x + dx, pa.y + dy);
                applyProductProps(na, pa, opts, info.changedAtoms);
                if (stated(pa, 'hCount') !== undefined) info.statedH[na.id] = true;
                fresh[pa.id] = na.id;
                info.touched[na.id] = true;
                info.changedAtoms[na.id] = true;
                if (pm > 0) site[pm] = na.id;
            }

            // The atoms that stay keep their place and take the product
            // side's stated properties.
            for (var k = 0; k < t.products.atoms.length; k++) {
                var pk = t.products.atoms[k];
                if (fresh[pk.id] !== undefined) continue;
                if (!(pk.mapNumber > 0) || site[pk.mapNumber] === undefined) continue;
                applyProductProps(mol.getAtom(site[pk.mapNumber]), pk, opts, info.changedAtoms);
                if (stated(pk, 'hCount') !== undefined) info.statedH[site[pk.mapNumber]] = true;
                info.touched[site[pk.mapNumber]] = true;
            }

            // The product side's bonds: set the ones that are there, make
            // the ones that are not.
            for (var b2 = 0; b2 < t.products.bonds.length; b2++) {
                var pb = t.products.bonds[b2];
                var pa1 = t.products.getAtom(pb.atom1), pa2 = t.products.getAtom(pb.atom2);
                if (!pa1 || !pa2) continue;
                var id1 = (fresh[pa1.id] !== undefined) ? fresh[pa1.id] : site[pa1.mapNumber];
                var id2 = (fresh[pa2.id] !== undefined) ? fresh[pa2.id] : site[pa2.mapNumber];
                if (id1 === undefined || id2 === undefined) continue;
                var at1 = mol.getAtom(id1), at2 = mol.getAtom(id2);
                if (!at1 || !at2) continue;
                var ask = productBondAsk(pb, at1.aromatic, at2.aromatic);
                var existing = mol.getBondBetween(id1, id2);
                if (existing) {
                    if (ask.order && existing.type !== ask.order) {
                        existing.type = ask.order;
                        info.changedBonds[existing.id] = true;
                        info.bondChangedAtoms[id1] = true;
                        info.bondChangedAtoms[id2] = true;
                    }
                } else {
                    if (!ask.fresh) {
                        return { error: 'The product side asks for a new bond of an ' +
                            'unstated kind between map numbers ' + pa1.mapNumber +
                            ' and ' + pa2.mapNumber };
                    }
                    var made = mol.addBond(id1, id2, ask.fresh);
                    if (made) {
                        info.changedBonds[made.id] = true;
                        info.bondChangedAtoms[id1] = true;
                        info.bondChangedAtoms[id2] = true;
                    }
                }
                if (ask.aromatic) {
                    at1.aromatic = true;
                    at2.aromatic = true;
                }
            }
        }

        // A ring with no alternating form has no real bond orders to work
        // on, so a pattern that reaches into one is refused rather than
        // half-applied. Taking an atom's aromaticity away counts as reaching
        // in even when no bond order moved: in flag form the whole of the
        // ring's bonding is carried by the flags.
        if (!kekuleOk) {
            for (var bc in info.bondChangedAtoms) {
                if (wasAromatic[bc]) {
                    return { error: 'This aromatic ring has no plain alternating form, ' +
                        'so a pattern cannot change the bonds inside it' };
                }
            }
            for (var tc in info.touched) {
                var tca = mol.getAtom(parseInt(tc, 10));
                if (tca && !!wasAromatic[tc] !== !!tca.aromatic) {
                    return { error: 'This aromatic ring has no plain alternating form, ' +
                        'so a pattern cannot change the aromaticity of its atoms' };
                }
            }
        }

        if (opts.mapNumbers) {
            var errors = [];
            mapIndex(mol, 'product', errors);
            if (errors.length) return { error: errors[0] };
        }
        settle(mol, info);

        // Refuse a product the rewrite has left impossible rather than hand
        // it back: only the atoms the pattern touched are judged, so a fault
        // that came in with the molecule is left where it was.
        for (var v in info.touched) {
            var va = mol.getAtom(parseInt(v, 10));
            if (!va) continue;
            var fault = valenceFault(mol, va);
            if (fault) return { error: 'The pattern leaves an impossible structure: ' + fault };
        }
        return { mol: mol, site: site };
    }

    // A product's identity, for dropping duplicates. Canonical SMILES when
    // the writer is loaded; otherwise every product is kept.
    function productKey(mol) {
        if (typeof SmilesWriter === 'undefined' || !SmilesWriter.write) return '';
        try { return SmilesWriter.write(mol) || ''; } catch (e) { return ''; }
    }

    function clampCount(value, fallback, max) {
        var n = parseInt(value, 10);
        if (!isFinite(n) || n < 1) return fallback;
        return Math.min(n, max);
    }

    /**
     * Apply a transform to a molecule.
     * @param {Molecule} target
     * @param {string|Object} str — a SMIRKS, or a template from parse()
     * @param {Object} opts — maxProducts (default 100, at most 1000),
     *                        mapNumbers (stamp the pattern's map numbers on
     *                        the product, default false)
     * @returns {Object} { products: [Molecule], matches, truncated, errors }
     */
    function apply(target, str, opts) {
        opts = opts || {};
        var out = { products: [], matches: 0, truncated: false, errors: [] };
        var t = asTemplate(str);
        if (t.errors.length) { out.errors = t.errors.slice(); return out; }
        if (!target || !target.atoms.length) {
            out.errors.push('No molecule to work on');
            return out;
        }
        if (target.reactionArrow) {
            out.errors.push('This is a reaction, not a molecule: apply a pattern to a ' +
                'single structure, or use matchReaction to check a reaction against it');
            return out;
        }
        if (!t.reactants || !t.reactants.atoms.length) {
            out.errors.push('The pattern has no reactant side to match');
            return out;
        }
        if (!t.hasTransform) {
            out.errors.push('Applying a pattern needs atom map numbers on both ' +
                'sides, as in [C:1]=[C:2]>>[C:1][C:2]');
            return out;
        }
        if (typeof SmartsMatch === 'undefined' || !SmartsMatch.matchWithStatus) {
            out.errors.push('SmartsMatch is not loaded');
            return out;
        }

        var maxProducts = clampCount(opts.maxProducts, 100, 1000);
        var search = SmartsMatch.matchWithStatus(target, t.reactants);
        var mappings = search.mappings;
        out.matches = mappings.length;

        var pairs = newBondPairs(t);
        var seen = {};
        for (var i = 0; i < mappings.length && out.products.length < maxProducts; i++) {
            if (alreadyBonded(target, mappings[i], pairs)) continue;
            var res = transform(target, t, mappings[i], opts);
            if (res.error) {
                if (out.errors.indexOf(res.error) < 0) out.errors.push(res.error);
                continue;
            }
            var key = productKey(res.mol);
            if (key) {
                if (seen[key]) continue;
                seen[key] = true;
            }
            out.products.push(res.mol);
        }
        out.truncated = search.truncated || i < mappings.length;
        return out;
    }

    // -----------------------------------------------------------------------
    // Does a mapped reaction follow a pattern?
    // -----------------------------------------------------------------------

    function flattenIds(groups) {
        var ids = [];
        for (var i = 0; i < groups.length; i++) {
            for (var j = 0; j < groups[i].length; j++) ids.push(groups[i][j]);
        }
        return ids;
    }

    // Check one reactant-side match against the product side, following the
    // reaction's own atom mapping from each reactant atom to its product
    // atom. Returns the atom correspondence, or null when it does not hold.
    function checkProductSide(rxn, t, mapping, rSub, pSub, byAam, pMatches) {
        // Follow the reaction's own mapping from each shared atom on the
        // reactant side to the atom it becomes on the product side.
        var site = {}, pinned = {};
        for (var n in t.rMap) {
            if (t.pMap[n] === undefined) continue;        // the pattern drops it
            var subId = mapping[t.rMap[n]];
            if (subId === undefined) return null;
            var rxnId = rSub.backMap[subId];
            var rAtom = rxn.getAtom(rxnId);
            if (!rAtom || !(rAtom.mapNumber > 0)) return null;
            var pRxnId = byAam[rAtom.mapNumber];
            if (pRxnId === undefined) return null;        // the atom is in no product
            site[n] = { reactant: rxnId, product: pRxnId,
                        reactantMap: rAtom.mapNumber, productMap: rAtom.mapNumber };
            pinned[t.pMap[n]] = pSub.idMap[pRxnId];
        }
        if (!Object.keys(site).length) return null;

        // An atom the pattern drops must really be gone from the products.
        for (var g in t.rMap) {
            if (t.pMap[g] !== undefined) continue;
            var gSubId = mapping[t.rMap[g]];
            if (gSubId === undefined) return null;
            var gAtom = rxn.getAtom(rSub.backMap[gSubId]);
            if (!gAtom || !(gAtom.mapNumber > 0)) return null;
            if (byAam[gAtom.mapNumber] !== undefined) return null;   // still there
        }

        // The whole product side must sit on the products, with the shared
        // atoms exactly where the reaction's mapping puts them. Matching the
        // product pattern entire is what makes a bond it forms, or an atom it
        // adds, count: checking only the shared atoms would pass a reaction
        // in which nothing was made at all.
        var agreed = false;
        for (var m = 0; m < pMatches.length && !agreed; m++) {
            agreed = true;
            for (var q in pinned) {
                if (pMatches[m][q] !== pinned[q]) { agreed = false; break; }
            }
        }
        if (!agreed) return null;

        // Every bond the pattern breaks must really be gone.
        var pBonds = productBondIndex(t);
        for (var i = 0; i < t.reactants.bonds.length; i++) {
            var rb = t.reactants.bonds[i];
            var ra1 = t.reactants.getAtom(rb.atom1), ra2 = t.reactants.getAtom(rb.atom2);
            if (!ra1 || !ra2) continue;
            var m1 = ra1.mapNumber, m2 = ra2.mapNumber;
            if (!(m1 > 0) || !(m2 > 0)) continue;
            if (pBonds[bondKeyOf(m1, m2)]) continue;
            if (!site[m1] || !site[m2]) continue;
            if (pSub.mol.getBondBetween(pSub.idMap[site[m1].product],
                                        pSub.idMap[site[m2].product])) {
                return null;
            }
        }
        return site;
    }

    /**
     * Whether an atom-mapped reaction follows a pattern.
     *
     * Each reactant pattern atom needs a map number. The result is keyed by
     * pattern labels and gives both editor atom ids and reaction map numbers.
     *
     * @param {Molecule} rxn — a reaction with an arrow and atom map numbers
     * @param {string|Object} str — a SMIRKS, or a template from parse()
     * @param {Object} opts — maxTries (reactant matches to try, default 1000)
     * @returns {Object} { matched, atoms, reason, tried, truncated, errors }
     */
    function matchReaction(rxn, str, opts) {
        opts = opts || {};
        var out = { matched: false, atoms: null, reason: '', tried: 0,
                    truncated: false, errors: [] };
        var t = asTemplate(str);
        if (t.errors.length) {
            out.errors = t.errors.slice();
            out.reason = 'the reaction pattern could not be read';
            return out;
        }
        if (typeof SmartsMatch === 'undefined' || !SmartsMatch.matchWithStatus) {
            out.reason = 'SmartsMatch is not loaded';
            return out;
        }
        if (!rxn || !rxn.reactionArrow) {
            out.reason = 'this is not a reaction';
            return out;
        }
        if (!t.reactants || !t.reactants.atoms.length ||
            !t.products || !t.products.atoms.length) {
            out.reason = 'the pattern needs both a reactant and a product side';
            return out;
        }
        if (!t.hasTransform) {
            out.reason = 'the pattern has no atom map numbers shared by both sides';
            return out;
        }
        // Every reactant-side atom needs a map number: without one it could
        // not be followed to the products, so nothing would say whether the
        // pattern's own leaving group had gone. Product-side atoms may be
        // unmapped — the whole product pattern is matched, which covers them.
        if (unmappedCount(t.reactants)) {
            out.reason = 'every atom on the reactant side of the pattern needs a map ' +
                'number to check a reaction against it';
            return out;
        }

        var sides = rxn.reactionSides();
        var rIds = flattenIds(sides.reactants), pIds = flattenIds(sides.products);
        if (!rIds.length || !pIds.length) {
            out.reason = 'the reaction has no reactants or no products';
            return out;
        }

        var byAam = mapIndex(rxn, 'product', out.errors, pIds);
        var reactantIds = mapIndex(rxn, 'reactant', out.errors, rIds);
        if (out.errors.length) {
            out.reason = out.errors[0];
            return out;
        }
        if (!Object.keys(byAam).length) {
            out.reason = 'the reaction has no atom mapping';
            return out;
        }

        var rSub = subMolecule(rxn, rIds);
        var pSub = subMolecule(rxn, pIds);
        var reactants = SmartsMatch.matchWithStatus(rSub.mol, t.reactants, parseInt(opts.maxTries, 10));
        var mappings = reactants.mappings;
        if (!mappings.length) {
            out.reason = 'the reactant side does not match';
            return out;
        }
        // The product side's own matches do not depend on which reactant
        // match is being tried, so they are found once.
        var products = SmartsMatch.matchWithStatus(pSub.mol, t.products);
        var pMatches = products.mappings;
        if (!pMatches.length) {
            out.reason = 'the product side does not match';
            return out;
        }

        var added = [];
        var pairs = newBondPairs(t, added);
        // A product-only pattern atom can still have a recorded reactant
        // counterpart. Do not count an existing bond to it as newly made.
        if (added.length) {
            pMatches = pMatches.filter(function(mapping) {
                for (var i = 0; i < added.length; i++) {
                    var from = reactantIds[pSub.mol.getAtom(mapping[added[i][0]]).mapNumber];
                    var to = reactantIds[pSub.mol.getAtom(mapping[added[i][1]]).mapNumber];
                    if (from !== undefined && to !== undefined && rxn.getBondBetween(from, to)) return false;
                }
                return true;
            });
        }
        var checkedProducts = false;
        for (var m = 0; m < mappings.length; m++) {
            out.tried = m + 1;
            if (alreadyBonded(rSub.mol, mappings[m], pairs)) continue;
            checkedProducts = true;
            var site = checkProductSide(rxn, t, mappings[m], rSub, pSub, byAam, pMatches);
            if (site) {
                out.matched = true;
                out.atoms = site;
                return out;
            }
        }
        // A negative answer must be told apart from a search cut short.
        out.truncated = reactants.truncated || (checkedProducts && products.truncated);
        out.reason = out.truncated
            ? 'the ' + (reactants.truncated ? 'reactant' : 'product') + ' match limit was reached'
            : 'the product side does not follow the pattern';
        return out;
    }

    // -----------------------------------------------------------------------
    // Exports
    // -----------------------------------------------------------------------

    global.Smirks = {
        parse: parse,
        write: write,
        match: match,
        hasMatch: hasMatch,
        apply: apply,
        matchReaction: matchReaction,
        splitArrows: splitArrows
    };

})(typeof window !== 'undefined' ? window : this);
