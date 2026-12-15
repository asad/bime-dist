/**
 * tests/test_smarts_match.js — SMARTS / subgraph-isomorphism substructure matching regressions.
 */
'use strict';

var assert = require('assert');
var shim = require('./shim.js');
shim.loadAll();

var runner = shim.makeRunner('SMARTS Match');
var test = runner.test;

console.log('SMARTS Match');

function P(smi) { return SmilesParser.parse(smi); }
function Q(sma) { return SmartsParser.parse(sma); }
function nMatches(targetSmi, smarts) {
    return SmartsMatch.match(P(targetSmi), Q(smarts)).length;
}

test('bounded SMARTS distinguishes an exact fit from omitted matches', function() {
    var query = Q('[#6]');
    var exact = SmartsMatch.matchWithStatus(P('CC'), query, 2);
    assert.strictEqual(exact.truncated, false);
    assert.strictEqual(exact.mappings.length, 2);
    var target = P('CCC');
    var partial = SmartsMatch.matchWithStatus(target, query, 2);
    assert.strictEqual(partial.truncated, true);
    assert.deepStrictEqual(partial.mappings, SmartsMatch.match(target, query).slice(0, 2));
});

// --- Element / wildcard ---
test('[#6] on benzene → 6 matches', function() {
    assert.strictEqual(nMatches('c1ccccc1', '[#6]'), 6);
});

test('wildcard [*] on benzene → 6 matches', function() {
    assert.strictEqual(nMatches('c1ccccc1', '[*]'), 6);
});

// --- H count / connectivity ---
test('[OH] on phenol → 1 match (the hydroxyl O)', function() {
    assert.strictEqual(nMatches('c1ccc(O)cc1', '[OH]'), 1);
});

test('[NX3;H2] on ethylamine CCN → 1 match', function() {
    assert.strictEqual(nMatches('CCN', '[NX3;H2]'), 1);
});

// --- Aromaticity ---
test('benzene SMARTS c1ccccc1 on benzene → 12 matches (6 rotations × 2 reflections)', function() {
    // Symmetry-aware count: every benzene admits 12 distinct ordered mappings.
    assert.strictEqual(nMatches('c1ccccc1', 'c1ccccc1'), 12);
});

test('[a] on benzene → 6 matches (every C is aromatic)', function() {
    assert.strictEqual(nMatches('c1ccccc1', '[a]'), 6);
});

test('[A] on benzene → 0 matches (no aliphatic atom)', function() {
    assert.strictEqual(nMatches('c1ccccc1', '[A]'), 0);
});

// --- BUG-H1 regression (v1.8.28): aromatic SMARTS vs a KEKULÉ target ---
// SmartsMatch's old local perceiveAromaticity checked only the ring bond
// to atom (i+1), so it under-counted pi electrons on Kekulé-form rings
// and mis-perceived them as non-aromatic. v1.8.28 unified perception on
// the canonical Molecule.perceiveAromaticity (inspects both ring bonds).
// These assert the SMARTS aromatic primitives now match Kekulé input.
test('[c] on KEKULÉ benzene C1=CC=CC=C1 → 6 matches (BUG-H1 regression)', function() {
    assert.strictEqual(nMatches('C1=CC=CC=C1', '[c]'), 6);
});

test('[a] on KEKULÉ benzene C1=CC=CC=C1 → 6 matches (BUG-H1 regression)', function() {
    assert.strictEqual(nMatches('C1=CC=CC=C1', '[a]'), 6);
});

test('[c] on KEKULÉ pyridine C1=CC=NC=C1 → 5 matches (BUG-H1 regression)', function() {
    // 5 aromatic carbons; the ring N matches [n], not [c].
    assert.strictEqual(nMatches('C1=CC=NC=C1', '[c]'), 5);
});

test('[A] on KEKULÉ benzene C1=CC=CC=C1 → 0 matches (BUG-H1: now correctly aromatic)', function() {
    assert.strictEqual(nMatches('C1=CC=CC=C1', '[A]'), 0);
});

// --- Ring membership ---
test('[R] on cyclohexane → 6 matches', function() {
    assert.strictEqual(nMatches('C1CCCCC1', '[R]'), 6);
});

test('[R] on ethane CC → 0 matches (no ring atoms)', function() {
    assert.strictEqual(nMatches('CC', '[R]'), 0);
});

// --- Recursive SMARTS ---
// [$(*~[#7])] is any atom bonded to a nitrogen: in pyridine, the two ring
// carbons beside N. (Before the bare '*' atom was read, the pattern lost
// its first atom and gave 1.)
test('[$(*~[#7])] on pyridine → 2 matches (the carbons beside N)', function() {
    assert.strictEqual(nMatches('c1ccncc1', '[$(*~[#7])]'), 2);
});

test('bare *, a and A read as wildcard atoms', function() {
    assert.strictEqual(nMatches('CC(=O)O', '*C(*)=O'), 2);
    assert.strictEqual(nMatches('c1ccccc1', 'a1aaaaa1'), 12);
    assert.strictEqual(nMatches('CC=O', 'A=O'), 1);
});

// --- More coverage ---
test('[+1] on [NH4+] → 1 match', function() {
    assert.strictEqual(nMatches('[NH4+]', '[+1]'), 1);
});

test('ring predicates use independent cycles and include macrocycles', function() {
    var macro = 'C1' + 'C'.repeat(21) + '1';
    assert.strictEqual(nMatches(macro, '[R]'), 22);
    assert.strictEqual(nMatches(macro, '[r22]'), 22);
    assert.strictEqual(nMatches('C1CC2CCC1C2', '[R2]'), 3);
    assert.strictEqual(nMatches('c1ccc2ccccc2c1', '[R2]'), 2);
});

test('[r6] on naphthalene → 10 matches', function() {
    assert.strictEqual(nMatches('c1ccc2ccccc2c1', '[r6]'), 10);
});

test('[D2] on benzene → 6 matches (every C has degree 2)', function() {
    assert.strictEqual(nMatches('c1ccccc1', '[D2]'), 6);
});

test('hasMatch returns true for [#6] on benzene', function() {
    assert.strictEqual(SmartsMatch.hasMatch(P('c1ccccc1'), Q('[#6]')), true);
});

test('hasMatch returns false for N in benzene', function() {
    assert.strictEqual(SmartsMatch.hasMatch(P('c1ccccc1'), Q('[#7]')), false);
});

// --- Regression: SmartsParser empty atom-map number [*:] must produce an error ---
// Before the v1.1.3 fix, '[*:]' was silently swallowed (map number = 0, no error).
// After the fix, the parser pushes 'Empty atom map number after ":"' so callers
// know the SMARTS was malformed rather than silently accepting bad input.
test('[*:] (empty map number) produces a parse error — regression for v1.1.3 fix', function() {
    var result = SmartsParser.parse('[*:]');
    // Public API field is `parseErrors` (inner parseFragment returns `errors`,
    // but `SmartsParser.parse` exposes them on `mol.parseErrors`).
    var errs = result.parseErrors || result.errors || [];
    assert.ok(errs.length > 0,
        'Expected at least one parse error for [*:] but got none');
    var hasMapError = errs.some(function(e) {
        return typeof e === 'string' && e.indexOf('map') !== -1;
    });
    assert.ok(hasMapError, 'Expected an error mentioning "map" for [*:], got: ' +
        JSON.stringify(errs));
});

// --- SMARTS written from a drawn molecule ---
// A drawn molecule has no query fields: its SMARTS is its own atoms and
// bonds (aromatic rings perceived), so the pattern finds the molecule.
shim.require_editor('SmartsWriter');
[['C1=CC=CC=C1', 'c1ccccc1'], ['CC=O', 'CC=O'], ['C#N', 'C#N'],
 ['[NH4+]', '[#7;A;+1]'], ['[CH3:1][OH:2]', '[#6;A:1][#8;A:2]']].forEach(function(c) {
    test('drawn ' + c[0] + ' is written as SMARTS ' + c[1] + ' and finds itself', function() {
        var drawn = SmilesParser.parse(c[0]);
        var smarts = SmartsWriter.write(drawn);
        assert.strictEqual(smarts, c[1]);
        assert.ok(nMatches(c[0], smarts) > 0);
    });
});

module.exports = runner.summary;
if (require.main === module) {
    var s = runner.summary();
    console.log('\n' + s.passed + ' passed, ' + s.failed + ' failed');
    process.exit(s.failed > 0 ? 1 : 0);
}
