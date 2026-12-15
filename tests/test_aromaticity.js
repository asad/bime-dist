/**
 * tests/test_aromaticity.js — Hückel aromaticity regressions through the
 * SmilesParser → Molecule pipeline. Locks in BIME's current policy.
 */
'use strict';

var assert = require('assert');
var shim = require('./shim.js');
shim.loadAll();

var runner = shim.makeRunner('Aromaticity');
var test = runner.test;

console.log('Aromaticity');

test('independent cycles exclude fused perimeters and include disconnected rings', function() {
    [
        ['c1ccc2ccccc2c1', 2, 10], ['C1=CC2=CC=CC=C2C=C1', 2, 10],
        ['C1CC2CCC1C2', 2, 0], ['C1CCC2(CC1)CCCCC2', 2, 0],
        ['C12C3C4C1C5C2C3C45', 5, 0], ['c1ccccc1.C1CCCC1', 2, 6],
        ['C1' + 'C'.repeat(21) + '1', 1, 0]
    ].forEach(function(row) {
        var mol = SmilesParser.parse(row[0]);
        assert.strictEqual(mol.ringCount(), row[1], row[0]);
        assert.strictEqual(Object.keys(Molecule.perceiveAromaticity(mol)).length, row[2], row[0]);
    });
});

function P(smi) { return SmilesParser.parse(smi); }
function aromaticCount(smi) {
    var m = P(smi);
    return m.atoms.filter(function(a) { return a.aromatic; }).length;
}
function totalAtoms(smi) { return P(smi).atoms.length; }

test('benzene → 6 aromatic atoms', function() {
    assert.strictEqual(aromaticCount('c1ccccc1'), 6);
});

test('pyridine → 6 aromatic atoms', function() {
    assert.strictEqual(aromaticCount('c1ccncc1'), 6);
});

test('pyrrole → 5 aromatic atoms (NH lone-pair donates)', function() {
    assert.strictEqual(aromaticCount('c1cc[nH]c1'), 5);
});

test('furan → 5 aromatic atoms', function() {
    assert.strictEqual(aromaticCount('c1ccoc1'), 5);
});

test('thiophene → 5 aromatic atoms', function() {
    assert.strictEqual(aromaticCount('c1ccsc1'), 5);
});

test('tetrazole c1nnn[nH]1 → all 5 aromatic', function() {
    assert.strictEqual(aromaticCount('c1nnn[nH]1'), 5);
});

test('imidazole c1nc[nH]c1 → all 5 aromatic', function() {
    assert.strictEqual(aromaticCount('c1nc[nH]c1'), 5);
});

test('cyclopentadiene C1=CCC=C1 → NOT aromatic (0 aromatic atoms)', function() {
    assert.strictEqual(aromaticCount('C1=CCC=C1'), 0);
});

test('cyclooctatetraene C1=CC=CC=CC=C1 → NOT aromatic (8 atoms, 0 aromatic)', function() {
    var m = P('C1=CC=CC=CC=C1');
    assert.strictEqual(m.atoms.length, 8);
    assert.strictEqual(aromaticCount('C1=CC=CC=CC=C1'), 0);
});

test('naphthalene → 10 atoms, all aromatic', function() {
    assert.strictEqual(totalAtoms('c1ccc2ccccc2c1'), 10);
    assert.strictEqual(aromaticCount('c1ccc2ccccc2c1'), 10);
});

test('indole → 9 atoms, all aromatic', function() {
    assert.strictEqual(totalAtoms('c1ccc2[nH]ccc2c1'), 9);
    assert.strictEqual(aromaticCount('c1ccc2[nH]ccc2c1'), 9);
});

test('cyclohexane C1CCCCC1 → NOT aromatic (0 aromatic)', function() {
    assert.strictEqual(aromaticCount('C1CCCCC1'), 0);
});

function perceivedCount(smi) {
    return Object.keys(Molecule.perceiveAromaticity(P(smi))).length;
}

function checkRing(mol, count, formula, charge) {
    [mol, P(SmilesWriter.write(mol))].forEach(function(m) {
        assert.deepStrictEqual(m.parseErrors, []);
        assert.strictEqual(Object.keys(Molecule.perceiveAromaticity(m)).length, count);
        assert.strictEqual(Molecule.formulaString(m.elementCounts()), formula);
        assert.strictEqual(m.atoms.reduce(function(sum, atom) { return sum + atom.charge; }, 0), charge);
    });
}

test('explicit ring double bonds and lone-pair donors keep their hydrogen counts', function() {
    checkRing(P('c=1ccccc=1'), 6, 'C6H6', 0);
    checkRing(P('c=1ccccn=1'), 6, 'C5H5N', 0);
    checkRing(P('Cn1cccc1'), 5, 'C5H7N', 0);
    checkRing(P('s1cccc1'), 5, 'C4H4S', 0);
});

test('pyrylium and thiopyrylium have six pi electrons', function() {
    checkRing(P('C1=CC=[O+]C=C1'), 6, 'C5H5O', 1);
    checkRing(P('[o+]1ccccc1'), 6, 'C5H5O', 1);
    checkRing(P('[s+]1ccccc1'), 6, 'C5H5S', 1);
    assert.strictEqual(perceivedCount('C[O+]1CCCCC1'), 0);
});

test('an anionic ring nitrogen donates a pair without adding hydrogen', function() {
    checkRing(P('[n-]1cccc1'), 5, 'C4H4N', -1);
    checkRing(P('[N-]1C=CC=C1'), 5, 'C4H4N', -1);
    assert.strictEqual(perceivedCount('n1cccc1'), 0);
    assert.strictEqual(perceivedCount('Cn1ccccc1'), 0);
});

test('charging an aromatic atom preserves the appropriate implicit hydrogens', function() {
    var pyridine = P('n1ccccc1');
    pyridine.atoms[0].charge = 1;
    checkRing(pyridine, 6, 'C5H6N', 1);
    var anion = P('c1cccc1');
    anion.atoms[0].charge = -1;
    checkRing(anion, 5, 'C5H5', -1);
    var tropylium = P('c1cccccc1');
    tropylium.atoms[0].charge = 1;
    checkRing(tropylium, 7, 'C7H7', 1);
    assert.strictEqual(P('[n+]1ccccc1').elementCounts().H, 5);
});

test('fused rings can share a ten-electron perimeter', function() {
    checkRing(P('c1cc2ccccn2c1'), 9, 'C8H7N', 0);
    checkRing(P('C1=CN2C=CC=CC2=C1'), 9, 'C8H7N', 0);
    checkRing(P('O=c1ccnc2n(C)cccc12'), 10, 'C9H8N2O', 0);
    checkRing(P('C1=CC=C2C=CC=C2C=C1'), 10, 'C10H8', 0);
    assert.strictEqual(perceivedCount('c1ccc2CCCCc2c1'), 6);
    assert.strictEqual(perceivedCount('c1ccc2nccc2c1'), 6);
});

// --- Rings with an exocyclic C=O, C=N or C=S ---
// The carbon gives the ring no pi electron; the rest count as usual. So
// 2-pyridone, uracil and coumarin are aromatic (6 electrons per ring), the
// same from Kekule and aromatic input, while quinones, fulvenes and
// barbituric acid are not.
test('Kekule 2-pyridone (O=C1C=CC=CN1) → 6 aromatic atoms', function() {
    assert.strictEqual(perceivedCount('O=C1C=CC=CN1'), 6);
    assert.strictEqual(perceivedCount('O=c1cccc[nH]1'), 6);
});

test('uracil and coumarin rings are aromatic', function() {
    assert.strictEqual(perceivedCount('O=C1C=CNC(=O)N1'), 6);
    assert.strictEqual(perceivedCount('O=C1C=CC2=CC=CC=C2O1'), 10);
});

test('benzoquinone, fulvene and barbituric acid are not aromatic', function() {
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)C=C1'), 0);
    assert.strictEqual(perceivedCount('C=C1C=CC=C1'), 0);
    assert.strictEqual(perceivedCount('O=C1CC(=O)NC(=O)N1'), 0);
});

test('anthraquinone: outer rings aromatic, middle ring not', function() {
    assert.strictEqual(perceivedCount('O=C1c2ccccc2C(=O)c2ccccc21'), 12);
});

test('a C=N into a fused ring: both Kekule forms give the same rings', function() {
    // quinoxaline-5,8-dione: only the pyrazine ring is aromatic
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)C2=NC=CN=C12'), 6);
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)C2=C1N=CC=N2'), 6);
    // phenazine-1,4-dione: the quinone ring is not aromatic
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)c2nc3ccccc3nc12'), 10);
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)C2=NC3=CC=CC=C3N=C12'), 10);
});

test('small rings and imides follow the same electron count', function() {
    // 2 pi electrons: cyclopropenone and squaric acid are aromatic
    assert.strictEqual(perceivedCount('O=C1C=C1'), 3);
    assert.strictEqual(perceivedCount('O=C1C(=O)C(O)=C1O'), 4);
    // 6: cyanuric acid and vinylene carbonate are aromatic
    assert.strictEqual(perceivedCount('O=C1NC(=O)NC(=O)N1'), 6);
    assert.strictEqual(perceivedCount('O=C1OC=CO1'), 5);
    // 4 or sp3 carbons: maleimide and succinimide are not
    assert.strictEqual(perceivedCount('O=C1C=CC(=O)N1'), 0);
    assert.strictEqual(perceivedCount('O=C1CCC(=O)N1'), 0);
});

module.exports = runner.summary;
if (require.main === module) {
    var s = runner.summary();
    console.log('\n' + s.passed + ' passed, ' + s.failed + ' failed');
    process.exit(s.failed > 0 ? 1 : 0);
}
