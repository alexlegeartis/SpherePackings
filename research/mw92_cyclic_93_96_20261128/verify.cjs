'use strict';
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const { execFileSync } = require('node:child_process');
const proof = path.join(__dirname, 'verify93.cjs');
const src = path.resolve(__dirname, '../mw92_sections_20261115');
const run = args => JSON.parse(execFileSync(process.execPath, args, { encoding: 'utf8' }));
const depth = run([proof, path.join(src, 'parent_certificate.npz'), path.join(src, 'unitary_sections.json')]);
assert.equal(depth.result, 'PROVED: min squared distance 16, covolume 2*47^7, 93-D lattice');
assert.equal(depth.oddLight.undercuts, 0);
assert.equal(depth.oddWeight20.undercuts, 0);
const transfer = run([path.join(__dirname, 'verify_transfers.cjs'), proof]);
const claims = JSON.parse(fs.readFileSync(path.join(__dirname, 'results.json'), 'utf8'));
assert.deepEqual(depth.model.phaseNumerator.map(String), claims.literal_phase.numerator);
assert.equal(String(depth.model.phaseDenominator), String(claims.literal_phase.denominator));
assert.equal(String(depth.model.phaseSquaredNorm), String(claims.literal_phase.norm_squared));
assert.equal(transfer.codeGlueAndAll46PhaseMultiples, 'PASS');
assert.deepEqual(transfer.rows, claims.rows);
console.log(JSON.stringify({
  status: 'PASS', minimumSquared: 16, independentPhaseMultiples: 46,
  shortOddChecks: [depth.oddLight.checks, depth.oddWeight20.checks],
  rows: claims.rows
}, null, 2));
