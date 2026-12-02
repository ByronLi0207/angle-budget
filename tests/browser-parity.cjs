'use strict';

const assert = require('node:assert/strict');
const { readFileSync, writeFileSync } = require('node:fs');
const path = require('node:path');
const { riskTerms, riskAt, crossingAngle } = require('../docs/risk.js');
require('../docs/data.js');

const data = globalThis.AngleBudgetData;
const rowsByWidth = new Map(data.designs.map(row => [row.p, row]));
const filePath = name => path.join(__dirname, '../validation', name);
const [header, ...lines] = readFileSync(filePath('browser-fixtures.csv'), 'utf8')
  .trim().split(/\r?\n/);
const columns = header.split(',');
const cases = lines.map(line => Object.fromEntries(line.split(',').map((value, index) =>
  [columns[index], value === 'NA' ? null : Number(value)])));

assert.ok(cases.length > 0);
let maxRiskError = 0;
let maxAngleError = 0;
let unreachable = 0;
let reachable = 0;
function checkRisk(actual, expected, label) {
  const error = Math.abs(actual - expected) / Math.max(Math.abs(expected), 1e-12);
  assert.ok(error < 1e-12, `${label}: got ${actual}, expected ${expected}`);
  maxRiskError = Math.max(maxRiskError, error);
}
function checkAngle(actual, expected, label) {
  if (expected === null) {
    assert.equal(actual, null, label);
    unreachable++;
    return;
  }
  assert.notEqual(actual, null, label);
  const error = Math.abs(actual - expected);
  assert.ok(error < 5e-7, `${label}: got ${actual}, expected ${expected}`);
  maxAngleError = Math.max(maxAngleError, error);
  reachable++;
}

for (const test of cases) {
  const label = `p=${test.p} floor=${test.low} angle=${test.degrees} cap=${test.max_degrees}`;
  const terms = riskTerms(rowsByWidth.get(test.p), data.k, test.low);
  const target = terms.aligned * test.target_factor;
  checkRisk(terms.aligned, test.aligned, `Aligned ${label}`);
  checkRisk(target, test.target, `Target ${label}`);
  checkRisk(riskAt(terms, test.degrees), test.risk, `Envelope ${label}`);
  checkAngle(crossingAngle(terms, 2 * terms.aligned, test.max_degrees),
    test.doubling_deg, `Doubling ${label}`);
  checkAngle(crossingAngle(terms, target, test.max_degrees), test.target_deg, `Inverse ${label}`);
}
assert.ok(reachable > 0 && unreachable > 0);
const inverseCounts = `Inverse fixture comparisons: ${reachable} reachable, ${unreachable} unreachable.`;

const focal = rowsByWidth.get(data.n);
const defaultTerms = riskTerms(focal, data.k, data.defaultFloor);
checkRisk(defaultTerms.high, data.focal.high, 'High eigenvalue');
checkRisk(riskAt(defaultTerms, data.defaultDegrees), data.focal.risk_5, 'Focal envelope');
checkAngle(crossingAngle(defaultTerms, 2 * defaultTerms.aligned), data.focal.doubling_deg, 'Focal inverse');
for (const cap of [0, 0.001, 5, 24, 90]) {
  assert.equal(crossingAngle(defaultTerms, riskAt(defaultTerms, cap), cap), cap);
}
const flat = riskTerms(focal, data.k, 1);
assert.equal(flat.gain, 0);
assert.equal(riskAt(flat, 90), focal.total);
assert.equal(crossingAngle(flat, 2 * flat.aligned), null);

const report = [
  `Static browser kernel vs base R: ${cases.length} fixtures passed.`,
  inverseCounts,
  `Maximum relative risk error: ${maxRiskError.toExponential(6)}.`,
  `Maximum absolute angle error: ${maxAngleError.toExponential(6)} degrees.`,
  'Focal values, exact cap equality, zero cap, and flat spectrum passed.',
].join('\n') + '\n';
if (process.argv.includes('--report')) writeFileSync(filePath('browser-parity.txt'), report);
process.stdout.write(report);
