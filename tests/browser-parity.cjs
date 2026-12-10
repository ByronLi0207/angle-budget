'use strict';

const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const path = require('node:path');
const { pathToFileURL } = require('node:url');
const { riskTerms, riskAt, crossingAngle, targetCrossing, doublingProfile } = require('../docs/risk.js');
require('../docs/data.js');

const data = globalThis.AngleBudgetData;
const rowsByWidth = new Map(data.designs.map(row => [row.p, row]));
const fixturePath = path.join(__dirname, '../validation/browser-fixtures.csv');
const [header, ...lines] = readFileSync(fixturePath, 'utf8')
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

const explorerCap = 24;
const defaultProfile = doublingProfile(defaultTerms, explorerCap);
assert.ok(Math.abs(defaultProfile.endDegrees - data.focal.doubling_deg) < 1e-10);
assert.ok(Math.abs(defaultProfile.values[0].risk - data.focal.aligned) < 1e-10);
assert.ok(Math.abs(defaultProfile.values.at(-1).risk - 2 * data.focal.aligned) < 1e-9);
const higherFloorProfile = doublingProfile(riskTerms(focal, data.k, 0.02), explorerCap);
assert.ok(higherFloorProfile.doubling > data.focal.doubling_deg);
assert.equal(higherFloorProfile.endDegrees, higherFloorProfile.doubling);
const beyondCapTerms = riskTerms(focal, data.k, 0.8);
const cappedProfile = doublingProfile(beyondCapTerms, explorerCap);
assert.ok(cappedProfile.doubling > explorerCap);
assert.equal(cappedProfile.endDegrees, explorerCap);
const flatProfile = doublingProfile(flat, explorerCap);
assert.equal(flatProfile.doubling, null);
assert.equal(flatProfile.endDegrees, explorerCap);
assert.ok(flatProfile.values.every(point => point.risk === flatProfile.values[0].risk));

for (const multiplier of [0, 0.5, 1]) {
  assert.deepEqual(targetCrossing(defaultTerms, multiplier, explorerCap), {
    kind: 'baseline', target: multiplier * defaultTerms.aligned, degrees: 0,
  });
}
const beyondCap = targetCrossing(beyondCapTerms, 2, explorerCap);
assert.equal(beyondCap.kind, 'beyond-cap');
assert.equal(beyondCap.degrees, null);
assert.ok(beyondCap.fullRangeAngle > explorerCap);
assert.equal(targetCrossing(flat, 2, explorerCap).kind, 'unreachable');
assert.equal(targetCrossing(defaultTerms, 2, explorerCap).kind, 'reachable');
assert.equal(targetCrossing(defaultTerms, -1, explorerCap).kind, 'invalid');
assert.equal(targetCrossing(defaultTerms, NaN, explorerCap).kind, 'invalid');

const demoPath = path.join(__dirname, '../docs/index.html');
const demoHtml = readFileSync(demoPath, 'utf8');
const readmeLink = demoHtml.match(/<a href="([^"]+)">README<\/a>/);
assert.ok(readmeLink, 'Offline demo includes a README example link');
assert.equal(new URL(readmeLink[1], pathToFileURL(demoPath)).href,
  'https://github.com/ByronLi0207/angle-budget/blob/main/README.md#assess-a-held-out-feature-file',
  'Offline demo README example link opens the rendered GitHub section');
assert.match(readFileSync(path.join(__dirname, '../README.md'), 'utf8'),
  /^## Assess a held-out feature file$/m, 'README example heading matches the demo link');
const bikeCaseLink = demoHtml.match(/<a href="([^"]+)">Bike Sharing case<\/a>/);
assert.ok(bikeCaseLink && bikeCaseLink.index < demoHtml.indexOf('id="interactive-figure"'),
  'Demo links to the Bike Sharing case above the figures');
assert.equal(new URL(bikeCaseLink[1], pathToFileURL(demoPath)).href,
  'https://github.com/ByronLi0207/angle-budget/blob/main/docs/case-bike-sharing.md');
assert.match(demoHtml, /<details id="width-comparison" hidden>\s*<summary id="figure-title">/,
  'The model width comparison starts collapsed and has a summary');

const report = [
  `Static browser kernel vs base R: ${cases.length} fixtures passed.`,
  inverseCounts,
  `Maximum relative risk error: ${maxRiskError.toExponential(6)}.`,
  `Maximum absolute angle error: ${maxAngleError.toExponential(6)} degrees.`,
  'Focal values, exact cap equality, zero cap, and flat spectrum passed.',
  'Doubling profiles and target states passed.',
  'Offline demo README example link passed.',
  'Bike Sharing case link and collapsed width comparison passed.',
].join('\n') + '\n';
process.stdout.write(report);
