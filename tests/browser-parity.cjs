'use strict';

const assert = require('node:assert/strict');
const { execFileSync } = require('node:child_process');
const { mkdtempSync, readFileSync, rmSync, writeFileSync } = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const { test } = require('node:test');
const { pathToFileURL } = require('node:url');
const { riskTerms, riskAt, crossingAngle, targetCrossing, doublingProfile, spectrumBudget } = require('../docs/risk.js');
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

const own = spectrumBudget([2, 4], 1, 0.5, 3, 30, 9);
assert.equal(own.aligned, 2.8125);
assert.deepEqual(spectrumBudget([4, 2], 1, 0.5, 3, 30, 0), { aligned: 0, worst: 0 });
assert.throws(() => spectrumBudget([4, 0], 1, 0.5, 3, 30, 9), /positive training singular values/);
assert.throws(() => spectrumBudget([4, 2], 2, 0.5, 3, 30, 9), /at least twice/);
assert.throws(() => spectrumBudget([4, 2], 1, 3, 0.5, 30, 9), /leading value/);
assert.throws(() => spectrumBudget([4, 2], 1, 0.5, 3, 91, 9), /between 0 and 90/);
assert.throws(() => spectrumBudget([4, 2], 1, 0.5, 3, 30, -1), /nonnegative training noise variance/);
assert.throws(() => spectrumBudget([4, 1e-300], 1, 0.5, 3, 30, 9), /number range/);

// Synthesized holdout rows give eigenvalues 3 and 0.5 at a 30-degree rotation.
// In two dimensions this holdout attains the risk bound.
const ownDirectory = mkdtempSync(path.join(os.tmpdir(), 'angle-budget-test-'));
try {
  const training = path.join(ownDirectory, 'training.csv');
  const holdout = path.join(ownDirectory, 'holdout.csv');
  const cosine = Math.sqrt(3) / 2;
  const sine = 0.5;
  writeFileSync(training, 'feature_a,feature_b\n4,0\n0,2\n');
  writeFileSync(holdout, `feature_a,feature_b\n${Math.sqrt(6) * cosine},${Math.sqrt(6) * sine}\n${-sine},${cosine}\n`);
  const cli = execFileSync(process.env.R || 'Rscript', ['--vanilla',
    path.join(__dirname, '../scripts/assess-shift.R'), training, holdout, '1', '9', '--details'],
  { encoding: 'utf8' });
  const bound = cli.match(/^empirical_noise_risk_upper=(\S+)$/m);
  assert.ok(bound, 'The R command reports an upper bound');
  checkRisk(own.worst, Number(bound[1]), 'Supplied spectrum vs the R command');
} finally {
  rmSync(ownDirectory, { force: true, recursive: true });
}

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

test('Article navigation omits the Validation link', () => {
  const navigation = demoHtml.match(/<nav\b[^>]*>([\s\S]*?)<\/nav>/);
  assert.ok(navigation, 'The page has article navigation');
  assert.doesNotMatch(navigation[1], /href="#validation"/, 'The Validation paragraph is not a section');
});

test('Demo includes a local favicon', () => {
  const icon = demoHtml.match(/<link rel="icon" href="(favicon\.svg)" type="image\/svg\+xml">/);
  assert.ok(icon, 'The page declares a favicon relative to the demo');
  assert.match(readFileSync(new URL(icon[1], pathToFileURL(demoPath)), 'utf8'), /<svg\b/);
});

const report = [
  `Static browser kernel vs base R: ${cases.length} fixtures passed.`,
  inverseCounts,
  `Maximum relative risk error: ${maxRiskError.toExponential(6)}.`,
  `Maximum absolute angle error: ${maxAngleError.toExponential(6)} degrees.`,
  'Focal values, exact cap equality, zero cap, and flat spectrum passed.',
  'Doubling profiles and target states passed.',
  'Risk for a supplied spectrum matches the R command.',
  'Offline demo README example link passed.',
  'Bike Sharing case link and collapsed width comparison passed.',
].join('\n') + '\n';
process.stdout.write(report);
