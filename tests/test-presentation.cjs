'use strict';

const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const path = require('node:path');
const { doublingProfile, riskTerms, targetCrossing } = require('../docs/risk.js');
require('../docs/data.js');

const design = globalThis.AngleBudgetData;
const square = design.designs.find(row => row.p === design.n);

const html = readFileSync(path.join(__dirname, '../docs/index.html'), 'utf8');
const readme = readFileSync(path.join(__dirname, '../docs/results.md'), 'utf8');
const readmeMethod = readme.split('## Method')[1].split('## Validation')[0];
const method = html.split('<h2 id="method">')[1].split('</section>')[0];
const limitations = html.split('<h2 id="limitations">')[1].split('</section>')[0];
const checks = [
  ['The README states the retained operator and absolute cutoff', () => {
    assert.match(readmeMethod, /pseudoinverse computed over the retained singular modes/);
    assert.match(readmeMethod, /rank_tolerance/);
    assert.match(readmeMethod, /in singular-value units/);
  }],
  ['The README labels the held-out estimates as Monte Carlo', () => {
    assert.match(readme, /held-out Monte Carlo estimates were [^\n]+for minimum norm and [^\n]+for ridge/);
  }],
  ['The focal view plots the headline doubling with the angle control next to the curve', () => {
    const terms = riskTerms(square, design.k, design.defaultFloor);
    const profile = doublingProfile(terms, 24);
    assert.ok(Math.abs(profile.endDegrees - design.focal.doubling_deg) < 1e-10);
    assert.ok(Math.abs(profile.values[0].risk - design.focal.aligned) < 1e-10);
    assert.ok(Math.abs(profile.values.at(-1).risk - 2 * design.focal.aligned) < 1e-9);
    assert.match(html, /<svg id="angle-profile"/);
    const angleFigure = html.split('id="interactive-figure"')[1].split('</figure>')[0];
    assert.match(angleFigure, /id="angle"[^]*id="angle-profile"/);
    assert.doesNotMatch(angleFigure, /id="(?:floor|jump|chart)"/);
    assert.ok(html.indexOf('id="angle-profile"') < html.indexOf('id="chart"'));
    assert.match(html, /href="#references">References<\/a>/);
  }],
  ['The focal view recomputes the threshold or plots the cap at a different floor', () => {
    const shifted = doublingProfile(riskTerms(square, design.k, 0.02), 24);
    assert.ok(shifted.doubling > design.focal.doubling_deg);
    assert.equal(shifted.endDegrees, shifted.doubling);
    const outside = doublingProfile(riskTerms(square, design.k, 0.8), 24);
    assert.ok(outside.doubling > 24);
    assert.equal(outside.endDegrees, 24);
    const flat = doublingProfile(riskTerms(square, design.k, 1), 24);
    assert.equal(flat.doubling, null);
    assert.equal(flat.endDegrees, 24);
    assert.ok(flat.values.every(point => point.risk === flat.values[0].risk));
  }],
  ['Zero and partial risk targets are already satisfied by the aligned baseline', () => {
    const terms = riskTerms(square, design.k, design.defaultFloor);
    for (const multiplier of [0, 0.5, 1]) {
      assert.deepEqual(targetCrossing(terms, multiplier, 24), {
        kind: 'baseline', target: multiplier * terms.aligned, degrees: 0,
      });
    }
  }],
  ['The target state distinguishes beyond the explorer cap from unreachable', () => {
    const concentrated = riskTerms(square, design.k, design.defaultFloor);
    const beyond = targetCrossing(riskTerms(square, design.k, 0.8), 2, 24);
    assert.equal(beyond.kind, 'beyond-cap');
    assert.equal(beyond.degrees, null);
    assert.ok(beyond.fullRangeAngle > 24);
    assert.equal(targetCrossing(riskTerms(square, design.k, 1), 2, 24).kind, 'unreachable');
    assert.equal(targetCrossing(concentrated, 2, 24).kind, 'reachable');
    assert.equal(targetCrossing(concentrated, -1, 24).kind, 'invalid');
    assert.equal(targetCrossing(concentrated, NaN, 24).kind, 'invalid');
  }],
  ['An unreachable target explanation stays outside the collapsed controls', () => {
    const settings = html.split('id="explorer-settings"')[1].split('</details>')[0];
    assert.doesNotMatch(settings, /id="threshold"/);
    assert.match(html, /<p [^>]*id="threshold"[^>]*role="status"/);
  }],
  ['The article states the retained inverse and its default cutoff', () => {
    assert.match(method, /retained pseudoinverse/i);
    assert.match(method, /\bepsilon\b|[εϵ]/i);
    assert.match(method, /machine precision/i);
    assert.doesNotMatch(method, /<i>X<\/i><sup>\+<\/sup>/);
  }],
  ['The article identifies the focal seed as exploratory', () => {
    assert.match(limitations, /exploratory run/i);
    assert.doesNotMatch(html, /prespecified simulation seed/i);
  }],
];
let failures = 0;
for (const [name, check] of checks) {
  try {
    check();
    console.log('PASS ' + name);
  } catch (error) {
    failures++;
    console.error('FAIL ' + name + '\n' + error.message.split('\n')[0]);
  }
}
process.exitCode = failures > 0 ? 1 : 0;
