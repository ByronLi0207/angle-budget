'use strict';

// The inputs are the singular-value sums produced by scripts/reproduce.R.
function riskTerms(row, k, floor) {
  const high = (row.p - (row.p - k) * floor) / k;
  return {
    high,
    aligned: floor * row.total + (high - floor) * row.strong,
    gain: (high - floor) * (row.weak - row.strong),
  };
}

function rotationMass(degrees) {
  return Math.sin(degrees * Math.PI / 180) ** 2;
}

function riskAt(terms, degrees) {
  return terms.aligned + terms.gain * rotationMass(degrees);
}

function crossingAngle(terms, target, cap = 90) {
  if (target <= terms.aligned) return 0;
  const bound = riskAt(terms, cap);
  if (terms.gain === 0 || cap === 0 || target > bound) return null;
  if (target === bound) return cap;
  const requiredMass = Math.min(1, (target - terms.aligned) / terms.gain);
  return Math.min(cap, Math.asin(Math.sqrt(requiredMass)) * 180 / Math.PI);
}

function targetCrossing(terms, multiplier, cap) {
  const target = multiplier * terms.aligned;
  if (!Number.isFinite(target) || multiplier < 0) return { kind: 'invalid', degrees: null };
  if (target <= terms.aligned) return { kind: 'baseline', target, degrees: 0 };
  const degrees = crossingAngle(terms, target, cap);
  if (degrees !== null) return { kind: 'reachable', target, degrees };
  const fullRangeAngle = crossingAngle(terms, target);
  return fullRangeAngle === null
    ? { kind: 'unreachable', target, degrees: null }
    : { kind: 'beyond-cap', target, degrees: null, fullRangeAngle };
}

function doublingProfile(terms, cap) {
  const doubling = crossingAngle(terms, 2 * terms.aligned);
  const endDegrees = doubling === null ? cap : Math.min(cap, doubling);
  const values = Array.from({ length: 65 }, (_, i) => {
    const degrees = endDegrees * (i / 64);
    return { degrees, risk: riskAt(terms, degrees) };
  });
  return { doubling, endDegrees, values };
}

const kernel = Object.freeze({ riskTerms, rotationMass, riskAt, crossingAngle, targetCrossing, doublingProfile });
if (typeof module === 'object' && module.exports) {
  module.exports = kernel;
} else {
  globalThis.AngleBudgetRisk = kernel;
}
