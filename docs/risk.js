'use strict';

// The inputs are the singular-value sums produced by scripts/reproduce.R.
function riskTerms(row, k, floor, high = (row.p - (row.p - k) * floor) / k) {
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

function spectrumBudget(singularValues, k, low, high, degrees, noiseVariance) {
  if (singularValues.some(value => !Number.isFinite(value) || value <= 0)) {
    throw new Error('Enter positive training singular values separated by spaces or new lines.');
  }
  if (!Number.isInteger(k) || k < 1 || 2 * k > singularValues.length) {
    throw new Error('Use a whole number of leading directions. Supply at least twice that many training singular values.');
  }
  if (!Number.isFinite(low) || !Number.isFinite(high) || low < 0 || high < low) {
    throw new Error('Use two nonnegative test eigenvalues. The leading value must be at least as large as the other value.');
  }
  if (!Number.isFinite(degrees) || degrees < 0 || degrees > 90) {
    throw new Error('Use an angle cap between 0 and 90 degrees.');
  }
  if (!Number.isFinite(noiseVariance) || noiseVariance < 0) {
    throw new Error('Use a nonnegative training noise variance.');
  }
  const noise = Math.sqrt(noiseVariance);
  const weights = singularValues.map(value => (noise / value) ** 2).sort((a, b) => a - b);
  const sum = values => values.reduce((total, value) => total + value, 0);
  const row = { total: sum(weights), strong: sum(weights.slice(0, k)), weak: sum(weights.slice(-k)) };
  const terms = riskTerms(row, k, low, high);
  if ((noiseVariance > 0 && weights[0] === 0) || !Number.isFinite(riskAt(terms, 90))) {
    throw new Error('The risk is outside the supported number range. Check the units or use the R command.');
  }
  return { aligned: terms.aligned, worst: riskAt(terms, degrees) };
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

const kernel = Object.freeze({ riskTerms, rotationMass, riskAt, crossingAngle, targetCrossing, doublingProfile, spectrumBudget });
if (typeof module === 'object' && module.exports) {
  module.exports = kernel;
} else {
  globalThis.AngleBudgetRisk = kernel;
}
