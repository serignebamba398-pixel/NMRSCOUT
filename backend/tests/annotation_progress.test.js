const test = require('node:test');
const assert = require('node:assert/strict');
const { normalizeProgressPercent } = require('../services/annotationService');

test('annotation progress treats fractional values as percentages, not fractions', () => {
  assert.equal(normalizeProgressPercent(0.7, 0), 0.7);
  assert.equal(normalizeProgressPercent(70, 0), 70);
});

test('annotation progress stays monotone and within 0-100', () => {
  assert.equal(normalizeProgressPercent(0.7, 1), 1);
  assert.equal(normalizeProgressPercent(25.5, 20), 25.5);
  assert.equal(normalizeProgressPercent(20, 25.5), 25.5);
  assert.equal(normalizeProgressPercent(120, 25.5), 100);
  assert.equal(normalizeProgressPercent(-1, 0), 0);
  assert.equal(normalizeProgressPercent('invalid', 0), null);
});
