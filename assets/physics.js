/* Dimensionless quantities unless SI or Gyr is indicated explicitly. */
(function (root) {
  'use strict';
  const G = 6.67430e-11, c = 299792458, Mpc = 3.0856775814913673e22;
  const secondsPerGyr = 31557600e9;

  function slice(x, w = 0, corrected = true) {
    if (!(w > -1) || !Number.isFinite(x)) throw new RangeError('Проверьте x и w');
    if (!corrected && x >= 0) return null;
    const d = (corrected ? 1 : 0) + x * x;
    const b = 1 / (3 * (1 + w));
    return {a: Math.pow(d, b), rho: 1 / d, h: 2 * b * x / d};
  }

  // Composite Simpson rule. u = sqrt(a) removes the early-time singular form.
  function age(z, H0 = 67.4, matter = 0.315, radiation = 0.000092) {
    const vacuum = 1 - matter - radiation;
    const n = 1024, step = 1 / (Math.sqrt(1 + z) * n);
    let sum = 0;
    for (let j = 1; j <= n; j++) {
      const u = step * j;
      const y = 2 * u ** 3 / Math.sqrt(radiation + matter * u * u + vacuum * u ** 8);
      sum += (j === n ? 1 : j % 2 ? 4 : 2) * y;
    }
    return sum * step * Mpc / (3 * H0 * 1000 * secondsPerGyr);
  }

  const schwarzschild = mass => 2 * G * mass / (c * c);
  const criticalMass = radius => radius * c * c / (2 * G);

  function lineage(bits, p, mu, channel = true, generations = 6) {
    if (!Number.isInteger(bits) || bits < 1 || !(p >= 0 && p <= 1 && mu >= 0)) {
      throw new RangeError('Проверьте параметры передачи');
    }
    const q = channel ? Math.exp(bits * Math.log1p(-p)) : 0;
    const m = mu * q, survival = [1], common = [1];
    for (let n = 0; n < generations; ++n) {
      survival.push(-Math.expm1(-m * survival[n]));
      common.push(-q * Math.expm1(-mu * common[n]));
    }
    return {q, m, survival, common};
  }

  const physics = {slice, age, schwarzschild, criticalMass, lineage};
  if (typeof module === 'object' && module.exports) module.exports = physics;
  else root.Tau = physics;
})(globalThis);
