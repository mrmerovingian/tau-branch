// Усреднённая модель, единицы R_b = c = 1. Аналитические оценки в notes/stability.md.
const Horizon = (() => {
  'use strict';
  const k = 2.13, delta = .04, pulseIntegral = 3.026461769298335;
  const D = 8*Math.PI/(3*k*delta**4)*(13/6*21.1**2 + 4/3*2.18*507);
  const eMax = 1e-5;
  const m = delta*2.4*k/2 * (3/32+2*eMax/24+14*eMax/384+4*eMax**2/384);
  const margin = 1-m/(1-m);
  function root(f, a, b) {
    const lo=f(a), hi=f(b);
    if (lo===0) return a;
    if (hi===0) return b;
    if (!(lo*hi<0)) throw new RangeError('Корень не разделён');
    const up = lo<0;
    for (let j=0; j<54; j++) {
      const t = (a+b)/2;
      if ((f(t)<0)===up) a=t;
      else b=t;
    }
    return (a+b)/2;
  }
  const base = root(y=>1-k/y+k/y**4, 1, 1.58);

  function geometry(alpha) {
    const e = 8*Math.PI*pulseIntegral*alpha**2/(k*delta);
    if (!(e>=0 && e<=eMax)) throw new RangeError('Вне границ модели');
    const b = root(y=>y**4-y-e, 1, 2);
    const f = y=>1-k*(1/y+e/y**2)*(1-1/y**3-e/y**4);
    const y = root(f, b, 1.58), outer = root(f, 1.58, 2);
    const g = k/2*(4/y**5-1/y**2+e*(10/y**6-2/y**3)+6*e**2/y**7);
    const slope = 1/(y*base)-(y+base)*(y*y+base*base)/(y*base)**4;
    const innerShift = e*(1/y**2-2/y**5-e/y**6)/slope;
    function time(r) {
      const n = 128, dz = Math.sqrt(r-b)/n;
      let sum=0;
      for (let j=0; j<=n; j++) {
        const t=b+(j*dz)**2;
        const weight = j===0 || j===n ? 1 : j%2 ? 4 : 2;
        sum += weight*2*t*t/Math.sqrt(k*(t+e)*((t+b)*(t*t+b*b)-1));
      }
      return sum*dz/3;
    }
    const entry = root(t=>time(t)-.94, b, 4);
    return {e, energy:e/entry, g, inner:y, outer, innerShift,
      bounceShift:e/(b*b*b+b*b+b), eta:time(y), etaOuter:time(outer),
      meet:(1+time(y))/2, stress:D*alpha**2, field:margin*Math.abs(alpha)/4};
  }

  function bounds(alpha, noise, chi) {
    const lower=4*noise/margin, upper=Math.sqrt(chi/D);
    return {lower, upper, fits:alpha>lower && alpha<=upper, empty:lower>=upper};
  }

  // B — асимптотический индикатор, нормированный на выбранный уровень сравнения.
  function tail(g, mode, sigma=.2, power=4) {
    const none=mode==='none', exponential=mode==='exp';
    const bounded=none || (exponential && sigma>=2*g);
    const integrable=none || (exponential && sigma>g);
    const logB=v=>none ? -Infinity : -10 + (exponential ?
      (2*g-sigma)*v : 2*g*v-power*Math.log1p(v/10))/Math.LN10;
    const crossing=bounded ? null : exponential ? 10*Math.LN10/(2*g-sigma)
      : root(logB,0,2000);
    return {bounded, integrable, logB, crossing};
  }
  return {geometry, bounds, tail};
})();
if (typeof module!=='undefined') module.exports=Horizon;
