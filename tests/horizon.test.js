'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {geometry, tail, bounds} = require('../assets/horizon.js');

function near(x,y) {
  assert.ok(Math.abs(x-y)<=Math.abs(y)*1e-10, x+' ≠ '+y);
}
test('Геометрия с обратным влиянием и степенной поток совпадают с таблицей Python',()=>{
  const [header,...lines]=readFileSync(resolve(__dirname,'../data/stability.csv'),'utf8').trim().split('\n');
  assert.equal(lines.length,8);
  for (const line of lines) {
    const values=line.split(',').map(Number);
    const r=Object.fromEntries(header.split(',').map((k,i)=>[k,values[i]]));
    const geo=geometry(r.alpha);
    for (const key of ['e','inner','outer','g']) near(geo[key],r[key]);
    near(geo.energy,r.energy_i);
    near(geo.innerShift,r.inner_shift);
    near(geo.bounceShift,r.bounce_shift);
    near(geo.eta,r.eta_inner);
    near(geo.etaOuter,r.eta_outer);
    near(geo.meet,r.eta_meet);
    near(geo.stress,r.stress_max_bound);
    near(geo.field,r.detector_lower);
    near(tail(geo.g,'power').crossing,r.power_crossing);
    assert.equal(+bounds(r.alpha,1e-7,.01).fits,r.inside_window);
  }
  assert.throws(()=>geometry(.01),RangeError);
});
test('Знак записи не влияет на геометрию, рост энергии смещает корни и повышает 2g',()=>{
  let prev=geometry(0);
  for (let i=0;i<=80;i++) {
    const a=10**(-8+i/20), geo=geometry(a);
    assert.deepEqual(geo,geometry(-a));
    assert.ok(geo.inner < prev.inner && geo.outer > prev.outer && geo.g > prev.g);
    assert.ok(geo.eta < geo.etaOuter && geo.etaOuter < geo.meet && geo.meet < .88);
    prev=geo;
  }
});
test('Критический показатель для плотности вдвое больше показателя интегрируемости',()=>{
  const {g}=geometry(1e-6);
  for(const [sigma,finite,integrable] of [[0,false,false],[g,false,false],[1.5*g,false,true],[2*g,true,true],[3*g,true,true]]){
    const f=tail(g,'exp',sigma);
    assert.equal(f.bounded,finite);
    assert.equal(f.integrable,integrable);
    if (finite) assert.equal(f.crossing,null);
    else assert.ok(Math.abs(f.logB(f.crossing))<1e-11);
  }
  assert.equal(tail(g,'exp',2*g).logB(1e10),-10);
  assert.equal(tail(g,'none').logB(1000),-Infinity);
  for(let p=1;p<=10;p+=.5) {
    const f=tail(g,'power',0,p);
    assert.equal(f.bounded,false);
    assert.ok(Math.abs(f.logB(f.crossing))<1e-11);
    assert.ok(f.logB(1e6)>1e4);
  }
});
test('Нижняя граница открыта, верхняя включена. При большом шуме интервал пуст',()=>{
  const w=bounds(1e-6,1e-7,.01);
  assert.ok(w.fits && !w.empty);
  assert.ok(!bounds(w.lower,1e-7,.01).fits);
  assert.ok(bounds(w.upper,1e-7,.01).fits);
  assert.ok(bounds(1e-6,5e-7,.01).empty);
  assert.ok(!bounds(1e-6,1e-7,.001).fits);
});
