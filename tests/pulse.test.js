'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const {bounds}=require('../assets/pulse.js');
global.window={};
require('../assets/pulse-data.js');
const d=window.pulseData;
delete global.window;
test('Decoder and the full range of the two controls',()=>{
  for(let m=0;m<=50;m++)for(let e=0;e<=50;e++){
    const b=bounds(m/100,e/100);
    const separated=167*(100-m)-100*e>9500 && 283*m+100*e<9500;
    assert.equal(b.status,m===50?'same':separated?'split':'open');
  }
  const b=bounds(.2,.35);
  assert.equal(b.lower.toFixed(3),'0.986');assert.equal(b.upper.toFixed(3),'0.916');
});
test('Profiles at the receiver and equal mixtures',()=>{
  const [x,y]=[0,1].map(i=>d['pulse-profile'].filter(p=>p.bit===i));
  assert.equal(x[128].a,.035);assert.equal(y[128].a,.035);
  assert.ok(x[128].kappa_tan>2.15e-9 && y[128].kappa_tan===0);
  const [a,b]=d.pulse.filter(r=>r.noise===.5);
  assert.equal(a.signal,b.signal);
  for(const r of d.pulse)assert.ok(!r.mass || r.rho_min_radius<0);
});
test('Density controls near the minimum and the unperturbed value',()=>{
  for(const mass of [0,5e-13,1e-12]){
    const p=d['pulse-density'].filter(r=>r.mass===mass);
    assert.equal(p.length,201);assert.equal(p[100].t,0);
    assert.ok(p[0].rho>0&&p[200].rho>0);
    assert.ok(Math.abs(p[100].rho+.966104*mass)<2e-18);
  }
});
test('The positive-curvature control needs calibration',()=>{
  const [a,b]=d.positive.filter(r=>r.n===4&&r.noise===0);
  assert.ok(a.kappa_tan>8e-7 && b.kappa_tan>8e-7);
  assert.ok(a.contrast>2.15e-9 && b.contrast===0);
  assert.ok(d.positive.every(r=>r.rho_surface_t0>0));
});
