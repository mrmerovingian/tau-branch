'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
global.window={};
require('../assets/branch-data.js');
const data=window.branchData, w=data.branch[0];
delete global.window;

test('Reference paths across the bounce and all 201 slider positions',()=>{
  const rows=data['flight-scan'];
  assert.equal(rows.length,201);
  for(const [i,r] of rows.entries()){
    assert.ok(Math.abs(r.entry-2.1-.0005*i)<1e-10);
    assert.equal(r.before,+(r.eta_hit<w.end));
    assert.equal(r.isolated,+(r.eta_hit>w.start));
    if(i)assert.ok(r.eta_hit<rows[i-1].eta_hit);
  }
  for(const b of [0,1]){
    const path=data['flight-path'].filter(p=>p.bit===b);
    const launch=rows[b?100:140];
    assert.equal(launch.entry,data.flight[b].entry);
    assert.ok(launch.before && launch.isolated && launch.eta_entry < -w.eta_plus);
    assert.equal(path.length,241);
    assert.ok(Math.abs(path[0].a-1)<1e-9 && path.at(-1).a<1e-9);
    assert.equal(path.at(-1).eta,launch.eta_hit);
    path.slice(1).forEach((r,i)=>assert.ok(r.eta>path[i].eta && r.a<path[i].a));
  }
});

test('The default receiver threshold separates the certified intervals',()=>{
  const [a,b]=data['fixed-clock'].filter(r=>r.quantity.endsWith('_proper'));
  assert.ok(a.upper+.025<3.715 && b.lower-.025>3.715);
  assert.ok(a.upper+.05>3.715 && b.lower-.05<3.715);
  const box=Object.fromEntries(data['branch-bounds'].map(r=>[r.quantity,r]));
  const [x,y]=data['fixed-clock'].filter(r=>r.quantity.endsWith('_arrival'));
  assert.ok(box.box_future.upper-1<x.lower && y.upper<1+box.box_eta_h.lower);
});

test('Two profiles have opposite expansion differences at the same radius',()=>{
  const [a,b]=[-1,1].map(sign=>data.shell.filter(r=>r.sign===sign && r.A>=4));
  assert.equal(a.length,101);
  for(const [i,r] of a.entries()){
    assert.equal(r.A,b[i].A);assert.equal(r.radius,b[i].radius);
    assert.ok(r.shear<0 && b[i].shear>0);
    if(i>=60 && i<=80){
      assert.ok(r.eta>w.begin && r.eta<w.finish);
      assert.ok(Math.min(-r.shear,b[i].shear)>7.6e-5);
    }
  }
});
