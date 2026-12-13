'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const view=require('../assets/weak.js');
global.window={};
require('../assets/weak-data.js');
const data=window.weakData;
delete global.window;

test('Ограничение на луче с исходным хвостом',()=>{
  assert.deepEqual(Object.keys(data.focus),['directed','sheet']);
  for(const [model,v] of [['directed',1480],['sheet',870]]){
    const a=data.focus[model];
    assert.equal(a.length,251);
    assert.equal(300+10*a.findIndex(x=>x<.24),v);
    assert.ok(a.every((x,i)=>x>0&&(!i||x<=a[i-1]*(1+1e-8))));
  }
});
test('36 траекторий и 324 настройки совпадают с расчётом Python',()=>{
  assert.equal(data.cases.length,36);
  for(const c of data.cases){
    assert.equal(view.locate(data.cases,c.model,c.cut,c.beta,c.mode),c);
    assert.equal(c.wave.length,221);
    assert.equal(c.meter.length,9);
    for(const m of c.meter){
      assert.ok(Math.abs(view.filter(c.wave,m.tau,m.duration)/m.mu-1)<1e-10);
      assert.ok(Math.abs(view.error(m.N95,.004)-m.error)<1e-11);
      assert.ok(Math.abs(view.error(m.ideal_N95,.004)-m.ideal_error)<1e-11);
      assert.ok(Math.abs(view.error(m.N95,m.N95)-.05)<1e-13);
      assert.ok(view.error(m.N95,m.N95/10)<.001);
      assert.ok(m.error>.49 && m.TV>0 && m.TV<.02);
    }
  }
});
test('История до сброса не входит в решение о знаке',()=>{
  const y=data.cases[0].wave.map((x,j)=>j<20?1:0);
  assert.equal(view.filter(y,.01,.02),0);
});
