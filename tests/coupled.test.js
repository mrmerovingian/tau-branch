'use strict';
const {test} = require('node:test');
const assert = require('node:assert/strict');
const field = require('../assets/coupled.js');
global.window={};
require('../assets/coupled-data.js');
const series = window.coupledData;
delete global.window;

test('Оба знака и часы прибора воспроизводят показания Python для всей серии',()=>{
  assert.equal(series.length,68);
  for(const row of series) {
    assert.equal(row.trace.length,129);
    for(const [time,key] of [[.031024,'Y_early'],[.05,'Y_late'],[row.t_center,'Y_center']]){
      const plus=field(row.trace,time,1), minus=field(row.trace,time,0);
      assert.ok(Math.abs(plus-row[key])<2e-11);
      assert.equal(plus,-minus);
    }
    assert.equal(field(row.trace,0),0);
    for(let i=1;i<=600;i++) assert.ok(field(row.trace,i/10000)>0);
  }
});
test('Одинаковое время чтения и одинаковый порог для всех 68 расчётов',()=>{
  const count=t=>series.filter(s=>field(s.trace,t)>.4).length;
  assert.equal(count(.031024),65);
  assert.equal(count(.05),68);
  const ok=Array.from({length:601},(_,i)=>i).filter(i=>count(i/10000)===68);
  assert.deepEqual(ok,Array.from({length:175},(_,i)=>358+i));
  assert.equal(new Set(series.map(r=>r.dose)).size,34);
  for (const duration of [.04,.08]) {
    const group=series.filter(r=>r.duration===duration);
    assert.equal(group.length,34);
    assert.ok(group.every((r,i)=>i===0 || r.dose>group[i-1].dose));
  }
});
