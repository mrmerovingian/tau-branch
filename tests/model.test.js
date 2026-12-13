'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const tau = require('../assets/physics.js');

function reference(table) {
  const file = resolve(__dirname, '../data', table+'.csv');
  const [titles, ...lines] = readFileSync(file,'utf8').trim().split('\n');
  const headers = titles.split(',');
  return lines.map(line => {
    const row = line.split(',');
    return Object.fromEntries(headers.map((key,i) => [key,Number(row[i])]));
  });
}
function near(a,b,epsilon=2e-11) {
  assert.ok(Math.abs(a-b) <= epsilon*Math.max(1,Math.abs(b)), a+' ≠ '+b);
}

test('Сечения совпадают с независимым интегрированием системы и классическим контролем',()=>{
  const rows=reference('bounce');
  assert.equal(rows.length,603);
  for (const row of rows) {
    const {x,w}=row;
    const {a,rho,h}=tau.slice(x,w);
    near(a,row.A_rk4);
    near(rho,row.r_rk4);
    near(h,row.h_rk4);
    near(rho*a**(3*(1+w)),1);
    assert.equal(Math.sign(h),Math.sign(x));
    const control=tau.slice(x,w,false);
    if (x>=0) assert.equal(control,null);
    else {
      near(control.a,row.A_classical);
      near(control.rho,row.r_classical);
      near(control.h,row.h_classical);
    }
  }
  assert.throws(()=>tau.slice(0,-1),RangeError);
});

test('Возраст по шести опорным эпохам и точное решение для пыли без излучения',()=>{
  for (const row of reference('baseline')) near(tau.age(row.z),row.age_gyr,1e-10);
  const hubbleTime=3.0856775814913673e22/(67400*31557600e9);
  near(tau.age(0,67.4,1,0),2*hubbleTime/3);
});

test('Сферический радиус, обратное преобразование и компактность',()=>{
  for(const row of reference('compact')) {
    const r=tau.schwarzschild(row.M_kg);
    near(r,row.Rs_m);
    near(r/row.R_m,row.compactness);
    near(tau.criticalMass(r),row.M_kg);
  }
});

test('Пуассоновское потомство, две модели ошибок и крайние случаи',()=>{
  for(const row of reference('inheritance')){
    const result=tau.lineage(row.bits,row.p,row.mu);
    near(result.q,row.q);
    near(result.m,row.m);
    near(result.survival[row.n],row.survival);
    assert.ok(Math.abs(result.survival[row.n]-row.mc_survival)<=5*row.mc_se+1e-10);
  }
  for(const row of reference('correlation')){
    const result=tau.lineage(row.bits,row.p,row.mu);
    near(result.common[row.n],row.common);
    assert.ok(Math.abs(result.common[row.n]-row.mc_common)<=5*row.se+1e-10);
  }
  for(const mu of [0,.5,1,2,4]) {
    for (const p of [0,.0005,.001,.003,.5]) {
      const {common,survival}=tau.lineage(1024,p,mu,true,100);
      for (let n=1;n<=100;n++){
        assert.ok(common[n]<=survival[n]+1e-14);
        assert.ok(survival[n]<=survival[n-1]+1e-14);
        assert.ok(common[n]>=0);
      }
    }
  }
  assert.equal(tau.lineage(1024,0,4,false).survival[6],0);
  assert.equal(tau.lineage(1024,.001,0).common[1],0);
  assert.throws(()=>tau.lineage(-1,.01,2),RangeError);
});
