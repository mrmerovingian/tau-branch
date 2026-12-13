'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const view=require('../assets/proof.js');
global.window={};
require('../assets/proof-data.js');
const data=window.proofData;
delete global.window;

test('Предел чтения для 1000 радиусов и переменного бюджета',()=>{
  assert.equal(data.coherent.length,1000);
  assert.equal(view.success(0),.5);
  for(const [i,row] of data.coherent.entries()){
    assert.equal(row.radius,(i+1)/1000);
    assert.ok(Math.abs(view.success(row.N_max)-row.success_max)<2e-12);
    assert.ok(Math.abs(view.success(row.N_max*row.energy_ratio)-.95)<1e-11);
    assert.ok(view.success(row.N_max*.5)<row.success_max&&row.success_max<.93);
  }
});
test('Приём до границы, пересечение пакета и приём за границей',()=>{
  for(const [x,r] of [[.77,'before'],[.781,'before'],[.782,'split'],[.821,'split'],[.822,'after'],[.88,'after']])
    assert.equal(view.route(x).region,r);
});
test('Два входа, три сетки и пороговый коэффициент',()=>{
  assert.equal(data['long-tail'].length,546);
  const ref=data.transfer.at(-1).lower;
  assert.ok(Math.abs(ref-.0138976654304294)<1e-16);
  for(let v=1000;v<=10000;v+=100){
    const [a,b]=view.pair(data['long-tail'],v);
    assert.ok(a.outer<0&&b.outer>0&&a.ratio<b.ratio&&b.ratio<ref);
  }
  for(const point of view.pair(data['long-tail'],10000))assert.ok(point.ratio/ref>.979);
});
test('Кратность при нулевой добавке и простые корни при положительной',()=>{
  assert.equal(data.degenerate.length,14);
  const [base,...shifted]=data.degenerate;
  assert.equal(base.g_minus,0);
  assert.equal(base.redshift_time,null);
  for(const [i,r] of shifted.entries()){
    assert.ok(Math.abs(Math.log10(r.delta_M)-(i-15))<1e-10);
    assert.ok(r.r_minus<base.r_minus&&r.g_minus>0&&Math.abs(r.g_minus*r.redshift_time-1)<1e-13);
  }
});
