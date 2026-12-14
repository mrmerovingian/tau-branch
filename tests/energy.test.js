'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const {decBounds}=require('../assets/energy.js');
test('DEC readout for all slider positions',()=>{
  let cases=0;
  for(let m=0;m<=50;++m)for(let t=0;t<=20;++t){
    const {lower,upper,status}=decBounds(m,t);
    assert.ok(Math.abs(lower-(5.9*(1-m/100)-t/10))<2e-15);
    assert.ok(Math.abs(upper-(.08*m+t/10))<2e-15);
    if(m<=20&&t<=10) assert.equal(status,'split');
    if(status==='split')assert.ok(lower>3 && upper<3);
    if(status==='open')assert.ok(lower<=3 || upper>=3);
    assert.equal(status==='same',m===50);
    cases++;
  }
  assert.equal(cases,1071);
  assert.equal(decBounds(25,10).status,'open');
  assert.deepEqual(decBounds(20,10),{lower:3.72,upper:2.6,status:'split'});
});
test('Values used by the 0.17 charts',()=>{
  const vm=require('node:vm'),fs=require('node:fs'),window={};
  vm.runInNewContext(fs.readFileSync(require.resolve('../assets/energy-data.js'),'utf8'),{window});
  const d=window.energyData,rows=d['dec-profile'];
  assert.equal(rows[128].a,.035);assert.equal(rows[345].deficit,0);
  assert.ok(Math.abs(rows[128].deficit*1e15-6.77234462)<1e-8);
  assert.ok(rows.every(p=>p.deficit>=0 && p.deficit*1e15<11));
  assert.equal(d['dec-field'][120].eta,0);
  assert.equal(d['dec-background'][120].eta,0);
  const samples=d['nec-window'].filter(p=>p.kind==='point');
  assert.equal(samples.length,13);
  assert.ok(samples[4].gap_upper<0&&samples[5].gap_lower>0);
});
