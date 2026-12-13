'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const {receiver,readWindow}=require('../assets/receiver.js');
const classify=require('../assets/tails.js');
global.window={};
require('../assets/tails-data.js');
const cases=window.tailsData;
delete global.window;

test('Два порога и отдельная проверка движения поверхности',()=>{
  assert.equal(cases.length,27);
  for(const energy of [.00001,.0001,.001]){
    const group=cases.filter(r=>r.energy===energy);
    assert.deepEqual(group.map(r=>r.k),[-4,-8,.75,1,1.5,2,4,6,8]);
    for(const r of group){
      const result=classify(r);
      assert.equal(result.jump==='Расходится',r.k<=1);
      assert.equal(result.density==='Расходится',r.k<2);
      assert.equal(result.density==='Конечна',r.k===2);
      assert.equal(result.valid,r.k>=4);
      assert.equal(r.path.length,193);
      assert.equal(r.path.at(-1)[1],r.I_end);
      assert.equal(r.path.at(-1)[2],r.ratio_end);
      assert.equal(r.path.at(-1)[3],r.gamma_end);
      if(r.k<=1)assert.ok(r.exit_x>0);
      if(r.k===1.5)assert.equal(r.exit_x>0,energy===.001);
      if(!result.valid)assert.equal(r.arrival,undefined);
    }
  }
});

test('Девять пар записей при бесконечной длительности излучения',()=>{
  for(const r of cases.filter(r=>r.wave.length)){
    assert.equal(r.wave.length,3361);
    assert.ok(r.wave.every(p=>p[1]===-p[2]));
    for(const bit of ['0','1']){
      const {start,end}=readWindow(r.wave,bit);
      assert.ok(end-start>.0186);
      for(let phase=0;phase<100;phase++){
        const {hit}=receiver(r.wave,bit,phase);
        assert.ok(hit && hit[0]<=end && (2*Number(bit)-1)*hit[1]>.5);
      }
    }
  }
});
