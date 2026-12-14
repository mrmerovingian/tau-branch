'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),vm=require('node:vm');
const {reach,decodeWord}=require('../assets/sky.js');
const window={};
vm.runInNewContext(fs.readFileSync(require.resolve('../assets/sky-data.js'),'utf8'),{window});
const data=window.skyData;
test('Receipt, later joint reach and reference diagram bounds',()=>{
  for(const id of ['A','B']){
    const {center,eta,limit,minimum,disjoint}=reach(id);
    assert.equal(disjoint,id==='B');
    assert.ok(minimum>limit);
    if(disjoint)assert.ok(2*limit<minimum-.2);
    else assert.ok(.95*(1.40-eta-.01)>(center+.086)/2);
  }
});
test('All eight records at 41 instrument settings',()=>{
  for(let i=0;i<8;i++){
    const samples=data.runs.filter(p=>p.bits===3&&p.word===i&&p.n===5120);
    assert.equal(samples.length,3);
    const word=i.toString(2).padStart(3,'0');
    for(let u=0;u<=40;u++){
      const out=decodeWord(samples,u/1000);
      if(u<=28)assert.equal(out,word);
      for(let j=0;j<3;j++){
        assert.equal(out[j],Math.abs(samples[j].phi)*1000>u?word[j]:'?');
      }
    }
  }
});
test('Complete animation, zero-field initial slice and late sign reversal',()=>{
  assert.equal(data.history.length,57);
  for(const [step,scale] of data.history){
    const ring=data.packet.filter(p=>p[0]===step);
    assert.ok(scale>.99);
    assert.equal(ring.length,81);
    assert.equal(ring[0][2],0);
    assert.ok(ring[80][4]>0);
    if(!step)assert.ok(ring.every(p=>p[3]===0));
  }
  for(const r of data.late){
    const k=data.tail.find(v=>v.target==='finite'&&v.term===(r.bit?'minus':'plus'));
    assert.equal(Math.sign(k.lower),Math.sign(k.upper));
    assert.equal(Math.sign(k.lower)===Math.sign(r.coefficient),r.n>2560);
  }
});
