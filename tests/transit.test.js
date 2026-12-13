'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const {receiver, readWindow} = require('../assets/receiver.js');
global.window = {};
require('../assets/transit-data.js');
const series = window.transitData;
delete global.window;

test('Полная серия, радиальная карта и обе записи', () => {
  assert.equal(series.length, 11);
  for (const dt of [.04, .08]) {
    assert.deepEqual(series.filter(r=>r.duration === dt && r.dose).map(r=>r.dose),
      [.05, .10, .15, .20, .24]);
  }
  for (const r of series) {
    assert.ok(r.b_end>0 && r.critical>r.dose);
    assert.equal(r.path.length, 1025);
    assert.equal(r.wave.length, 2881);
    assert.equal(r.wave[0][0], 0);
    assert.ok(Math.abs(r.path[440][1]-r.bounce_rate)<1e-6);
    assert.equal(r.path.some(p=>p[2]>=0), !!r.dose);
    for(const [,,,,profile] of r.path){
      const [start,hex]=profile.split(':');
      assert.match(hex,/^(?:[0-9a-f]{2})*$/);
      assert.ok(+start>=0 && +start+hex.length/2<=401);
    }
    for (const [i,[t,a,b]] of r.wave.entries()){
      assert.ok(i===0 || t>r.wave[i-1][0]);
      assert.ok(a===-b);
    }
    assert.ok(Math.abs(Math.max(...r.wave.map(p=>Math.abs(p[1])))-r.peak)<1e-9);
  }
});

test('По 100 сдвигов для каждой записи и отсутствие ложного ответа без записи', () => {
  for (const {wave} of series) for (let phase=0;phase<100;phase++){
    assert.equal(receiver(wave,'off',phase).hit,null);
    for (const bit of ['0','1']) {
      const s=2*Number(bit)-1, {hit,samples}=receiver(wave,bit,phase);
      assert.ok(hit && s*hit[1]>.5);
      const forced=samples.findIndex(p=>s*p[1]-.4>.5);
      assert.ok(forced>=0);
      assert.ok(samples.slice(0,forced).every(p=>s*p[1]-.4>-.5));
    }
  }
});

test('При линейной интерполяции интервал уверенного чтения длиннее периода выборки', () => {
  for (const {wave} of series) for(const bit of ['0','1']){
    const {start,end}=readWindow(wave,bit);
    assert.ok(end-start>=.019);
    const values=wave.filter(([t])=>t<=end);
    for(const [t,a,b] of values){
      const signed=bit==='1'?a:-b;
      assert.ok(signed>(t>=start?.9:-.1));
    }
  }
  assert.equal(readWindow([[0,-.11],[1,1]],'1'),null);
  assert.equal(readWindow([[0,0],[1,.89]],'1'),null);
});
