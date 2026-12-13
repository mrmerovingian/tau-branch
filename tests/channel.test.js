'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const view=require('../assets/channel.js');
global.window={};
require('../assets/channel-data.js');
const data=window.channelData;
delete global.window;

test('Два предела и минимальная энергия',()=>{
  for(const [name,max,cost] of [['any',.84316,4.54],['width',.67583,26.59],['base',.65237,38.41]]){
    const rows=data.radial.filter(r=>r.case===name);
    assert.equal(rows.length,101);
    assert.equal(rows[0].bound,.5);
    assert.equal(view.minimum(rows[100].e),cost);
    rows.forEach((r,i)=>{
      assert.equal(r.budget,i);
      assert.ok(r.bound<max&&r.bound<=Math.min(r.success,r.ref_success));
      assert.ok(r.bound>=(i?rows[i-1].bound:.5));
    });
  }
});
test('Пакет на поверхности и независимая помеха',()=>{
  for(const name of ['main','common','common_neg','negative','zero_dose','bright']){
    const r=view.row(data,name), path=data['central-path'].filter(w=>w.case===name);
    assert.equal(path.length,201);
    assert.equal(path[156].eta,.78);
    assert.ok(path[156].eta<r.eta_cut_ray&&r.eta_cut_ray<r.eta_root_ray);
    assert.ok(r.eta_root_ray<r.t_exit);
    assert.equal(r.y_surface,data['central-wave'].find(w=>w.case===name&&w.eta===1).total);
    assert.ok(r.out_score*r.sign>.96);
    if(name.startsWith('common'))assert.ok(r.y_surface<0);
  }
});
test('Локальная мода и отклик прибора',()=>{
  const read=(mode,i)=>view.quantum(data,mode,i);
  assert.equal(read('half',0).success,1);
  assert.ok(Math.abs(read('half',50).success-.9874845)<.000001);
  assert.ok(Math.abs(read('basis',90).ratio-155.57097)<.00001);
  assert.equal(read('basis',100).ratio,data.receiver[0].ratio);
  assert.equal(read('weak',0).success,.5);
  assert.ok(Math.abs(read('weak',100).success-data.receiver[0].P_budget)<1e-11);
  for(let i=0;i<100;i++){
    assert.ok(read('basis',i).ratio<read('basis',i+1).ratio);
    assert.ok(read('weak',i).success<read('weak',i+1).success);
    assert.ok(read('half',2*i).success>=read('half',2*i+2).success);
  }
});
test('Один датчик и бюджет поля',()=>{
  for(const offset of [0,101,202,303]){
    const rows=data.probe.slice(offset,offset+101);
    assert.equal(rows[0].TV+rows[100].TV,0);
    assert.ok(rows[50].information>0);
    const power=Math.floor(Math.log10(rows[50].information));
    for(const [x,p] of rows.entries()){
      assert.equal(x,p.share);
      assert.ok(p.information*10**(-power)<7);
      assert.ok(Math.abs(p.success-.5-.5*p.TV)<1e-12);
    }
  }
});
