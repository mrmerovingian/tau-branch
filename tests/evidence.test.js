'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
global.window={};
require('../assets/evidence-data.js');
const data=window.studies;
delete global.window;
const {metric,normal,reading,light}=require('../assets/evidence.js');

test('Сводка рассеяния согласуется с рассчитанными кривыми',()=>{
  for(const model of ['directed','sheet']){
    const reference=data.scatter.find(p=>p.model===model&&p.h===.05&&p.N===1600);
    const series=data['scatter-paths'].filter(p=>p.model===model);
    assert.equal(series.length,438);
    assert.equal(series.find(p=>p.v===2000).outer,reference.outer2000);
    const i=series.findIndex(p=>p.excess>=1);
    assert.ok(series[i-1].v<reference.v_focus&&reference.v_focus<series[i].v);
  }
});

test('Нули графиков совпадают с расчётом геометрии',()=>{
  for(const row of data.pressure){
    const r=(row.s+1)**(1/row.s);
    assert.ok(Math.abs(metric(r,row.s)-row.f_min)<1e-10);
    if(row.inner===null)assert.ok(row.s===2 && row.f_min>0);
    else for(const root of [row.inner,row.outer])assert.ok(Math.abs(metric(root,row.s))<2e-10);
  }
});

test('Площадь перекрытия распределений воспроизводит вероятность ошибки',()=>{
  for(const row of data.detector){
    for(const mode of ['sync','fixed','square']){
      const [mu,tv,p]=reading(row,mode);
      assert.ok(Math.abs(tv+2*p-1)<2e-10);
      if(mode==='square'){
        assert.equal(p,.5);
        continue;
      }
      let prob=0;
      for(let j=0;j<8000;j++)prob+=normal(-(j+.5)/2000,Math.abs(mu),row.sigma)/2000;
      assert.ok(Math.abs(p-prob)<2e-8);
    }
  }
});

test('Фотометрия и симуляции хранятся раздельно',()=>{
  assert.equal(data.thermal.length,5);
  const row=data.thermal.find(x=>x.band==='F2100W');
  assert.equal(row.dered_mJy,.377);
  assert.ok(Math.abs(light(row,1)-21.590636)<1e-5);
  assert.equal(row.limit_Lsun,Math.min(...data.thermal.map(x=>x.limit_Lsun)));
  const cases=data['thermal-injections'];
  assert.equal(cases[0].flag_rate,.0093);
  assert.equal(cases[5].hits,cases[6].hits);
  assert.ok(cases.every(r=>r.hits/r.n===r.flag_rate));
});
