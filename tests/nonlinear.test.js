'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const {map,read}=require('../assets/nonlinear.js');
global.window={};
require('../assets/nonlinear-data.js');
const data=window.nullData;
delete global.window;

test('Смешанная производная отличает свободную сумму волн от рассеяния',()=>{
  const free=Array.from({length:6161},(_,k)=>(k%101)**2+Math.floor(k/101));
  assert.equal(map(free,true,1).peak,0);
  const product=free.map((_,k)=>2*(k%101)*Math.floor(k/101));
  assert.ok(map(product,true,1).cells.every(x=>x===1));
  for(const model of ['directed','sheet']){
    const grid=data[model].grid;
    assert.equal(grid.length,6161);
    for(const mixed of [false,true]){
      const pos=map(grid,mixed,1),neg=map(grid,mixed,-1);
      assert.equal(pos.peak,neg.peak);
      assert.equal(pos.cells.length,6000);
      assert.ok(pos.cells.every((x,i)=>Number.isFinite(x)&&x===-neg.cells[i]));
    }
    const magnitude=map(grid,true,1).peak;
    const ref=model==='directed'?5.77077e-22:1.62156e-11;
    assert.ok(Math.abs(magnitude/ref-1)<1e-5);
  }
});

test('На каждом луче геометрия одинакова, линейные наблюдения меняют знак',()=>{
  for(const [model,W] of [['directed',111.194],['sheet',151.462]]){
    for(const U of [-32,-16,0]){
      const ray=data[model].rays[U],ref=data.blank.rays[U];
      assert.equal(ray.length,281);
      assert.equal(ref.length,ray.length);
      if(U===0)assert.ok(Math.abs(ray.at(-1)[2]-W)<.001);
      ray.forEach((p,i)=>{
        assert.equal(p[0],10*i);
        assert.equal(ref[i][1],0);
        assert.equal(ref[i][5],1);
        for(const mode of ['weyl','grad','mass']){
          const a=read(p,ref[i],1,mode),b=read(p,ref[i],-1,mode);
          assert.ok(a.every(Number.isFinite));
          assert.equal(a[1],-b[1]);
          assert.deepEqual(a.slice(2,4),b.slice(2,4));
          assert.deepEqual(a.slice(4),b.slice(4).map(x=>mode==='grad'?-x:x));
          if(mode==='weyl')assert.ok(Math.abs(Math.log10(a[4])-p[2])<1e-12);
        }
      });
    }
  }
});
