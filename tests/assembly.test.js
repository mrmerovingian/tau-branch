'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const {model,stage,fall,budget,receiver,collapse}=require('../assets/assembly-model.js');
const cases=[model(),model(50,.005,.001,.01),model(500,.1,1,.3),model(500,.005,.3,.1)];
const close=(x,y,eps=2e-10)=>assert.ok(Math.abs(x-y)<=eps*Math.max(1,Math.abs(y)),x+' vs '+y);
function integrate(f,upper){
  const n=4096,step=upper/n;
  let v=f(0)+f(upper);
  for(let i=1;i<n;i++)v+=(i%2?4:2)*f(step*i);
  return v*step/3;
}

test('Static energy integral and infall-only budget by direct quadrature',()=>{
  for(const m of cases){
    const proper=3*m.M_solar*integrate(x=>x*x/Math.sqrt(1-m.C*x*x),1);
    close(budget(m).proper,proper);
    const a=fall(m),delta=m.M_solar-1e6,rad=x=>(1e6+x*delta)*m.C/m.M_solar;
    // Eddington timescale in Julian years, calibrated from the constant-efficiency law.
    const tE=m.growth_years*m.lambda*(1-m.eta)/(m.eta*Math.log(m.M_solar/1e6));
    close(a.growth_years,tE/m.lambda*(m.C-rad(0))*integrate(x=>{
      const y=Math.sqrt(1-rad(x));return 1/(y*(1+y));
    },1));
    close(a.inflow_solar,delta*integrate(x=>1/Math.sqrt(1-rad(x)),1));
    close(a.inflow_solar-a.radiated_solar,delta);
  }
  close(budget(model()).deficit,.08019931691943849);
  assert.equal(budget(fall(model())).deficit,0);
});

test('Stage boundaries, mass balance, clock and geometric horizon',()=>{
  for(const m of [...cases,...cases.map(fall)]){
    let mass=0,time=-1,horizon=0;
    for(let j=0;j<=1000;j++){
      const f=j/10,s=stage(m,f);
      if(f<=40){
        assert.ok(s.mass>mass);mass=s.mass;
        close(s.mass,1e6+s.accumulated-s.loss);
        if(f===40){
          close(s.mass,m.M_solar);close(s.pressure,m.w);close(s.years,m.growth_years);
          close(s.loss,m.radiated_solar);close(s.accumulated,m.inflow_solar);
        }
      } else {
        assert.ok(s.seconds>time);time=s.seconds;
        assert.ok(s.horizon>=horizon-1e-10);horizon=s.horizon;
        if(f<=66)assert.equal(horizon,0);
        if(f===66)close(s.seconds,m.center_s);
        if(f===82){close(s.criticality,1);close(s.seconds,m.surface_s);}
        if(f>=82)close(horizon,m.Rs_AU);
        if(f===100){assert.equal(s.radius,0);close(s.seconds,m.end_s);}
      }
    }
  }
});

test('Finite response after horizon crossing checked by forward light propagation',()=>{
  for(const m of cases){
    const b=Math.asin(Math.sqrt(m.C)),p=Math.PI,first=collapse(m,p-b);
    const zero=receiver(m,0);
    close(zero.available,m.end_s-first.seconds);
    close(zero.send,m.signal_s-m.surface_s);
    assert.equal(receiver(m,zero.available).allowed,false);
    let last=zero.send;
    for(const ratio of [.01,.1,.5,.8,.999]){
      const delay=ratio*zero.available,r=receiver(m,delay);
      assert.ok(r.allowed&&r.send<last&&r.receive>0);last=r.send;
      let lo=p-2*b,hi=p-b;
      for(let i=0;i<60;i++){
        const mid=(lo+hi)/2;
        if(collapse(m,mid).seconds-m.surface_s<r.send)lo=mid;else hi=mid;
      }
      const end=collapse(m,lo+b);
      close(end.left,delay,2e-8);close(end.seconds-first.seconds,r.receive,2e-8);
    }
  }
  close(receiver(model(),60).send,959.6809008138857);
  assert.equal(receiver(model(),260).allowed,false);
  assert.throws(()=>receiver(model(),-1),RangeError);
});
