/* A stationary sequence for the growth budget, followed by Oppenheimer-Snyder dust. SI. */
(function(){
  'use strict';
  const c=299792458,G=6.67430e-11,gm=1.3271244e20,AU=149597870700,mp=1.67262192369e-27;
  const sigmaT=6.6524587321e-29,sigma=5.670374419e-8,year=365.25*86400,m0=1e6;
  const pi=Math.PI,sin=Math.sin,cos=Math.cos,sqrt=Math.sqrt;
  function model(R_AU=100,w=.016,lambda=.3,eta=.1){
    if(!(R_AU>=50&&R_AU<=500&&w>=.005&&w<=.1&&lambda>=.001&&lambda<=1&&eta>=.01&&eta<=.30))
      throw new RangeError('Assembly parameter out of range');
    const R=R_AU*AU,C=1-((1+w)/(1+3*w))**2,b=Math.asin(sqrt(C));
    const M_solar=R*C*c*c/(2*gm),Rs_AU=R_AU*C;
    const eTime=c*sigmaT/(4*pi*G*mp);
    const growth_years=eta*eTime*Math.log(M_solar/m0)/((1-eta)*lambda*year);
    const inflow_solar=(M_solar-m0)/(1-eta),radiated_solar=eta*inflow_solar;
    const luminosity_W=lambda*4*pi*gm*M_solar*mp*c/sigmaT;
    const T_K=(luminosity_W/(4*pi*R*R*sigma*(1-C)))**.25;
    const rho_kg_m3=3*gm*M_solar/(4*pi*G*R**3);
    const dt=R/(2*c*sqrt(C)),clock=u=>dt*(u+sin(u));
    const center_s=clock(pi-3*b),surface_s=clock(pi-2*b),end_s=dt*pi;
    const remaining_s=dt*(2*b-sin(2*b)),signal_s=clock(pi-b);
    return {R_AU,w,lambda,eta,C,M_solar,Rs_AU,growth_years,inflow_solar,radiated_solar,
            luminosity_W,T_K,rho_kg_m3,center_s,surface_s,end_s,remaining_s,signal_s};
  }
  function collapse(m,u){
    if(!(u>=0 && u<=pi))throw RangeError('Invalid collapse angle');
    const b=Math.asin(sqrt(m.C)),x=u===pi?0:cos(u/2)**2;
    const R=m.R_AU*x;
    const horizon=u<=pi-3*b?0:u>=pi-2*b?m.Rs_AU:R*sin(u-(pi-3*b))/sqrt(m.C);
    // Event horizon on the comoving slices, then areal radius in the vacuum exterior.
    const dt=m.end_s/pi;
    return {u,x,radius:R,horizon,seconds:dt*(u+sin(u)),left:dt*((pi-u)-sin(pi-u)),
            criticality:x?m.C/x:Infinity,density:x?m.rho_kg_m3/x**3:Infinity};
  }
  function growing(m,t){
    if(!(t>=0&&t<=1))throw RangeError('Invalid growth fraction');
    const mass=m0*(m.M_solar/m0)**t;
    const C=m.C*mass/m.M_solar,y=sqrt(1-C);
    return {mass,compactness:C,pressure:(1-y)/(3*y-1),years:m.growth_years*t,
            accumulated:(mass-m0)/(1-m.eta),loss:(mass-m0)*m.eta/(1-m.eta),
            temperature:m.T_K*((mass/m.M_solar)*(1-m.C)/(1-C))**.25};
  }
  // Control budget: all energy of a freely falling element brought to rest
  // at the surface is radiated away. This does not solve the matter flow.
  function fall(m){
    const mr=m.M_solar/m.C,y0=sqrt(1-m0/mr),yf=sqrt(1-m.C);
    const growth_years=2*c*sigmaT/(4*pi*G*mp*m.lambda*year)*Math.log((1+y0)/(1+yf));
    const inflow_solar=2*mr*(y0-yf),radiated_solar=mr*((1-yf)**2-(1-y0)**2);
    return {...m,fall:true,growth_years,inflow_solar,radiated_solar};
  }
  // Integral of the energy density over the final static proper volume, in solar mass units.
  // Ignore the seed rest mass for a deliberately conservative necessary condition.
  function budget(m){
    const b=Math.asin(sqrt(m.C));
    const proper=1.5*m.M_solar*(b-sqrt(m.C*(1-m.C)))/m.C**1.5;
    return {proper,etaLimit:1-(m.M_solar-m0)/proper,deficit:Math.max(0,1-proper/m.inflow_solar)};
  }
  // Latest end of an inward packet sent from the surface, starting at its
  // horizon crossing. All times are proper seconds. The singular endpoint is excluded.
  function receiver(m,delay){
    if(!Number.isFinite(delay)||delay<0)throw RangeError('Invalid response time');
    const b=Math.asin(sqrt(m.C)),A=m.end_s/pi;
    const left=v=>A*(v-sin(v)),available=left(b);
    if(delay>=available)return {available,allowed:false,send:0,receive:0};
    let lo=0,hi=b;
    for(let i=0;i<60;i++){
      const mid=(lo+hi)/2;
      if(left(mid)<delay)lo=mid;else hi=mid;
    }
    return {available,allowed:true,send:left(2*b)-left(b+hi),receive:available-delay};
  }
  function stage(m,time){
    if(!(time>=0&&time<=100))throw RangeError('Invalid stage');
    if(time<=40){
      const t=time/40;
      if(!m.fall||t===0)return growing(m,t);
      const mr=m.M_solar/m.C,y0=sqrt(1-m0/mr),yf=sqrt(1-m.C);
      const y=(1+y0)*((1+yf)/(1+y0))**t-1;
      const C=1-y*y,mass=mr*C;
      return {mass,compactness:C,pressure:(1-y)/(3*y-1),years:m.growth_years*t,
              accumulated:2*mr*(y0-y),loss:mr*((1-y)**2-(1-y0)**2),
              temperature:m.T_K*((mass/m.M_solar)*(1-m.C)/(1-C))**.25};
    }
    const b=Math.asin(sqrt(m.C));
    const u=time<66?(pi-3*b)*((time-40)/26):
       time<82?pi-3*b+(time-66)*b/16:pi-(100-time)*b/9;
    return collapse(m,u);
  }
  const api={model,collapse,growing,fall,budget,receiver,stage};
  if(typeof module==='object')module.exports=api;else window.assembly=api;
})();
