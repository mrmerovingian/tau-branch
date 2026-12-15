(() => {
  'use strict';
  const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru';
  const put=(id,v)=>{$(id).textContent=v;};
  const n=(x,k=2)=>x.toFixed(k).replace('.',ru?',':'.');
  const sci=x=>x.toExponential(2).replace('.',ru?',':'.').replace('e+','e');
  const value=id=>Number($(id).value),green='#8ce5bd',violet='#bd9dfc';
  const {spectrum,reignition}=window.atlasData;
  const ticks=a=>a.map(v=>[v,v]);
  spectrum.forEach((r,i)=>$('band').add(new Option(r.band,i)));
  $('band').value='10';
  function sed(){
    const j=value('band'),r=spectrum[j],log=Math.log10;
    const p=tauAxes('spectrumPlot',[7,24],[-16.5,-11.7],ticks([8,12,16,20,23]),ticks([-16,-15,-14,-13,-12]),'');
    const flux=(r,k=0)=>1e-26*r.nu_hz*(r.mean_jy+k*r.sd_jy);
    p.marker(log(r.nu_hz));
    spectrum.forEach((a,i)=>{
      const x=log(a.nu_hz),color=i===j?'white':a.table===1?green:a.table===2?violet:'#ff85c6';
      p.paint([[x,log(flux(a,-1))],[x,log(flux(a,1))]],color,1.5);
      p.dot(x,log(flux(a)),color,i===j?5:3);
    });
    put('flux',r.mean_jy>=.001?String(r.mean_jy).replace('.',ru?',':'.'):sci(r.mean_jy));
    put('power',sci(flux(r)));put('freq',sci(r.nu_hz));
    put('epochs',r.first+'–'+r.last);put('nObs',r.n);
  }
  const wavelengths=[3540,4361,4770,5448,6215,7545,8700];
  const obs=[[-1.9,1.8,1.9],[0,1.9,1.9],[4,2,1.8],[7.2,1.8,1.8],[15,2.1,1.7],[17.9,2.4,2.9],[33.2,2.4,2.1]];
  const c=299792458,G=6.67430e-11,solar=1.3271244e20/G,sb=5.670374419e-8;
  function disc(){
    const gm=value('mass')*1e8*G*solar,rg=gm/(c*c),rin=6*rg;
    const edd=4*Math.PI*gm*1.67262192369e-27*c/6.6524587321e-29,L=value('lum')*edd;
    const temp=r=>Math.pow(3*L*rin*(1-Math.sqrt(rin/r))/(4*Math.PI*sb*r**3),.25);
    put('massOut',n(value('mass'),1));put('lumOut',n(value('lum')));
    put('edd',sci(edd));put('temp',Math.round(temp(rin*49/36)));
    put('mdot',n(12*L/(c*c)*31557600/solar));
    const d=Math.log(1e5/6)/8192;
    // Integrate the differential Planck response over log radius.
    const response=wavelengths.map(w=>{
      let sum=0,moment=0;
      for(let i=0;i<8192;i++){
        const r=rin*Math.exp((i+.5)*d);
        const u=6.62607015e-34*c*1.158/(w*1e-10*1.380649e-23*temp(r));
        const weight=r*r*u*Math.exp(-u)/Math.expm1(-u)**2;
        sum+=weight;moment+=weight*r;
      }
      return 1.158*moment/sum/c/86400;
    });
    const labels=['u','B','g','V','r','i','z'];
    const p=tauAxes('response',[3240,9000],[-6,38],wavelengths.map((x,i)=>[x,labels[i]]),ticks([0,10,20,30]),'');
    const model=response.map((v,i)=>[wavelengths[i],v-response[1]]);
    p.paint(model,green,2);
    model.forEach(([x,y],i)=>{
      const [a,lo,hi]=obs[i];
      p.paint([[x,a-lo],[x,a+hi]],'#dadadf',1.3);p.dot(x,a,'#fff',3.5);p.dot(x,y,green,2.5);
    });
    jet();
  }
  function jet(){
    const gm=value('mass')*1e8*G*solar,angle=value('theta')*Math.PI/180,g=value('gamma');
    const b=Math.sqrt(1-1/g**2),den=1-b*Math.cos(angle),delta=1/(g*den);
    put('thetaOut',n(value('theta'),1));put('gammaOut',g);
    put('delta',n(delta));put('apparent',n(b*Math.sin(angle)/den));
    put('boost',delta**3.7>1e4?sci(delta**3.7):n(delta**3.7,2));
    put('size','≲ '+n(c**3*delta*value('doubling')*3600/(1.158*gm),2));
  }
  function shape(){
    const m=$('estimator').value,dt=value('trend'),A=dt?23:28;
    const table=window.atlasData['lag-shape'].filter(r=>r.method===m&&r.detrend===dt);
    const p=tauAxes('shapePlot',[5100,9000],[0,52],table.map(r=>[r.angstrom,r.band]),ticks([0,10,20,30,40,50]),'');
    const points=Array.from({length:101},(_,i)=>{
      const x=5448+(8700-5448)*i/100;
      return [x,A*((x/4361)**(4/3)-1)];
    });
    p.paint(points,green,2);
    for(const r of table){
      const x=r.angstrom;
      p.paint([[x,r.lower],[x,r.upper]],'#fff',1.6);
      for(const y of [r.lower,r.upper])p.paint([[x-60,y],[x+60,y]],'#fff',1.3);
      p.dot(x,r.lag,'#fff',3.5);
    }
    put('consistent',m==='PyROA'?(ru?'Нет':'No'):(ru?'Да':'Yes'));
  }
  $('estimator').onchange=shape;$('trend').onchange=shape;
  function polar(){
    // Units of 0.00025 percentage point. The inequalities are strict at contact.
    const D=Math.round(value('diskPol')*4000),E=Math.round(value('polError')*4000);
    const gap=600-1.5*D;
    const p=tauAxes('stokes',[-.2,.42],[0,3],[-.2,0,.2,.4].map(x=>[x,n(x,1)]),[[2,'10%'],[1,'40%']],'',42);
    for(const [f,y,col] of [[.1,2,green],[.4,1,violet]]){
      const x=f*.5,r=((1-f)*D+E)/4000;
      p.paint([[x-r,y],[x+r,y]],col,4);
      for(const edge of [x-r,x+r])p.paint([[edge,y-.13],[edge,y+.13]],col,2);
      p.dot(x,y,'white',3);
    }
    put('diskPolOut',n(D/4000,3));put('polErrorOut',n(E/4000,4));
    put('distinguish',gap>2*E?(ru?'Да':'Yes'):(ru?'Нет':'No'));
    put('allowed',gap>0?'< '+n(gap/8000,5):'—');
  }
  $('diskPol').oninput=polar;$('polError').oninput=polar;
  const english={
    ngc2992:['Broad Hα disappeared and returned twice between 1977 and 2021. Its flux tracks the hard X-ray luminosity.','The spectra bracket both returns. They do not establish a period.'],
    j1028:['Broad Hβ faded and recovered. Mid-infrared flux also declined and rose again.','A later infrared decline needs a new spectrum to establish another change of type.'],
    mrk590:['The soft X-ray excess returned as the source brightened. Broad Balmer lines are present.','The energy split between disc and corona is model-dependent. The inflow rate is inferred.'],
    ngc1365:['Within four days, reflected X-rays dominated over the direct component, which then reappeared.','An intervening cloud can cause this eclipse. No optical transition follows from these data alone.'],
    q013815:['A radio-bright quasar appeared at 3 GHz in CNSS. Interferometry revealed a compact jet.','The detection date does not fix the launch time. The disc was already luminous.'],
    '3c84':['Component C3 can be traced to 2003 at 43 GHz. Its apparent speed is 0.259 ± 0.003 c.','The overall radio rise in 2005 came later than the first images of the component.'],
    '1es1927':['Broad lines emerged weeks after an optical flare. A radio flare and features on both sides of the nucleus followed years later.','This fits a bipolar ejection. The visibility of radio features can also depend on absorption.'],
    j1216:['Three pairs of radio lobes span about 95, 235 and 814 kpc in projection.','Three episodes are inferred from morphology. Their timing depends on orientation and expansion speed.'],
    asassn14ko:['The first series contained 17 flares with a mean period of 114.2 ± 0.4 days. The period decreased over time.','Partial tidal disruption of a star is one possible cause of the recurrent flares.'],
    at2018fyk:['After fading and rebrightening, the source faded again in 2023, by approximately tenfold in X-rays and fivefold in the UV.','Proposed causes include repeated stellar stripping and interrupted debris return in a binary.'],
    ic2497:['The ionised cloud below IC 2497 indicates a brighter past nucleus. X-rays show heavy absorption.','An inferred drop of about a factor of 50 over the past 100,000 years depends on modelling the source and geometry.'],
    sgra:['IXPE measured polarised reflected radiation from molecular clouds near the Galactic Centre.','The geometry fits a past flare of Sgr A*. Other sources could illuminate part of the field.']
  };
  const names=ru?{clagn:'Изменение спектра',jet:'Джет',tde:'Приливный сценарий',echo:'Световое эхо'}:
    {clagn:'Spectral changes',jet:'Jet',tde:'Tidal disruption candidate',echo:'Light echo'};
  reignition.forEach((r,i)=>$('event').add(new Option(r.name,i)));
  function selectEvent(){
    const r=reignition[value('event')],[a,b]=ru?[r.observed,r.limit]:english[r.id];
    put('eventName',r.name);put('eventType',names[r.category]);put('observed',a);put('limit',b);
    $('sourceA').href=r.source;$('sourceB').hidden=!r.source2;
    if(r.source2)$('sourceB').href=r.source2;else $('sourceB').removeAttribute('href');
  }
  $('event').addEventListener('change',selectEvent);$('band').addEventListener('change',sed);
  for(const id of ['theta','gamma','doubling','mass','lum'])
    $(id).addEventListener('input',['mass','lum'].includes(id)?disc:jet);
  window.addEventListener('resize',()=>{sed();disc();shape();polar();});
  selectEvent();sed();disc();shape();polar();
})();
