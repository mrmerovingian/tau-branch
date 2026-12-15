(() => {
  'use strict';
  const $=id=>document.getElementById(id),val=id=>Number($(id).value),put=(id,x)=>{$(id).textContent=x;};
  const ru=document.documentElement.lang==='ru',f=x=>String(x).replace('.',ru?',':'.');
  const data=window.loadedData;
  data.loaded.forEach(({A},i)=>$('amplitude').add(new Option(A?A.toExponential(0):'0',i)));
  $('amplitude').value='7';
  function shell(){
    const {A,added,fraction}=data.loaded[val('amplitude')];
    const rows=data['loaded-shell'].filter(r=>r.A===A);
    const ticks=x=>x.map(t=>[t,f(t)]);
    const p=tauAxes('shell',[0,1],[-1.1,1.1],ticks([0,.25,.5,.75,1]),ticks([-1,-.5,0,.5,1]),'z',42);
    p.paint(rows.map(r=>[r.z,added?r.mass_added/added:0]),'#bd9dfc',2);
    p.paint(rows.map(r=>[r.z,A?val('sign')*r.F:0]),'#8ce5bd',2);
    put('added',A?f(added.toExponential(5)):0);
    put('fraction',f(Number((fraction*100).toPrecision(5)))+' %');
  }
  function receiver(){
    const ray=data['loaded-rays'].find(r=>r.H===val('expansion')&&r.t_r===.05);
    put('start',f(ray.t_i.toFixed(6)));put('surface',f(ray.x_surface.toFixed(5)));
    put('ratio',f(ray.ratio.toFixed(6)));put('errorOut',f(val('error').toFixed(2)));
    const m=70-Math.round(val('error')*100);
    put('margin',m>=0?'> '+f((m/100).toFixed(2)):(ru?'Нет оценки':'No bound'));
  }
  $('amplitude').onchange=shell;$('sign').onchange=shell;
  $('expansion').onchange=receiver;$('error').oninput=receiver;
  window.addEventListener('resize',shell);shell();receiver();
})();
