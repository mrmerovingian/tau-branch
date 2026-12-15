(() => {
  'use strict';
  const el = id => document.getElementById(id);
  const ru = document.documentElement.lang==='ru';
  const t = (a,b) => ru?a:b;
  const fmt=(v,d=4)=>v.toFixed(d).replace('.',t(',','.'));
  const mass=el('mass48m');
  const threshold=3/16;
  function horizons(){
    const m=Number(mass.value);
    const b=2*m/(1+Math.sqrt(1-4*m)), c=1-b, s=4*m/3;
    const naked=m<threshold;
    const critical=m===threshold;
    el('m48').textContent=fmt(m,6);
    el('rs48').textContent=fmt(s);
    el('rb48').textContent=m>threshold?fmt(b):'—';
    el('rc48').textContent=fmt(c);
    el('turn48').textContent=critical?t('При Hm = 3/16 внутренний корень совпадает с особенностью. Регулярного горизонта чёрной дыры здесь нет.','At Hm = 3/16 the smaller root coincides with the singularity. No regular black hole horizon remains.'):
       naked?t('Из сколь угодно близкой окрестности особенности свет может попасть на будущую границу.','Light can reach the future boundary from arbitrarily close to the singularity.'):
       t('Есть горизонт чёрной дыры. Будущие причинные кривые внутри него направлены к меньшему радиусу.','A black hole horizon is present. Future causal curves inside it point toward smaller radii.');
    const pos=v=>30+480*v;
    el('inner48').setAttribute('x2',pos(s));
    el('between48').setAttribute('x1',pos(s));
    el('between48').setAttribute('x2',pos(Math.max(s,b)));
    el('edge48').setAttribute('cx',pos(s));
    el('cosmo48').setAttribute('cx',pos(c));
    el('black48').setAttribute('cx',pos(b));
    el('black48').style.display=m>threshold?'':'none';
  }
  mass.addEventListener('input',horizons);
  for (const button of document.querySelectorAll('[data-mass48]')){
    button.addEventListener('click',()=>{mass.value=button.dataset.mass48; horizons()});
  }
  horizons();
  // Convergent standard normal CDF series on 0 <= z <= 2.1.
  function cdf(z){
    let term=z, sum=z;
    for(let j=1;j<=36;j++){
      term*=-z*z/(2*j);
      sum+=term/(2*j+1);
    }
    return .5+sum/Math.sqrt(2*Math.PI);
  }
  const radius=el('late48');
  function update(){
    const r=Number(radius.value), scale=Math.pow(2,.25)*112/103/.01;
    el('late48out').textContent=String(r);
    // Bound rounded upwards, amplitude lower bound rounded downwards.
    el('acc48').textContent=fmt(Math.ceil(1e4*cdf(scale/r))/100,2)+' %';
    el('amp48').textContent=fmt(Math.floor(1e6*94/103/r*Math.exp(-1/Math.sqrt(7)))/1e6,6);
    el('pos48').setAttribute('cx',40+462*(r-128)/(1024-128));
    el('pos48').setAttribute('cy',160-300*(cdf(scale/r)-.5));
  }
  const pts=[];
  for(let r=128;r<=1024;r+=2)pts.push((40+462*(r-128)/(1024-128))+','+(160-300*(cdf(2**.25*112/103/.01/r)-.5)));
  el('curve48').setAttribute('points',pts.join(' '));
  radius.addEventListener('input',update);
  update();
})();
