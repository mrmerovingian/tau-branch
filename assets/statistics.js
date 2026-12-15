// Values are fixed observations. Lines join adjacent samples, without extrapolation.
(() => {
  'use strict';
  const el=id=>document.getElementById(id), ru=document.documentElement.lang==='ru';
  const fmt=new Intl.NumberFormat(ru?'ru-RU':'en-US');
  const samples=Array.from(el('samples').children,node=>({
    x:Number(node.dataset.fraction), stamp:node.dataset.stamp, v:node.dataset.counts.split(',').map(Number)
  }));
  const range=el('traceTime'), graph=range.parentElement, path=el('lineTrace');
  const series=[...document.querySelectorAll('[data-series]')];
  let key=0;
  function point(){
    const s=samples[Number(range.value)], value=fmt.format(s.v[key]);
    el('traceCount').textContent=value;el('traceStamp').textContent=s.stamp;
    range.setAttribute('aria-valuetext',s.stamp+' UTC, '+series[key].textContent+' '+value);
    graph.style.setProperty('--x',100*s.x+'%');
    graph.style.setProperty('--y',100*s.v[key]/samples.at(-1).v[key]+'%');
  }
  function draw(index){
    key=index;
    series.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===index)));
    const scale=180/samples.at(-1).v[key];
    const d='M0 180'+samples.map(p=>'L'+(800*p.x).toFixed(3)+' '+(180-scale*p.v[key]).toFixed(3)).join('');
    path.setAttribute('d',d);el('fillTrace').setAttribute('d',d+' V180 H0Z');
    graph.dataset.seriesId=index;
    point();
  }
  const motion=window.matchMedia('(prefers-reduced-motion: reduce)');
  function sweep(){
    if(motion.matches||!path.animate)return;
    path.animate([{strokeDashoffset:1},{strokeDashoffset:0}],{duration:740,easing:'ease-out'});
    el('fillTrace').animate([{opacity:0},{opacity:1}],{duration:720});
  }
  function scrub(event){
    const rect=range.getBoundingClientRect();
    const x=(event.clientX-rect.left)/rect.width;
    let best=0;
    samples.forEach((s,i)=>{if(Math.abs(s.x-x)<Math.abs(samples[best].x-x))best=i});
    range.value=best;point();
  }
  range.addEventListener('pointerdown',event=>{
    if(event.button!==0)return;
    event.preventDefault();range.focus({preventScroll:true});range.setPointerCapture(event.pointerId);scrub(event);
  });
  range.addEventListener('pointermove',event=>{if(range.hasPointerCapture(event.pointerId))scrub(event)});
  range.oninput=point;
  series.forEach((button,i)=>button.onclick=()=>{if(i!==key){draw(i);sweep()}});
  draw(0);
  if('IntersectionObserver' in window){
    const observer=new IntersectionObserver(entries=>{
      for(const e of entries)if(e.isIntersecting){
        observer.unobserve(e.target);
        if(motion.matches)continue;
        if(e.target===graph)sweep();
        else if(e.target.animate)e.target.animate([{transform:'scaleX(0)'},{transform:'scaleX(1)'}],{duration:770,easing:'ease-out'});
      }
    },{threshold:.22});
    for(const item of document.querySelectorAll('.trace,.track i,.composition'))observer.observe(item);
  }
})();
