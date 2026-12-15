(() => {
  'use strict';
  const ru=document.documentElement.lang==='ru';
  const t=(a,b)=>ru?a:b;
  const el=id=>document.getElementById(id+'49');
  const put=(id,v)=>{ el(id).textContent=v; };
  const fmt=(x,n=4)=>Number(x).toFixed(n).replace('.',t(',','.')).replace('-','−');
  const {single,in:inside,out:outside}=window.signSamples;
  const green='#8ce5bd',violet='#bd9aff';
  function plot(target,xs,series,focus,xlabels,ys){
    const top=ys[ys.length-1], left=45, right=520;
    const x=v=>left+(right-left)*(v-xs[0])/(xs[xs.length-1]-xs[0]);
    const y=v=>165-148*v/top;
    let svg='<g font-size="16" fill="#b8b8bf">';
    for(const [v,label] of xlabels)
      svg+='<text x="'+x(v)+'" y="196" text-anchor="middle">'+label+'</text>';
    for(const v of ys){
      svg+='<path d="M45 '+y(v)+'H520" stroke="#46464d"/><text text-anchor="end" x="35" y="'+(y(v)+5)+'">'+String(v).replace('.',t(',','.'))+'</text>';
    }
    svg+='</g><path d="M'+x(xs[focus])+' 12V170" stroke="#ceced6" stroke-dasharray="3 4"/>';
    for(const [values,col] of series){
      const pts=values.map((v,j)=>x(xs[j])+','+y(v)).join(' ');
      svg+='<polyline points="'+pts+'" fill="none" stroke="'+col+'" stroke-width="2.5" stroke-linejoin="round"/>';
      if(values.length<10)values.forEach((v,j)=>{
        svg+='<circle cx="'+x(xs[j])+'" cy="'+y(v)+'" r="4" fill="'+col+'"/>';
      });
      svg+='<circle cx="'+x(xs[focus])+'" cy="'+y(values[focus])+'" r="5.5" stroke="white" stroke-width="1.5" fill="'+col+'"/>';
    }
    el(target).innerHTML=svg;
  }
  function pair(){
    const j=Number(el('ray').value)+20;
    const left=document.querySelector('input[name="half49"]:checked').value==='left';
    // (-,+) is the exact global sign reverse of (+,-).
    const distance=([a,b])=>Math.abs(a-(left?-b:b));
    const insideGap=inside.map(distance), outsideGap=outside.map(distance);
    const xs=inside.map((_,i)=>i-20);
    put('s',fmt(xs[j]/160,5));
    put('gapIn',fmt(insideGap[j]));
    put('gapOut',fmt(outsideGap[j]));
    const hidden=left?t('внешние','exterior'):t('внутренние','interior');
    const contrast=left?t('внутри','inside'):t('на границе','at infinity');
    put('explain',t('При s ≤ 0 '+hidden+' показания совпадают точно. При s = 0 разность '+contrast+' уже равна '+fmt((left?insideGap:outsideGap)[20],3)+'.',
      'For s ≤ 0 the '+hidden+' readings agree exactly. At s = 0 the difference '+contrast+' already reaches '+fmt((left?insideGap:outsideGap)[20],3)+'.'));
    plot('pair',xs,[[insideGap,violet],[outsideGap,green]],j,[[-20,'−1/8'],[0,'0'],[20,'1/8']],[0,.4,.8,1.2]);
  }
  function gain(){
    const j=Number(el('amplitude').value), [a,b,c]=single[j];
    const changes=single.map(v=>100*(v[2]/single[0][2]-1));
    put('a',a?fmt(a,a===.005?3:2):'0');
    put('pIn',fmt(b,5));
    put('pOut',fmt(c,5));
    put('gainValue',(j?'+':'')+fmt(changes[j],2)+' %');
    plot('gain',single.map(v=>v[0]),[[changes,green]],j,[0,.02,.04,.06,.08].map(a=>[a,a?fmt(a,2):'0']),[0,5,10,15,20]);
  }
  document.querySelectorAll('input[name="half49"], #ray49').forEach(input=>input.addEventListener('input',pair));
  document.querySelectorAll('[data-ray49]').forEach(button=>button.addEventListener('click',()=>{
    el('ray').value=button.dataset.ray49;pair();
  }));
  el('amplitude').addEventListener('input',gain);
  pair();gain();
})();
