(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'64');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
  const pressed=(group,v)=>document.querySelectorAll('[data-'+group+']').forEach(b=>{
    b.setAttribute('aria-pressed',b.dataset[group]===String(v));
  });
  const colours = ['#8ce5bd','#ff8cbb','#bd9aff'];
  const [green,pink,purple]=colours, grey='#38383e';
  const start='<g font-family="monospace" font-size="13" fill="#cccdd5">';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
  const line=(x,y,r,v,c=grey,w=1)=>'<path d="M'+x+' '+y+' L'+r+' '+v+'" stroke="'+c+'" stroke-width="'+w+'"/>';
  const dot=(x,y,c,r=4.3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="#050506" stroke-width="1.4"/>';
  const trace=(pts,c,w=2)=>'<polyline fill="none" stroke="'+c+'" stroke-width="'+w+'" points="'+pts.join(' ')+'"/>';


  const pct=f=>fmt(f*100,2)+' %';
  let model, jumps, selected;
  // Interpolate only the continuous pieces in squared radius.
  function energyAt(r){
    const s=r*r, a=model.points;
    for(let i=1;i<a.length;i++){
      const [x1,y1]=a[i], [x0,y0]=a[i-1];
      if(x1>s+1e-11 && x1>x0) return y0+(s-x0)*(y1-y0)/(x1-x0);
    }
    return 1;
  }
  function chart(id,points,current,end,axis,colour){
    const X=u=>54+478*u/end,Y=v=>216-198*v;
    let svg=start;
    for(const f of [0,.25,.5,.75,1]){
      svg+=line(54,Y(f),532,Y(f))+label(46,Y(f)+5,100*f+'%','end');
      svg+=label(X(end*f),240,shown(+(end*f).toFixed(3)));
    }
    svg+=label(558,240,axis,'end');
    svg+=trace(points.map(([x,y])=>[X(x),Y(y)]),colour,2.6);
    if(id==='series'){
      for(const [r,a,b] of jumps){
        svg+=line(X(r),Y(a),X(r),Y(b),purple,4);
      }
    }
    const [x,y]=current;
    svg+=line(X(x),18,X(x),216,'#fff8')+dot(X(x),Y(y),'#fff',5);
    get(id).innerHTML=svg+'</g>';
  }
  function energy(side){
    const [r0,a,b]=jumps[selected];
    const r=side?r0:val('position'), f=side==='before'?a:side==='after'?b:energyAt(r);
    if(side) get('position').value=r;
    put('positionOut',fmt(r,5)+(side==='before'?' −':side==='after'?' +':''));
    put('enclosedC',pct(f));put('shellA',pct(b-a));
    put('detail',t('Оболочка при r ≈ ','Shell at r ≈ ')+fmt(r0,5)+t('. Доля энергии меняется с ','. The enclosed share rises from ')+pct(a)+t(' до ',' to ')+pct(b)+'.');
    chart('series',model.points.map(([s,v])=>[Math.sqrt(s),v]),[r,f],2*model.M,'r',green);
  }
  function gap(){
    const k=val('lambda');
    const value=x=>(1+x/(2*Math.log(2*model.M/model.rho)))**(-.25);
    const pts=Array.from({length:241},(_,j)=>[j/20,value(j/20)]);
    put('lambdaOut',fmt(k,2)); put('upperC',pct(value(k))); put('loss',pct(1-value(k)));
    chart('limit',pts,[k,value(k)],12,'λ',pink);
  }
  function choose(i){
    model=window.dualCases[i];
    pressed('study',i);selected=0;
    jumps=[];
    model.points.forEach(([s,f],i,a)=>{
      if(i>0&&a[i-1][0]===s&&f>a[i-1][1]){
        // Two flat sections at the same areal radius form a single atom.
        const last = jumps[jumps.length-1];
        if(last && last[0]===Math.sqrt(s)) last[2]=f;
        else jumps.push([Math.sqrt(s),a[i-1][1],f]);
      }
    });
    get('next').style.display=jumps.length>1?'':'none';
    get('next').textContent=t('Вторая оболочка','Second shell');
    const props='M = '+shown(model.M)+'   ·   ρ = '+shown(model.rho);
    put('parameters',props+'   ·   I = '+shown(model.I));put('case',props);
    put('trial',fmt(model.trial,5));put('zero',fmt(model.zero,5));
    put('incomingC',pct(model.incoming));put('outgoingA',pct(1-model.incoming));
    get('bar').style.width=(model.incoming*100)+'%';
    get('position').max=2*model.M;
    energy('after');gap();
  }
  document.querySelectorAll('[data-study]').forEach(b=>b.addEventListener('click',()=>choose(+b.dataset.study)));
  get('position').addEventListener('input',()=>energy());
  get('lambda').addEventListener('input',gap);
  for(const side of ['before','after']) get(side).addEventListener('click',()=>energy(side));
  get('next').addEventListener('click',()=>{
    selected=1-selected;
    get('next').textContent=selected?t('Первая оболочка','First shell'):t('Вторая оболочка','Second shell');
    energy('after');
  });
  choose(0);
})();
