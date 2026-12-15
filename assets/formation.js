(() => {
  'use strict';
  const {pairs,samples} = window.formationData;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'54');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
  const pct = num => fmt(num*100,2)+t(' %','%');
  const power = num => String(num).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('');
  const scientific = num => {
    const [m,e]=num.toExponential(3).split('e');
    return shown(m)+' × 10'+power(Number(e));
  };
  const pressed=(group,v)=>document.querySelectorAll('[data-'+group+']').forEach(b=>{
    b.setAttribute('aria-pressed',b.dataset[group]===String(v));
  });
  const colours = ['#8ce5bd','#bd9aff'];
  const [green,purple]=colours, grey='#38383e';
  const start='<g font-family="monospace" font-size="13" fill="#cccdd5">';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
  const line=(x,y,r,v,c=grey,w=1)=>'<path d="M'+x+' '+y+' L'+r+' '+v+'" stroke="'+c+'" stroke-width="'+w+'"/>';
  const dot=(x,y,c,r=4.3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="#050506" stroke-width="1.4"/>';
  const trace=(pts,c,w=2)=>'<polyline fill="none" stroke="'+c+'" stroke-width="'+w+'" points="'+pts.join(' ')+'"/>';

  let root=false, measure='dm';
  const left=64, width=466;
  function shape() {
    const a=root ? pairs[1][0].a : val('split')/1000;
    const L=Math.log(1.5), g2=189*Math.PI**2/256, norm=Math.sqrt(3*L/g2);
    const n=2048, dt=1/n;
    let lastD=0,lastWeighted=0,I=0,C=0;
    const X=x=>left+width*x, Y=y=>134-222*y;
    const wave=[],integral=[];
    for (let i=0;i<=n;i++) {
      const x=i/n, angle=Math.PI*(2*x-(x>.5?1:0));
      const sine=Math.sin(angle), amp=norm*(x<=.5?Math.sqrt(a):-Math.sqrt(1-a));
      const f=amp*sine**6;
      const D=(amp*12*Math.PI*sine**5*Math.cos(angle))**2/6;
      I+=dt*(D+lastD)/2;
      const weighted=1.5*Math.expm1(I)*f;
      C+=dt*(weighted+lastWeighted)/2;
      lastD=D; lastWeighted=weighted;
      if(i%8===0){
        wave.push(X(x)+','+Y(f));
        integral.push(X(x)+','+Y(10*C));
      }
    }
    let html=start;
    for(const y of [-.4,-.2,0,.2,.4])html+=line(left,Y(y),530,Y(y),y?grey:'#888894')+label(53,Y(y)+5,shown(y),'end');
    for(const x of [0,.25,.5,.75,1])html+=line(X(x),16,X(x),250)+label(X(x),267,shown(x));
    get('shapePlot').innerHTML=html+label(554,267,'t','end')+trace(wave,green,2.6)+trace(integral,purple,2.6)+dot(530,Y(10*C),purple,5)+'</g>';
    put('splitOut',root?'a* ≈ '+fmt(a,8):fmt(a,3));
    get('split').setAttribute('aria-valuetext',get('splitOut').textContent);
    put('momentA',root?'0':fmt(C,7));
    put('powerC',root?'w⁴':'w³');
    pressed('split',root?'root':val('split'));
    put('shapeHint',root?t('В выбранном семействе существует ровно один корень. При нём главный вклад исчезает, но на краю волны остаётся излучение. График использует округлённую настройку.','There is exactly one root in this family. It removes the leading response, leaving radiation at the edge. The graph uses a rounded setting.'):
      t('Для любой фиксированной настройки вне корня при достаточно малой ширине w действует закон третьей степени. Ползунок меняет форму, кнопка «Компенсация» выбирает точный корень.','Any fixed setting away from the root gives a cubic law for sufficiently small width w. Move the slider to change the profile or use Cancellation for the exact root.'));
  }

  function paintSeries(id,series,xs,ys,X,Y,i,legend,ytext,bottom){
    let html=start;
    for(const y of ys) html+=line(left,Y(y),530,Y(y))+label(54,Y(y)+5,ytext(y),'end');
    for(const x of xs) html+=label(X(x),bottom,shown(x));
    html+=label(557,bottom,legend,'end')+line(X(xs[i]),13,X(xs[i]),bottom-20,'#9f9fa9',1.3);
    series.forEach((values,h)=>{
      const pt=values.map((y,j)=>X(xs[j])+','+Y(y));
      html+=trace(pt,colours[h],2.35);
      for(let j=0;j<values.length;j++) html+=dot(X(xs[j]),Y(values[j]),colours[h],i===j?6:3.8);
    });
    get(id).innerHTML=html+'</g>';
  }

  function runs() {
    const mass=measure==='dm', i=val('size'), row=pairs[0][i];
    const ticks=mass?[-27,-24,-21,-18,-15,-12,-9]:[-16,-14,-12,-10,-8,-6,-4];
    const X=k=>left+width*(k-3)/11;
    const Y=q=>240-214*(q-ticks[0])/(ticks.at(-1)-ticks[0]);
    paintSeries('samplePlot',pairs.map(rows=>rows.map(r=>Math.log10(r[measure]))),pairs[0].map(r=>r.k),ticks,X,Y,i,'k',y=>'10'+power(y),268);
    pressed('measure',measure);
    put('quantity',mass?'Δm = 1 − rₐ / 2':'max |φ|');
    put('sizeOut','1 / '+1/row.w);
    get('size').setAttribute('aria-valuetext',get('sizeOut').textContent);
    put('halfC',scientific(row[measure]));
    put('tuneA',scientific(pairs[1][i][measure]));
    put('runsHint',mass?t('Когда ширина уменьшается вдвое, остаток массы уменьшается примерно в 8 раз для равных частей и в 16 раз при компенсации. Часть этой энергии затем поглощается.','Halving the width reduces residual mass by about 8× for equal lobes and 16× at cancellation. Some of this energy is subsequently absorbed.'):
      t('Максимум поля на одном сечении убывает примерно в 2,83 и 5,66 раза при каждом делении ширины пополам. Этот максимум не равен сумме показаний движущегося прибора.','Halving the width reduces the peak field by factors of roughly 2.83 and 5.66. This is a peak on a single slice, distinct from a moving detector’s cumulative reading.'));
  }

  function energy() {
    const j=113/58320, i=val('time'), rates=samples.map(r=>r.q/j);
    const xs=samples.map(r=>r.s);
    paintSeries('fluxPlot',[rates,rates.map(r=>1-r)],xs,[0,.25,.5,.75,1],
      x=>left+width*xs.indexOf(x)/(xs.length-1),y=>196-175*y,i,'s',y=>100*y+'%',225);
    pressed('time',i);
    put('timeOut',xs[i]); get('time').setAttribute('aria-valuetext',String(xs[i]));
    put('absorbedC',pct(rates[i]));
    put('leftA',pct(1-rates[i]));
  }
  for (const [id,update] of [['split',shape],['size',runs],['time',energy]]) {
    get(id).addEventListener('input',()=>{ if(id==='split')root=false; update(); });
    update();
  }
  for (const name of ['split','time','measure']) {
    document.querySelectorAll('[data-'+name+']').forEach(b=>b.addEventListener('click',()=>{
      const v=b.dataset[name];
      if(name==='split'){root=v==='root'; get(name).value=root?850:v; shape();}
      if(name==='measure'){measure=v; runs();}
      if(name==='time'){get(name).value=v; energy();}
    }));
  }
  get('samplePlot').addEventListener('click',ev=>{
    const svg=get('samplePlot');
    const pos=new DOMPoint(ev.clientX,ev.clientY).matrixTransform(svg.getScreenCTM().inverse());
    const k=3+11*(pos.x-left)/width;
    const dist=pairs[0].map(r=>Math.abs(k-r.k));
    get('size').value=dist.indexOf(Math.min(...dist)); runs();
  });
})();
