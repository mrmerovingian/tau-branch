(() => {
  'use strict';
  const {runs,shapes} = window.cosmicData;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'55');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
  const power = num => String(num).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('');
  const scientific = num => {
    const [m,e]=num.toExponential(3).split('e');
    return shown(m)+' × 10'+power(Number(e));
  };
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


  let part=2, measure='maxphi';
  const left=64, width=466;
  function shape() {
    const profile=shapes[part], row=runs[part][0];
    const X=x=>left+width*x, Y=y=>123-201*y;
    let html=start;
    for(const y of [-.4,-.2,0,.2,.4])html+=line(left,Y(y),530,Y(y),y?grey:'#888894')+label(53,Y(y)+5,shown(y),'end');
    for(const x of [0,.25,.5,.75,1])html+=line(X(x),14,X(x),225)+label(X(x),247,shown(x));
    for(let j=0;j<profile.length-1;j+=96) {
      const c=j%192?purple:green;
      const pts=profile.slice(j,j+97).map(([x,y])=>X(x)+','+Y(y));
      html+='<polygon fill="'+c+'" opacity=".13" points="'+pts.join(' ')+'"/>'+trace(pts,c,2.6);
    }
    get('shapePlot').innerHTML=html+label(553,247,'t','end')+'</g>';
    put('momentC',part===0?fmt(row.Cm,7):part===1?'≈ 0':'0');
    put('weightA',part===2?'0':fmt(row.Ck,7));
    pressed('form',part);
    put('pulseHint',[
      t('Равные противоположные части имеют суммарную площадь нуль. Гравитация придаёт им разные веса, оба момента остаются.','Equal opposite lobes have zero total area. Gravity gives them different weights, leaving both moments nonzero.'),
      t('Настройка первой части убирает вклад накопленной массы. У второго момента остаётся положительное значение.','Tuning the first lobe removes the accumulated mass term. The second moment remains positive.'),
      t('Точные пропорции обнуляют оба момента. В узкой полосе у края сохраняется слабая волна.','The exact widths cancel both moments. A weak wave survives in a narrow layer near the edge.')
    ][part]);
  }
  function paintSeries(id,series,xs,ys,X,Y,i,legend,ytext,bottom){
    let html=start;
    for(const y of ys) html+=line(left,Y(y),530,Y(y))+label(55,Y(y)+5,ytext(y),'end');
    for(const x of xs) html+=label(X(x),bottom,shown(x));
    html+=label(557,bottom,legend,'end')+line(X(xs[i]),13,X(xs[i]),bottom-20,'#9f9fa9',1.3);
    series.forEach((values,h)=>{
      const pt=values.map((y,j)=>X(xs[j])+','+Y(y));
      html+=trace(pt,colours[h],2.35);
      for(let j=0;j<values.length;j++) html+=dot(X(xs[j]),Y(values[j]),colours[h],i===j?6:3.8);
    });
    get(id).innerHTML=html+'</g>';
  }


  function plotRuns(){
    const i=val('size'), row=runs[0][i];
    const field=measure==='maxphi', core=measure==='dm_core';
    const ticks=field?[-16,-14,-12,-10,-8,-6,-4]:
      core?[-32,-28,-24,-20,-16,-12,-8]:[-27,-24,-21,-18,-15,-12,-9];
    const X=k=>left+width*(k-3)/11;
    const Y=q=>240-216*(q-ticks[0])/(ticks.at(-1)-ticks[0]);
    paintSeries('samplePlot',runs.map(rows=>rows.map(r=>Math.log10(r[measure]))),runs[0].map(r=>r.k),ticks,X,Y,i,'k',y=>'10'+power(y),268);
    pressed('measure',measure);
    put('quantity',field?'max |φ|':core?'m(A) − m(3)':'1 − m(3)');
    put('sizeOut','1 / '+1/row.w);
    get('size').setAttribute('aria-valuetext',get('sizeOut').textContent);
    ['equalC','mass','dualA'].forEach((id,j)=>put(id,scientific(runs[j][i][measure])));
    put('runsHint',field?t('Один нулевой момент уменьшает амплитуду. Только при двух нулях меняется степень ширины с 3/2 на 5/2.','Cancelling one moment reduces the amplitude. Cancelling both changes the power of the width from 3/2 to 5/2.'):
      core?t('До луча A от внутреннего края оболочки при двух нулях дефицит имеет порядок не выше w⁵. На сетке видна пятая степень.','Up to ray A from the inner edge of the shell, the deficit with two cancellations is at most of order w⁵. The points show fifth-power scaling.'):
      t('С учётом тонкого слоя рядом с краем порядок дефицита меняется с w³ на w⁴.','Including the narrow edge layer, the mass deficit changes from order w³ to w⁴.'));
  }
  function edge(){
    const R=val('radius'), H2=1/216, F=r=>1-2/r-H2*r*r;
    const K=r=>r===6?0:-H2*(1/r**3-H2)/(2*F(r)**2*504);
    const tenth=-3/(216*864*504), X=r=>left+width*(r-4)/4, Y=k=>211-49*(k+3);
    let svg=start;
    for(const k of [-3,-2,-1,0,1])svg+=line(left,Y(k),530,Y(k),k?grey:'#9c9ca7')+label(53,Y(k)+5,shown(k),'end');
    for(let r=4;r<=8;r+=1)svg+=line(X(r),15,X(r),215)+label(X(r),238,r);
    for(const [offset,c] of [[4,purple],[6,green]]) {
      svg+=trace(Array.from({length:201},(_,i)=>{
        const r=offset+i/100;
        return X(r)+','+Y(K(r)*1e7);
      }),c,2.5);
    }
    svg+=line(X(R),14,X(R),216,'#b5b5ba')+dot(X(R),Y(K(R)*1e7),'#fff',5);
    get('responsePlot').innerHTML=svg+label(556,238,'R','end')+'</g>';
    put('radiusOut',fmt(R,2));pressed('radius',R);
    put('degreeC',R===6?'x¹⁰':'x⁹');
    put('coeffA',scientific(R===6?tenth:K(R)));
    put('responseHint',R===6?t('Девятая степень исчезает. Первым остаётся отрицательный член десятой степени.','The ninth-order term vanishes. A negative tenth-order term survives.'):
      R<6?t('Внутри статического радиуса знак первого отклика противоположен знаку исходного края.','Inside the static radius the first response has the opposite sign to the input edge.'):
        t('Снаружи статического радиуса первый отклик сохраняет знак исходного края.','Outside the static radius the first response has the same sign as the input edge.'));
  }
  function plateau(){
    const h=val('flat'), X=x=>left+width*(x+1)/2, Y=y=>202-178*(y-1);
    let svg=start;
    for(const k of [1,1.25,1.5,1.75,2])svg+=line(left,Y(k),530,Y(k))+label(52,Y(k)+5,shown(k),'end');
    for(const x of [-1,-.5,0,.5,1])svg+=line(X(x),18,X(x),210)+label(X(x),228,shown(x));
    const pts=Array.from({length:401},(_,i)=>{
      const x=i/200-1, y=Math.abs(x)-h;
      return X(x)+','+Y(1+(y>0?y*y*Math.exp(-.1/y):0));
    });
    svg+=trace(pts,purple,2.8);
    if(h>0)svg+='<rect x="'+X(-h)+'" y="18" width="'+(width*h)+'" height="184" fill="'+green+'" opacity=".065"/>'+line(X(-h),202,X(h),202,green,3.5);
    for(const x of new Set([-h,h]))svg+=dot(X(x),202,green,4.8);
    get('potentialPlot').innerHTML=svg+label(556,228,'φ','end')+'</g>';
    pressed('flat',h);put('flatOut',fmt(h,2));
    put('verdict',h===0?t('Только φ = 0. Непостоянный непрерывный след исключён.','Only φ = 0 is possible. A nonconstant continuous trace is excluded.'):
      t('Допустим непостоянный след в пределах интервала ','A nonconstant trace is possible within ')+
      '['+fmt(-h,2)+' … '+fmt(h,2)+t(']. Энергия вакуума остаётся одной и той же.',']. The vacuum energy stays constant.'));
  }
  for (const [id,update] of [['size',plotRuns],['radius',edge],['flat',plateau]]) {
    get(id).addEventListener('input',update);update();
  }
  shape();
  for(const name of ['form','measure','radius','flat']) {
    document.querySelectorAll('[data-'+name+']').forEach(b=>b.addEventListener('click',()=>{
      const v=b.dataset[name];
      if(name==='form'){part=Number(v);shape();}
      if(name==='measure'){measure=v;plotRuns();}
      if(name==='radius'){get(name).value=v;edge();}
      if(name==='flat'){get(name).value=v;plateau();}
    }));
  }
  get('samplePlot').addEventListener('click',ev=>{
    const svg=get('samplePlot');
    const pos=new DOMPoint(ev.clientX,ev.clientY).matrixTransform(svg.getScreenCTM().inverse());
    const k=3+11*(pos.x-left)/width;
    const dist=runs[0].map(r=>Math.abs(k-r.k));
    get('size').value=dist.indexOf(Math.min(...dist)); plotRuns();
  });
})();
