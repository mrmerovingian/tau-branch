(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'66');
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



  const X=u=>76+416*u;
  function chart(lo,hi,axis,decimals,horizontal){
    const Y=v=>220-196*(v-lo)/(hi-lo);
    let s=start;
    for(let i=0;i<=4;i++){
      const v=lo+(hi-lo)*i/4;
      s+=line(X(0),Y(v),X(1),Y(v))+label(65,Y(v)+5,fmt(v,decimals),'end');
      s+=label(X(i/4),247,horizontal(i/4));
    }
    s+=label(552,247,axis,'end');
    return [s,Y];
  }

  // Solve the vacuum equation on the lower branch, in units of 3M.
  function horizon(m,fraction){
    let lo=2/3,hi=1;
    for(let i=0;i<55;i++){
      const x=(lo+hi)/2;
      if(3*x-2 < fraction*x**3)lo=x;else hi=x;
    }
    return fraction===1 ? 3*m : 3*m*(lo+hi)/2;
  }
  const examples=[
    {rho:.5,max:.25},
    {rho:.8,max:.25,m:2/3},
    {rho:.497,max:1/9,m:1}
  ];
  let current=0;
  function read(x){
    const {rho,max,m}=examples[current],cosmo=x*max;
    const b=m?horizon(m,x):2;
    const left=-Math.log(rho)-cosmo*(1-rho*rho)/2;
    const right=Math.log(b)-cosmo*(b*b-1)/2;
    const A=2*(b+rho-2*rho*rho+2*rho*Math.log(rho));
    return {left,right,cosmo,b,rho,m:m||b*(1-cosmo*b*b/3)/2,
      star:Math.max(left,right),P:Math.sqrt(A)/rho};
  }
  function shift(){
    const u=val('cosmo')/1000;
    const v=read(u);
    const {rho,max}=examples[current];
    put('param','ρ = '+fmt(rho,3)+'     ·     Λ < '+(current===2?'1/9':fmt(max,2)));
    pressed('case',current);
    put('cosmoOut',fmt(v.cosmo,6));
    get('cosmo').setAttribute('aria-valuetext','Λ = '+fmt(v.cosmo,6));
    put('mass',fmt(v.m,6));put('radius',fmt(v.b,6));
    put('starC',fmt(v.star,6));put('heightA',fmt(v.P,6));
    const notes=[
      t('При постоянном B обе границы убывают. Высота плато P остаётся прежней.','At fixed B both thresholds fall. The plateau height P stays constant.'),
      t('Порог сначала растёт, затем убывает. Максимум достигается при B = √3. Высота плато P растёт на всём интервале.','The threshold first rises, then falls. It peaks at B = √3. Plateau height P rises throughout.'),
      t('Стороны дважды меняются местами. Оба пересечения проверены рациональными оценками.','The two sides switch twice. Rational bounds confirm both crossings.')
    ];
    put('explain',notes[current]+'  λL = '+fmt(v.left,6)+'     ·     λR = '+fmt(v.right,6));
    const [lo,hi]=[[.30,.70],[.16,.36],[.65,.702]][current];
    let [s,Y]=chart(lo,hi,'Λ',current===2?3:2,x=>fmt(max*x,3));
    const grid=Array.from({length:401},(_,i)=>read(i/400));
    for(const [key,colour] of [['left',green],['right',purple]]){
      s+=trace(grid.map((e,i)=>X(i/400)+','+Y(e[key])),colour,2.5);
    }
    s+=line(X(u),24,X(u),220,'#999')+dot(X(u),Y(v.left),green)+dot(X(u),Y(v.right),purple);
    get('shiftPlot').innerHTML=s+'</g>';
  }
  const rows=window.kottlerData;
  const unit=x=>(x-.39)/.27;
  function value(){
    const i=val('joint'),row=rows[i];
    pressed('sample',i);
    put('jointOut',fmt(row.lam,6));
    get('joint').setAttribute('aria-valuetext','λ = '+fmt(row.lam,6));
    put('resultC',fmt(row.coeff,7));
    put('lossA',fmt(rows[272].coeff-row.coeff,9));
    const msg=row.mu_r>0 ?
      t('Оба участка ограничивают изменение поля.','Both intervals limit field variation.') :
      row.mu_l>0 ?
      t('Ограничение действует только на участке от ρ до 1.','Only the interval from ρ to 1 still limits the result.') :
      t('Плато достигнуто. Усиление допустимых приливов уже не меняет P.','Plateau reached. Increasing the tidal cap no longer changes P.');
    put('status',msg+'  λ* = '+fmt(rows[230].lam,6));
    let [s,Y]=chart(3.204,3.236,'λ',3,x=>fmt(.39+.27*x,4));
    const threshold=X(unit(rows[230].lam));
    s+=line(threshold,24,threshold,220,pink,1.5);
    s+=trace(rows.map(z=>X(unit(z.lam))+','+Y(z.coeff)),green,2.5);
    s+=dot(X(unit(row.lam)),Y(row.coeff),row.mu_l===0?pink:green,5.6);
    get('valuePlot').innerHTML=s+'</g>';
  }
  function wire(group,input,plot,callback,choose,project){
    get(input).addEventListener('input',callback);
    document.querySelectorAll('[data-'+group+']').forEach(b=>b.addEventListener('click',()=>{
      choose(Number(b.dataset[group]));callback();
    }));
    const target=get(plot);
    function locate(event){
      const box=target.getBoundingClientRect();
      const u=(560*(event.clientX-box.left)/box.width-76)/416;
      get(input).value=project(Math.min(1,Math.max(0,u)));
      callback();
    }
    target.addEventListener('pointerdown',e=>{
      target.setPointerCapture(e.pointerId);locate(e);
    });
    target.addEventListener('pointermove',e=>{if(target.hasPointerCapture(e.pointerId))locate(e);});
    callback();
  }
  wire('case','cosmo','shiftPlot',shift,k=>{current=k;},x=>Math.round(x*1000));
  wire('sample','joint','valuePlot',value,k=>{get('joint').value=k;},x=>
    rows.reduce((j,r,i)=>Math.abs(unit(r.lam)-x)<Math.abs(unit(rows[j].lam)-x)?i:j,0));
  function bounds(t){
    // Solve (58) directly for u. This remains stable near the double root.
    const epsilon=10**(-t),root=Math.sqrt(epsilon);
    let lo=0,hi=.2;
    for(let i=0;i<55;i++){
      const u=(lo+hi)/2;
      if(u*u*(3-u)<epsilon*(1-u)**3)lo=u;else hi=u;
    }
    const u=(lo+hi)/2,q=10*(-Math.log1p(-u)-u+u*u/2);
    const A=4-2*Math.LN2;
    return [(4*u-A*q)/root,(4*u+A*3.75*epsilon/.8)/root];
  }
  function merge(){
    const tick=val('power'), u=(tick-2)/8;
    put('powerOut',shown((10**(-tick)).toExponential(3)));
    get('power').setAttribute('aria-valuetext','ε = '+(10**(-tick)).toPrecision(4));
    pressed('zoom',tick);
    const [low,high]=bounds(tick);
    put('floorC',fmt(low,8));put('roofA',fmt(high,8));
    let [s,Y]=chart(1.2,3.6,'ε',2,x=>['10⁻²','10⁻⁴','10⁻⁶','10⁻⁸','10⁻¹⁰'][x*4]);
    s+=line(X(0),Y(4/Math.sqrt(3)),X(1),Y(4/Math.sqrt(3)),pink,4);
    s+=line(X(u),24,X(u),220,'#999');
    const rows=Array.from({length:201},(_,i)=>bounds(2+i/25));
    [green,purple].forEach((c,j)=>{
      s+=trace(rows.map((z,i)=>X(i/200)+','+Y(z[j])),c,1.9);
      s+=dot(X(u),Y([low,high][j]),c);
    });
    get('mergePlot').innerHTML=s+'</g>';
  }
  wire('zoom','power','mergePlot',merge,x=>{get('power').value=x;},x=>2+8*x);
})();
