'use strict';
const nullView={
  // Rows of the map are ordered by U=-60..0, each with v=0,2,...,200.
  map(grid,mixed,sign){
    const cells=[];
    let peak=0;
    for(let i=1;i<=60;i++){
      for(let j=1;j<=100;j++){
        const k=i*101+j,a=grid[k],b=grid[k-1],c=grid[k-101],d=grid[k-102];
        const value=sign*(mixed ? ((a-b)-(c-d))/2 : (a+b+c+d)/4);
        cells.push(value);
        peak=Math.max(peak,Math.abs(value));
      }
    }
    return {cells,peak};
  },
  read(p,ref,sign,mode){
    const [v,phi,logW,mJ,mE,,du,dv]=p;
    const log=x=>Math.log10(Math.max(1e-300,Math.abs(x)));
    if(mode==='weyl')return [v,sign*phi,logW,ref[2],10**logW,10**ref[2]];
    if(mode==='grad')return [v,sign*phi,log(du),log(dv),sign*du,sign*dv];
    return [v,sign*phi,log(mJ),log(mE),mJ,mE];
  }
};
if(typeof module!=='undefined')module.exports=nullView;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id),put=(id,x)=>$(id).textContent=x;
  const selected=name=>document.querySelector(`input[name="${name}"]:checked`).value;
  const data=window.nullData,mint='#8ce5bd',violet='#bd9aff',gray='#aaaab3';
  const fmt=x=>String(x).replace('-','−');
  function sci(x){
    if(x===0)return '0';
    if(Math.abs(x)>=.01 && Math.abs(x)<1000)return fmt(x.toPrecision(3));
    const [m,n]=x.toExponential(2).split('e');
    const power=String(+n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
    return +n===0 ? fmt(m) : fmt(m)+' × 10'+power;
  }
  function frame(id,xmax,low,high){
    const canvas=$(id),w=canvas.clientWidth,h=canvas.clientHeight,d=window.devicePixelRatio||1;
    canvas.width=Math.round(w*d);canvas.height=Math.round(h*d);
    const ctx=canvas.getContext('2d');
    ctx.setTransform(d,0,0,d,0,0);
    ctx.font='12px Menlo,monospace';ctx.lineJoin='round';
    const l=38,r=w-30,t=14,b=h-30;
    const X=v=>l+(r-l)*v/xmax,Y=y=>b-(b-t)*(y-low)/(high-low);
    function text(x,y,s,align='center',color=gray){
      ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(s,x,y);
    }
    function line(points,color,width=1,dash=[]){
      ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);ctx.beginPath();
      points.forEach(([x,y])=>ctx.lineTo(x,y));
      ctx.stroke();ctx.setLineDash([]);
    }
    function axes(ny,grid,start=low){
      const nx=w<440?2:4;
      for(let i=0;i<=nx;i++){
        const v=xmax*i/nx,x=X(v);
        if(grid)line([[x,t],[x,b]],'#222227');
        text(x,h-7,v);
      }
      text(w-1,h-7,'v','right','#fff');
      for(let i=0;i<=ny;i++){
        const level=start+(high-start)*i/ny,y=Y(level);
        if(grid)line([[l,y],[r,y]],level===0?'#4a4a51':'#29292f');
        text(l-8,y+4,fmt(Math.round(level)),'right');
      }
    }
    return {ctx,w,X,Y,t,b,l,r,text,line,axes};
  }
  function history(){
    const model=selected('source'),ray=selected('ray'),sign=selected('bit')==='1'?1:-1;
    const mode=$('quantity').value,ref=data.blank.rays[ray];
    const points=data[model].rays[ray].map((p,i)=>nullView.read(p,ref[i],sign,mode));
    const i=Number($('nullTime').value)/10,p=points[i],one=model==='directed';
    let low,high,n,legends,labels,note;
    if(mode==='weyl'){
      low=-7;high=one?120:160;n=one?6:4;
      legends=['Signal','No signal'];labels=['𝒲 with signal','𝒲 without signal'];
      note='The squared Weyl tensor 𝒲 is measured in units of 1 / R_b⁴. A rise of one unit on the vertical axis represents a tenfold increase.';
    }else if(mode==='grad'){
      const logs=points.flatMap(p=>p.slice(2,4));
      low=2*Math.floor(Math.min(...logs)/2);high=2*Math.ceil(Math.max(...logs)/2);
      n=(high-low)/2;
      legends=['Along U','Along v'];labels=['∂χ / ∂U','∂χ / ∂v'];
      note='The plot shows the absolute values of the derivatives of the transformed field χ along both null directions. The table retains their signs.';
    }else{
      low=-5;high=one?25:65;n=one?6:7;
      legends=['Physical','Transformed'];labels=['Mass m','Mass m̄'];
      note='The plot shows the absolute values of the Misner–Sharp masses in both metrics. The table retains their signs. The local mass m does not give the total mass of the black hole.';
    }
    const g=frame('history',2800,low,high),{ctx,X,Y,t,b,l,r}=g;
    const colors=[mint,violet];
    g.axes(n,true,mode==='weyl'?0:low);
    ctx.save();ctx.beginPath();ctx.rect(l-4,t-4,r-l+8,b-t+8);ctx.clip();
    for(const k of [0,1]){
      g.line(points.map(a=>[X(a[0]),Y(a[k+2])]),colors[k],k?1.8:2.5,k?[6,5]:[]);
    }
    g.line([[X(p[0]),t],[X(p[0]),b]],'#e2e2e7',1,[3,4]);
    for(const k of [0,1]){
      ctx.fillStyle=colors[k];ctx.beginPath();ctx.arc(X(p[0]),Y(p[k+2]),4,0,2*Math.PI);ctx.fill();
      put('legend'+'AB'[k],legends[k]);put('label'+'AB'[k],labels[k]);put('value'+'AB'[k],sci(p[k+4]));
    }
    ctx.restore();
    put('stamp',p[0]);put('amplitude',sci(p[1]));put('plotNote',note);
    $('history').setAttribute('aria-label',`${$('quantity').selectedOptions[0].text}. Ray U = ${ray}, v = ${p[0]}. ${labels[0]} ${sci(p[4])}. ${labels[1]} ${sci(p[5])}.`);
  }
  function surface(){
    const model=selected('source'),bit=selected('bit'),mixed=selected('layer')==='mixed';
    const {cells,peak}=nullView.map(data[model].grid,mixed,bit==='1'?1:-1);
    const g=frame('surface',200,-60,0),{ctx,X,Y}=g;
    const layer=ctx.createImageData(100,60);
    cells.forEach((x,i)=>{
      const rgb=x>=0?[140,229,189]:[255,133,198],strength=Math.sqrt(Math.abs(x)/peak);
      const k=((59-Math.floor(i/100))*100+i%100)*4;
      for(let j=0;j<3;j++)layer.data[k+j]=14+(rgb[j]-14)*strength;
      layer.data[k+3]=255;
    });
    const tmp=document.createElement('canvas');tmp.width=100;tmp.height=60;
    tmp.getContext('2d').putImageData(layer,0,0);
    ctx.drawImage(tmp,g.l,g.t,g.r-g.l,g.b-g.t);
    g.axes(4,false);g.text(3,18,'U','left','#fff');
    for(const v of [50,100,150])g.line([[X(v),g.t],[X(v),g.b]],'#ffffff18');
    for(const u of [-45,-30,-15])g.line([[g.l,Y(u)],[g.r,Y(u)]],'#ffffff18');
    const title=mixed?'Mixed derivative ∂²ψ / ∂U∂v':'Mean field ψ = rφ in each cell';
    put('mapTitle',title);
    put('mapLegend',(model==='directed'?'Inward emission':'Emission in both directions')+' · bit '+bit);
    put('peakName','Peak magnitude on the map');put('peak',sci(peak));
    $('peak').style.color=cells.find(x=>Math.abs(x)===peak)>0?mint:'#ff85c6';
    put('mapNote',(mixed?'The map shows the mixed finite difference of the wave ψ = rφ on 1 × 2 cells. ':'The map shows the early evolution of the wave. ')+'Brightness is proportional to the square root of the magnitude and is scaled to the map maximum.');
    $('surface').setAttribute('aria-label',title+'. '+$('mapLegend').textContent+'. Peak magnitude '+sci(peak));
  }
  const render=()=>{history();surface()};
  $('nullTime').addEventListener('input',history);
  $('quantity').addEventListener('change',history);
  document.querySelectorAll('input[type=radio]').forEach(e=>e.addEventListener('change',render));
  function locate(e){
    const box=$('history').getBoundingClientRect();
    const v=Math.round(280*(e.clientX-box.left-38)/(box.width-68))*10;
    $('nullTime').value=String(Math.max(0,Math.min(v,2800)));history();
  }
  $('history').addEventListener('pointerdown',locate);
  $('history').addEventListener('pointermove',e=>{if(e.buttons===1)locate(e)});
  window.addEventListener('resize',render);
  render();
})();
