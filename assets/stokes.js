(() => {
  'use strict';
  const {points,certs,examples}=window.stokesData,ru=document.documentElement.lang==='ru';
  const $=id=>document.getElementById(id),val=id=>$(id).value;
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>ru?r:e;
  const fmt=(x,d=3)=>x.toFixed(d).replace('.',ru?',':'.').replace('-','−');
  let selected=[],hits=[],cert,pixels=[];
  function plane(id,pts,extra){
    const el=$(id),w=el.clientWidth,h=el.clientHeight,dpr=window.devicePixelRatio||1;
    el.width=Math.round(w*dpr);el.height=Math.round(h*dpr);
    const c=el.getContext('2d');
    c.setTransform(dpr,0,0,dpr,0,0);
    const left=50,right=w-14,top=20,bottom=h-41;
    const xs=pts.map(p=>p[0]),ys=pts.map(p=>p[1]);
    const xmax=Math.max(...xs),xmin=Math.min(...xs),ymax=Math.max(...ys),ymin=Math.min(...ys);
    const xmid=(xmin+xmax)/2,ymid=(ymin+ymax)/2;
    const k=.88*Math.min((right-left)/(xmax-xmin+2*extra),(bottom-top)/(ymax-ymin+2*extra));
    const X=x=>(left+right)/2+k*(x-xmid),Y=y=>(bottom+top)/2-k*(y-ymid);
    const step=[.01,.02,.05,.1,.2,.25,.5,1,2,4].find(z=>z*k>=(w<400?50:64))||5;
    const grid=(x,y,u,v,highlight)=>{
      c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.strokeStyle=highlight?'#505056':'#25252a';c.stroke();
    };
    c.font='12px Menlo,monospace';c.fillStyle='#bdbdc6';c.textAlign='center';
    for(let i=Math.ceil((xmid-(right-left)/2/k)/step);X(i*step)<=right;i++){
      const x=X(i*step);grid(x,top,x,bottom,!i);c.fillText(fmt(i*step,step<.1||step===.25?2:1),x,bottom+16);
    }
    c.textAlign='right';
    for(let i=Math.ceil((ymid-(bottom-top)/2/k)/step);Y(i*step)>=top;i++){
      const y=Y(i*step);grid(left,y,right,y,!i);c.fillText(fmt(i*step,step<.1||step===.25?2:1),left-5,y+4);
    }
    c.fillText('100Q/I',right,h-2);c.fillText('100U/I',left,11);
    c.save();c.beginPath();c.rect(left,top,right-left,bottom-top);c.clip();
    function dot(x,y,r,color,fill){
      c.beginPath();c.arc(X(x),Y(y),r,0,Math.PI*2);
      if(fill){c.fillStyle=fill;c.fill();}
      if(color){c.strokeStyle=color;c.lineWidth=1.5;c.stroke();}
    }
    return {c,X,Y,k,dot};
  }
  function strip(){
    const {c,X,Y,k,dot}=plane('stokesPlane',selected,0);
    const {nx,ny,radius,offset}=cert;
    c.save();c.translate(X(nx*offset),Y(ny*offset));c.rotate(Math.atan2(nx,ny));
    const r=k*radius,l=5*c.canvas.width;
    c.fillStyle='#8ce5bd0b';c.fillRect(-l,-r,2*l,2*r);
    for(const v of [-r,r,0]){
      c.strokeStyle=v?'#8ce5bd93':'#eeeeeeac';c.setLineDash(v?[]:[5,5]);
      c.beginPath();c.moveTo(-l,v);c.lineTo(l,v);c.stroke();
    }
    c.restore();
    pixels=selected.map(([x,y])=>{
      const active=Math.abs(Math.abs(x*nx+y*ny-offset)-radius)<1e-9;
      dot(x,y,active?4:2.2,null,active?'#8ce5bd':'#ffffff9a');
      return [X(x),Y(y)];
    });
    const index=+val('exposure')-1,[x,y,,day,time]=selected[index];
    dot(x,y,7,'#ff85c6');c.restore();
    put('when',day);put('q',fmt(x,4));put('u',fmt(y,4));
    put('exposureOut',(index+1)+' / '+selected.length+' · '+time);
  }
  $('stokesPlane').addEventListener('click',e=>{
    const box=e.currentTarget.getBoundingClientRect(),x=e.clientX-box.left,y=e.clientY-box.top;
    const distances=pixels.map(([u,v])=>(x-u)**2+(y-v)**2);
    $('exposure').value=1+distances.indexOf(Math.min(...distances));strip();
  });
  function sample(){
    const name=val('sample'),dates=new Set();
    selected=points.filter(([x,y,e,date,,cy])=>{
      if(name==='daily'){if(dates.has(date))return false;dates.add(date);return true;}
      if(name==='late')return cy>2;
      if(name==='precise')return e<=.05;
      if(name==='quiet')return e<=.05&&Math.hypot(x,y)<=.5;
      if(name==='march')return date>='2010-03-15'&&date<='2010-03-21';
      if(name.startsWith('omit'))return name!=='omit'+cy;
      return name==='all'||name==='cycle'+cy;
    });
    cert=certs.find(r=>r.sample===name);
    if(cert.n!==selected.length)throw new Error('Unexpected sample');
    $('exposure').max=cert.n;
    $('exposure').value=selected.findIndex(([x,y])=>Math.abs(Math.abs(x*cert.nx+y*cert.ny-cert.offset)-cert.radius)<1e-9)+1;
    put('widthResult',fmt(cert.radius,6));put('specN',cert.n);strip();
  }
  function triple(){
    const [mode,tol,...ids]=hits[+val('triple')-1],pts=ids.map(i=>points[i]);
    const radii=pts.map(p=>mode==='uniform'?tol:mode==='scaled'?tol*p[2]:.05+44*tol*Math.hypot(p[0],p[1])/1260);
    const {c,X,Y,k,dot}=plane('triPlane',pts,Math.max(...radii));
    c.beginPath();for(const [x,y] of pts)c.lineTo(X(x),Y(y));
    c.closePath();c.strokeStyle='#9b9ba5';c.setLineDash([3,4]);c.stroke();c.setLineDash([]);
    c.textAlign='center';
    pts.forEach(([x,y,,date],i)=>{
      const color=['#8ce5bd','#bd9dfc','#ff85c6'][i],letter='ABC'[i];
      dot(x,y,k*radii[i],color,color+'22');dot(x,y,3,null,color);
      c.fillStyle=color;c.fillText(letter,X(x)+10,Y(y)-5);put('date'+letter,date);
    });
    c.restore();put('tripleOut',val('triple')+' / '+hits.length);
  }
  function tolerance(){
    const choice=val('tolerance'),angle=choice.startsWith('a');
    hits=examples.filter(([mode,tol])=>angle?mode==='angle'&&tol===+choice.slice(1):mode!=='angle'&&tol===+choice);
    put('convention',angle?t('Своя прямая в каждом цикле. Допуск 0,05 п. п. дополнен поворотом угла поляризации для каждого спектра.','One line per cycle. A separate polarisation angle error for each spectrum is allowed in addition to 0.05 pp.'):t('Одна прямая для всех десяти циклов.','One line for all ten cycles.'));
    $('triple').max=hits.length;$('triple').value=1;
    put('violations','≥ '+hits.length+' / 389');triple();
  }
  $('sample').onchange=sample;$('exposure').oninput=strip;
  $('tolerance').onchange=tolerance;$('triple').oninput=triple;
  window.addEventListener('resize',()=>{strip();triple();});
  sample();tolerance();
})();
