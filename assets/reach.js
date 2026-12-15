(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'74');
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

  const polygon=(points,c)=>'<polygon fill="'+c+'" fill-opacity=".105" points="'+points.join(' ')+'"/>';

  const pi=Math.PI,R=216/(66+6*Math.sqrt(115)),lam=R*R/72,d0=2/R-1+lam/3;
  const detail=x=>Math.abs(x)<.00001 && x!==0 ? shown(x.toExponential(3)) : fmt(x,6);
  // Gauss-Legendre on [0,1]. y = t²(1-q⁴)².
  function quadrature(n){
    const points=[];
    for(let i=1;i<=n;i++){
      let z=Math.cos(pi*(i-.25)/(n+.5)),p;
      for(let step=0;step<15;step++){
        let a=1,b=0;
        for(let j=1;j<=n;j++)[a,b]=[((2*j-1)*z*a-(j-1)*b)/j,a];
        p=n*(z*a-b)/(z*z-1);
        if(Math.abs(a/p)<1e-15)break;
        z-=a/p;
      }
      const q=(1+z)/2;
      points.push([q**4,8*q**3/((1-z*z)*p*p)]);
    }
    return points;
  }
  const nodes=quadrature(112);
  function limits(l,d,t=1,k=Infinity){
    let a=0,h=0;
    for(const [q,g] of nodes){
      const z=1-t+t*q,s=z*(2-z),y=t*t*(1-q)**2;
      const f=t*g/Math.sqrt(d+s*(1-l+l*s*(1-s/3)));
      if(k===Infinity){a+=f;h+=y*f;}
      else {
        const norm=Math.sqrt(y*y+k*k);
        a+=f*k/norm;h+=f*y*y/norm;
      }
    }
    return [a,h];
  }
  const [W,T]=limits(lam,d0);
  const points=Array.from({length:7300},(_,i)=>{
    const y=1-(2*i+1)/7300,p=i*pi*(3-Math.sqrt(5)),s=Math.sqrt(1-y*y);
    return [s*Math.cos(p),y,s*Math.sin(p)];
  });
  function sphere(){
    const x=val('radius')/200,tilt=val('tilt')*pi/180;
    pressed('radius',val('radius'));pressed('tilt',val('tilt'));
    const [rest,time]=limits(lam,d0,Math.sqrt(x));
    const a=Math.max(0,W-rest),c=Math.cos(a),sa=Math.sin(a);
    put('radiusOut',fmt(x,3));put('tiltOut',shown(val('tilt'))+'°');
    put('angle',fmt(a*180/pi,3)+'°');put('left',fmt(time*R,5));put('area',fmt(50*(1-c),4));
    put('hint',x===0?t('При r → 0 физической точки приёма на пределе нет.','There is no physical reception event at the limit r → 0.'):
      t('От старта до приёма пройдёт не более ','The time from emission to reception is at most ')+fmt((T-time)*R,5)+' GM/c³.');
    const C=Math.cos(tilt),S=Math.sin(tilt);
    const xy=(x,y,z)=>[(248+149*x).toFixed(2),(165-149*(y*C-z*S)).toFixed(2),y*S+z*C];
    let art=start+'<circle cx="248" cy="165" r="149.6" fill="#090a0b" stroke="#45484c"/>';
    const groups=['','','',''];
    for(const [u,y,z] of points){
      const [X,Y,Z]=xy(u,y,z);
      if(Z>0)groups[(y<c?2:0)+(Z>.43?1:0)]+='M'+X+' '+Y+'h.1';
    }
    groups.forEach((g,i)=>{if(g)art+='<path d="'+g+'" stroke="'+(i<2?green:pink)+'" stroke-linecap="round" stroke-width="'+(i%2?2.8:1.65)+'" opacity="'+(i%2?.93:.63)+'"/>';});
    for(let i=0;i<8;i++){
      const az=i*pi/4;
      const arc=[];
      for(let j=0;j<=160;j++){
        const p=j*pi/160,[X,Y,Z]=xy(Math.sin(p)*Math.cos(az),Math.cos(p),Math.sin(p)*Math.sin(az));
        if(Z>0)arc.push(X+','+Y);
      }
      if(arc.length>1)art+=trace(arc,'#ffffff35',1);
    }
    let ring='';
    for(let i=0;i<=360;i++){
      const [X,Y,Z]=xy(sa*Math.cos(i*pi/180),c,sa*Math.sin(i*pi/180));
      ring+=(i&&Z>0?'L':'M')+X+' '+Y;
    }
    art+='<path d="'+ring+'" stroke="white" stroke-width="1.7" fill="none"/>';
    art+=line(457,16,457,314,grey,2)+line(449,16,465,16)+line(449,314,465,314);
    const y=16+298*a/pi;
    art+=line(457,16,457,y,green,3)+line(457,y,457,314,pink,3)+dot(457,y,'white',5);
    art+=label(478,21,'0°','start')+label(478,319,'180°','start')+label(478,170,'90°','start');
    get('plot').innerHTML=art+'</g>';
  }
  let drag;
  get('plot').addEventListener('pointerdown',e=>{
    drag=[e.clientX,val('tilt')];get('plot').setPointerCapture(e.pointerId);
  });
  get('plot').addEventListener('pointermove',e=>{
    if(!drag)return;
    get('tilt').value=drag[1]+(e.clientX-drag[0])*220/get('plot').clientWidth;
    sphere();
  });
  get('plot').addEventListener('lostpointercapture',()=>{drag=null;});
  const curve=Array.from({length:201},(_,i)=>i===200?[W,0]:limits(lam,d0,1,(i/(200-i))**2));
  function clocks(){
    const i=val('moment'),k=i/(100-i);
    pressed('moment',i);put('momentOut',i===100?'∞':fmt(k,3));
    const [a,h]=i===100?[W,0]:limits(lam,d0,1,k);
    put('turn',fmt(a,5));put('lifetime',fmt(h*R,5));
    const X=x=>64+x*189,Y=y=>233-y*210;
    let art=start;
    for(const x of [0,.5,1,1.5,2])art+=line(X(x),18,X(x),233)+label(X(x),258,shown(x));
    for(const y of [0,.25,.5,.75,1])art+=line(64,Y(y),520,Y(y))+label(53,Y(y)+4,shown(y),'end');
    const path=curve.map(([l,t])=>X(l)+','+Y(t));
    art+=polygon([...path,'64,233'],green)+trace(path,green,2.2)+label(532,258,'L');
    art+=line(X(a),233,X(a),Y(h),purple,2)+line(64,Y(h),X(a),Y(h),purple,2)+dot(X(a),Y(h),'white',5.5);
    get('trade').innerHTML=art+'</g>';
  }
  function critical(l){
    let lo=0,hi=1;
    for(let i=0;i<52;i++){
      const m=(lo+hi)/2;
      if(limits(l,m)[0]>pi)lo=m;else hi=m;
    }
    return (lo+hi)/2;
  }
  const border=Array.from({length:101},(_,i)=>i?critical(i/100):0);
  function threshold(){
    const l=val('lambda')/100,f=val('fraction')/100,dc=border[val('lambda')],d=f*dc;
    for(const k of ['lambda','fraction']){
      pressed(k,val(k));put(k+'Out',fmt(val(k)/100,2));
    }
    const delta=f===1?0:limits(l,d)[0]-pi;
    put('crit','d∗ = '+detail(dc));put('excess',detail(delta));
    if(f>=1){
      put('after','—');
      put('status',t('При положительном радиусе общего события приёма нет.','There is no common reception event at positive radius.'));
    }else{
      let lo=0,hi=1;
      for(let i=0;i<47;i++){
        const u=(lo+hi)/2;
        if(limits(l,d,u)[0]<delta)lo=u;else hi=u;
      }
      const z=lo*lo;
      put('after',detail(limits(l,d,lo)[1]));
      put('status',t('Сбор требует x ≤ ','Collection requires x ≤ ')+detail(z)+t('. Это необходимое условие для динамической геометрии.','. This is a necessary condition for an evolving geometry.'));
    }
    const X=x=>68+438*x,Y=y=>232-1040*y;
    const path=border.map((v,i)=>X(i/100)+','+Y(v));
    let art=start+polygon([...path,'506,232'],green)+polygon([...path,'506,24','68,24'],pink);
    for(const x of [0,.25,.5,.75,1])art+=line(X(x),24,X(x),232)+label(X(x),260,shown(x));
    for(const y of [0,.05,.1,.15,.2])art+=line(68,Y(y),506,Y(y))+label(58,Y(y)+5,shown(y),'end');
    art+=trace(path,'#ddd',2.2)+line(X(l),Y(d),X(l),Y(dc),purple,2.5)+dot(X(l),Y(d),f>=1?pink:green,6)+label(536,260,'λ');
    get('threshold').innerHTML=art+'</g>';
  }

  // Geodesics from §7. Integrate log(r) to keep r>0 near the centre.
  const A=.02,M=.1;
  function m(r){
    const x=r/A;
    return 2*M/pi*(Math.atan(x)-x/(1+x*x));
  }
  let lo=.4,hi=.6;
  for(let i=0;i<56;i++){
    const r=(lo+hi)/2,mr=4*M*A*r*r/(pi*(r*r+A*A)**2);
    if(m(r)-r*mr>r**3)lo=r;else hi=r;
  }
  const outer=lo;
  function speed(q){
    // Evaluate m/r³ directly so a shrinking radius never gives 0/0.
    const r=Math.exp(q),x=r/A;
    const density=x<.03 ? 4*M/(pi*A**3)*(1/3-2*x*x/5+3*x**4/7-4*x**6/9+5*x**8/11-6*x**10/13) : m(r)/r**3;
    return -Math.sqrt(1+2*density);
  }
  const radii=[.1],h=.0005;
  for(let j=1,q=Math.log(.1);j<=10000;j++){
    const a=speed(q),b=speed(q+h*a/2),c=speed(q+h*b/2),d=speed(q+h*c);
    q+=h*(a+2*b+2*c+d)/6;
    if(j%20===0)radii.push(Math.exp(q));
  }
  function observers(){
    const i=val('epoch'),u=i/100,r=radii[i];
    put('epochOut',fmt(u,2));pressed('epoch',i);put('inner',detail(r));put('outer',fmt(outer,6));
    let art=start;
    for(let j=0;j<=1;j++){
      const X=x=>40+288*j+204*x,Y=y=>160-290*y;
      for(const x of [0,.5,1])art+=line(X(x),15,X(x),160)+label(X(x),184,shown(x*5));
      for(const y of [0,.25,.5])art+=line(X(0),Y(y),X(1),Y(y));
      art+=label(X(0)-8,Y(.5)+5,shown(.5),'end')+label(X(1)+18,184,'T');
      for(const [p,c] of [[false,pink],[true,green]]){
        const coord=k=>(p?radii[k]:outer)*Math.exp(-j*k/100);
        art+=trace(radii.map((_,k)=>X(k/500)+','+Y(coord(k))),c,2.6);
        art+=dot(X(i/500),Y(coord(i)),c,5);
      }
    }
    get('observers').innerHTML=art+'</g>';
  }
  for(const [k,update] of Object.entries({radius:sphere,tilt:sphere,moment:clocks,lambda:threshold,fraction:threshold,epoch:observers})){
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
  }
  sphere();clocks();threshold();observers();
})();
