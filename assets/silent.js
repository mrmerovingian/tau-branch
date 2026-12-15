(() => {
  'use strict';
  const {series,bounds,mass5,echoes} = window.silentSignal;
  const ru = document.documentElement.lang === 'ru';
  const get = k => document.getElementById(k+'53');
  const val = k => Number(get(k).value);
  const put = (k, text) => { get(k).textContent = text; };
  const fmt = (v,d) => (Math.abs(v)<.5*10**(-d) ? 0 : v).toFixed(d)
    .replace('-', '−').replace('.',ru?',':'.');
  const pct = p => (p>=.99995?'> '+fmt(99.99,2):fmt(100*p,2))+(ru?' %':'%');
  const colours = ['#8ce5bd','#bd9aff'];
  // Positive series for Phi(z), z >= 0. At z >= 9 the tail is below half an ulp.
  function cdf(z) {
    if (z >= 9) return 1;
    let term=z, sum=z;
    for (let k=3; k<=401; k+=2) {
      term*=z*z/k;
      sum+=term;
      if (term<=sum*1e-17) break;
    }
    return Math.min(1,.5+Math.exp(-z*z/2)*sum/Math.sqrt(2*Math.PI));
  }

  const [green,purple]=colours, grey='#38383e';
  const start='<g font-family="monospace" font-size="13" fill="#cccdd5">';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
  const line=(x,y,r,v,c=grey,w=1)=>'<path d="M'+x+' '+y+' L'+r+' '+v+'" stroke="'+c+'" stroke-width="'+w+'"/>';
  const dot=(x,y,c,r=4.3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="#050506" stroke-width="1.4"/>';
  const trace=(pts,c,w=2)=>'<polyline fill="none" stroke="'+c+'" stroke-width="'+w+'" points="'+pts.join(' ')+'"/>';
  const shown=t=>String(t).replace('.',ru?',':'.');
  function flight() {
    const rows=series[val('size')], j=Math.round(val('moment')*32);
    const [n,x,l,,r,p,,,tau,count,total]=rows[j];
    const X=t=>48+96*t, Y=t=>262-48*t;
    let html=start;
    for(let i=0;i<=5;i++){
      html+=line(X(i),22,X(i),262)+label(X(i),284,i);
      html+=line(48,Y(i),528,Y(i))+label(34,Y(i)+4,i,'end');
    }
    html+=label(8,13,'v/N','start')+label(556,300,'r/N','end');
    const points=(idx,from=0)=>rows.slice(from).map(r=>X(r[idx]).toFixed(2)+','+Y(r[1]));
    const left=points(2), right=points(4);
    html+='<polygon fill="#8ce5bd" opacity=".14" points="'+left.concat(right.slice().reverse()).join(' ')+'"/>';
    html+=trace(left,'#67a589',1.3)+trace(right,'#67a589',1.3)+trace(points(3),green)+trace(points(5,32),purple,2.4);
    html+=line(X(1),Y(1),X(1),Y(1.5),'#ff85c6',3);
    if(x>=1&&x<=1.5)html+=dot(X(1),Y(x),'#ff85c6',5);
    html+=line(48,Y(x),528,Y(x),'#bbbbc4')+line(X(l),Y(x),X(r),Y(x),green,3);
    html+=dot(X(l),Y(x),green)+dot(X(r),Y(x),green);
    if(count)html+=dot(X(p),Y(x),purple,6.3);
    get('flightPlot').innerHTML=html+'</g>';
    put('probe', count ? fmt(p,4) : '—');
    put('count',count);
    put('seenA',pct(cdf(Math.sqrt(total)/.25)));
    put('sizeOut',n);
    put('momentOut',shown(x));
  }
  const left=62, right=531;
  function chart(id,ticks,xlabels,sets,selected,precision) {
    const X=j=>left+(right-left)*j/(xlabels.length-1);
    const Y=y=>184-164*(y-ticks[0])/(ticks.at(-1)-ticks[0]);
    let html=start;
    ticks.forEach(t=>html+=line(left,Y(t),right,Y(t))+label(left-8,Y(t)+4,fmt(t,precision),'end'));
    xlabels.forEach((s,i)=>html+=label(X(i),210,shown(s)));
    html+=line(X(selected),10,X(selected),190,'#bdbdc7');
    sets.forEach((values,k)=>{
      const pts=values.map((v,i)=>X(i)+','+Y(v));
      html+=trace(pts,colours[k]);
      for(let j=0;j<values.length;j++)html+=dot(X(j),Y(values[j]),colours[k],j===selected?6:3.5);
    });
    get(id).innerHTML=html+'</g>';
  }
  function echo() {
    const data=series.map(rows=>rows.at(-1));
    const j=val('size'), last=data[j], m=last[7], n=last[0];
    put('n',n);
    put('returnedC',m.toExponential(4).replace('.',ru?',':'.').replace('-','−'));
    put('asym',fmt(n*n*m,8));
    const [,count,back,direct]=echoes[j];
    put('echoCount',count);
    put('directC',fmt(100*cdf(Math.sqrt(direct)/.25),3)+'%');
    put('returnA',fmt(100*cdf(Math.sqrt(back)/.25),3)+'%');
    chart('echoPlot',[2.50,2.53,2.56,2.59,2.62],data.map(p=>p[0]),
      [data.map(p=>1000*p[7]*p[0]**2),data.map(()=>1000*mass5)],j,2);
  }
  function choices() {
    const noise=val('noise'), i=val('theta');
    const prob=s=>100*cdf(Math.sqrt(s)/noise);
    const [t,lo,hi,trial]=bounds[i];
    put('thetaOut',shown(t));
    put('noiseOut',fmt(noise,2));
    put('loC',fmt(Math.floor(prob(lo)*1000-1e-7)/1000,3)+'%');
    put('hiC',fmt(Math.ceil(prob(hi)*1000+1e-7)/1000,3)+'%');
    put('trialA',pct(prob(trial)/100));
    chart('choicePlot',[50,60,70,80,90,100],bounds.map(row=>row[0]),
      [bounds.map(r=>prob((r[1]+r[2])/2)),bounds.map(r=>prob(r[3]))],i,0);
  }
  let timer=null;
  function halt(){
    clearInterval(timer);
    timer=null;
    put('play',ru?'Запустить':'Play');
  }
  function refresh(name){
    for (const b of document.querySelectorAll('[data-'+name+']'))
      b.setAttribute('aria-pressed',String(Number(b.dataset[name])===val(name)));
    if(name==='moment'||name==='size')flight();
    if(name==='size')echo();
    if(name==='theta'||name==='noise')choices();
  }
  function change(name,value){
    if (name==='moment'||name==='size') halt();
    get(name).value=value;
    refresh(name);
  }
  for (const key of ['size','moment','theta','noise']){
    for (const el of document.querySelectorAll('[data-'+key+']'))el.addEventListener('click',()=>change(key,el.dataset[key]));
    get(key).addEventListener('input',()=>change(key,get(key).value));
    refresh(key);
  }
  get('play').addEventListener('click',()=>{
    if(timer!==null){halt();return;}
    if(val('moment')>=5)change('moment',0);
    put('play',ru?'Пауза':'Pause');
    timer=setInterval(()=>{
      get('moment').value=val('moment')+1/32;
      refresh('moment');
      if(val('moment')>=5)halt();
    },55);
  });
  addEventListener('pagehide',halt);
  for(const [plot,key,max] of [['flightPlot','moment',5],['choicePlot','theta',9],['echoPlot','size',5]]){
    const svg=get(plot);
    function move(e) {
      const pos=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
      const v=key==='moment'?Math.round((262-pos.y)*32/48)/32:Math.round(max*(pos.x-left)/(right-left));
      change(key,Math.min(max,Math.max(0,v)));
    }
    svg.addEventListener('pointerdown',e=>{ svg.setPointerCapture(e.pointerId); move(e); });
    svg.addEventListener('pointermove',e=>{ if(svg.hasPointerCapture(e.pointerId)) move(e); });
  }
})();
