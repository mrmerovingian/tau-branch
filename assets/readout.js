(() => {
  'use strict';
  const {rows, samples} = window.horizonPair;
  const ru = document.documentElement.lang === 'ru';
  const get = k => document.getElementById(k+'52');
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
  const L=46, R=531;
  function plot(id, data, selected, xticks, yticks, unit) {
    const X = x => L+(R-L)*(x-xticks[0])/(xticks.at(-1)-xticks[0]);
    const Y = y => 193-173*(y-yticks[0])/(yticks.at(-1)-yticks[0]);
    const txt = (x,y,s,anchor='middle') =>
      '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'">'+s+'</text>';
    const line = (x,y,x1,y1,col='#35353a') =>
      '<path d="M'+x+' '+y+'L'+x1+' '+y1+'" stroke="'+col+'"/>';
    let html='<g font-size="13" font-family="monospace" fill="#bebec7">';
    for (const t of xticks) html+=line(X(t),20,X(t),193,'#222228')+txt(X(t),217,Number.isInteger(t)?t:fmt(t,1));
    html+=txt(557,217,unit,'end');
    for (const t of yticks) html+=line(L,Y(t),R,Y(t),t===0?'#74747c':'#35353a')
      +txt(L-10,Y(t)+4,fmt(t,0),'end');
    const current=data[selected], x=X(current[0]);
    html+='</g>'+line(x,10,x,201,'#b0b0bb');
    for(let i=1;i<current.length;i++) {
      const pts=data.map(p=>X(p[0]).toFixed(2)+','+Y(p[i]).toFixed(2)).join(' ');
      html+='<polyline fill="none" stroke="'+colours[i-1]+'" stroke-width="2.15" stroke-linejoin="round" points="'+pts+'"/>';
      html+='<circle cx="'+x+'" cy="'+Y(current[i])+'" r="4.7" stroke="#050506" stroke-width="1.6" fill="'+colours[i-1]+'"/>';
    }
    get(id).innerHTML=html;
  }
  const profiles=[2,4].map(j=>rows.map(p=>[p[0],1000*p[j],1000*p[j+1]]));
  function drawField() {
    const edge=document.querySelector('[name="source52"]:checked').value==='edge';
    const j=Math.round(val('moment')*64), row=rows[j];
    put('where', (edge?(ru?'Горизонт':'Horizon'):(ru?'Прибор':'Probe'))+' · 10³ φ');
    put('fieldC',fmt(row[edge?2:4],7));
    put('fieldA',fmt(row[edge?3:5],7));
    put('horizon',fmt(row[1],9));
    plot('profilesPlot',profiles[edge?0:1],j,[0,4,8,12,16,20,24,28,32],[-40,-30,-20,-10,0,10],'v');
  }
  function drawProbability() {
    const sig=val('noise'), j=Math.round(val('start')*4);
    const series=samples.map(s=>[s[0],...s.slice(3,5).map(x=>100*cdf(Math.sqrt(x)/sig))]);
    put('probC',pct(series[j][1]/100));
    put('probA',pct(series[j][2]/100));
    put('count',series.length-j);
    plot('probPlot',series,j,[0,3,6,9,12,15,18],[50,60,70,80,90,100],'τ');
  }
  function drawRatio() {
    const dt=val('step'), r=val('radius');
    const rate=x=>Math.sqrt(1-1/x);
    const series=Array.from({length:501},(_,i)=>[1+i/100,8*rate(1+i/100)/dt]);
    put('alpha',fmt(rate(r),5));
    put('ratioC',fmt(8*rate(r)/dt,5));
    put('coeff',fmt(.02**2/2,4));
    // r=1 is the endpoint limit. The stationary probe always has r>1.
    const tick=Math.ceil(8/dt/4);
    plot('ratioPlot',series,Math.round((r-1)*100),[1,2,3,4,5,6],[0,tick,2*tick,3*tick,4*tick],'r');
  }
  function drawOptimal() {
    const dt=val('step'), r=val('radius'), sig=val('noise'), B=val('budget');
    const alpha=Math.sqrt(1-1/r), theta=val('theta'), selected=Math.round(theta*100);
    const points=Array.from({length:101},(_,j)=>{
      const snr=Math.sqrt(8*B*(1-j/100)/dt)/sig;
      return [j/100,100*cdf(snr),100*cdf(Math.sqrt(alpha)*snr)];
    });
    put('settings','σ = '+fmt(sig,3)+'   ·   δ = '+fmt(dt,2)+'   ·   r = '+fmt(r,2));
    put('bestC',pct(points[selected][1]/100));
    put('stillA',pct(points[selected][2]/100));
    put('left',fmt(B*(1-theta),6));
    plot('optimalPlot',points,selected,[0,.2,.4,.6,.8,1],[50,60,70,80,90,100],'θ');
  }
  function control(name,decimals,redraw) {
    const node=get(name), buttons=[...document.querySelectorAll('[data-'+name+']')];
    function activate() {
      for (const button of buttons)
        button.setAttribute('aria-pressed',String(Number(button.dataset[name])===val(name)));
      const label=fmt(val(name),decimals).replace(/([.,]\d*?)0+$/,'$1').replace(/[.,]$/,'');
      put(name+'Out',label);
    }
    for (const button of buttons) button.addEventListener('click',()=>{
      node.value=button.dataset[name];
      node.dispatchEvent(new Event('input'));
    });
    node.addEventListener('input',()=>{ activate(); redraw(); });
    activate();
  }
  function pick(plotKey, controlKey, low, high) {
    const svg=get(plotKey), slider=get(controlKey);
    function move(e) {
      const x=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse()).x;
      const target=low+(high-low)*Math.max(0,Math.min(1,(x-L)/(R-L)));
      slider.value=String(Math.round(target/Number(slider.step))*Number(slider.step));
      slider.dispatchEvent(new Event('input'));
    }
    svg.addEventListener('pointerdown',e=>{ svg.setPointerCapture(e.pointerId); move(e); });
    svg.addEventListener('pointermove',e=>{ if(svg.hasPointerCapture(e.pointerId)) move(e); });
  }
  document.querySelectorAll('[name="source52"]').forEach(n=>n.addEventListener('change',drawField));
  control('moment',6,drawField);
  control('start',2,drawProbability);
  control('noise',3,drawProbability);
  control('radius',2,drawRatio);
  control('step',2,drawRatio);
  control('budget',4,drawOptimal);
  control('theta',2,drawOptimal);
  for (const k of ['step','noise','radius']) get(k).addEventListener('input',drawOptimal);
  pick('optimalPlot','theta',0,1);
  pick('profilesPlot','moment',0,32);
  pick('probPlot','start',0,18);
  pick('ratioPlot','radius',1,6);
  drawField();
  drawProbability();
  drawRatio();
  drawOptimal();
})();
