'use strict';
const weakView={
  // Gaussian tail, evaluated via a positive series for the central probability.
  error(n95,noise){
    const z=1.6448536269514722*Math.sqrt(n95/noise);
    if(z>=8)return 0;
    let sum=z,term=z;
    for(let k=3;k<301;k+=2){
      term*=z*z/k;
      sum+=term;
      if(term<1e-16*sum)break;
    }
    return Math.max(0,.5-Math.exp(-.5*z*z)*sum/Math.sqrt(2*Math.PI));
  },
  filter(wave,tau,span){
    const h=.0001,a=Math.exp(-h/tau),b=-Math.expm1(-h/tau);
    let x=0;
    for(let j=20;j<20+Math.round(span/h);j++)
      x=a*x+b*wave[j]+(1-tau*b/h)*(wave[j+1]-wave[j]);
    return x;
  },
  locate(cases,model,cut,beta,mode){
    return cases.find(c=>c.model===model&&c.cut===cut&&c.beta===beta&&c.mode===mode);
  }
};
if(typeof module!=='undefined')module.exports=weakView;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id),write=(id,s)=>$(id).textContent=s;
  const choice=n=>document.querySelector(`input[name="${n}"]:checked`).value;
  const data=window.weakData,green='#8ce5bd',purple='#bd9aff',pink='#ff85c6';
  const unit=x=>String(x).replace('-','−');
  const ten=n=>'10'+[...String(n)].map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  function sci(x){
    if(!x)return '0';
    if(Math.abs(x)>=.001&&Math.abs(x)<1000)return unit(+x.toPrecision(3));
    const [a,n]=x.toExponential(2).split('e');
    return unit(a)+' × '+ten(+n);
  }
  const percent=x=>x<.00001?'< 0.001%':unit((100*x).toFixed(3))+'%';
  function axes(id,x0,x1,y0,y1,xt,yt,xlab,left=46){
    const canvas=$(id),ctx=canvas.getContext('2d'),w=canvas.clientWidth,h=canvas.clientHeight;
    const ratio=window.devicePixelRatio||1;
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
    ctx.setTransform(ratio,0,0,ratio,0,0);ctx.font='12px Menlo,monospace';ctx.lineJoin='round';
    const r=w-32,b=h-30,t=14,l=left;
    const X=x=>l+(x-x0)/(x1-x0)*(r-l),Y=y=>b-(y-y0)/(y1-y0)*(b-t);
    function line(pts,color,width=1,dash=[]){
      ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);ctx.beginPath();
      for(const [x,y] of pts)ctx.lineTo(X(x),Y(y));
      ctx.stroke();ctx.setLineDash([]);
    }
    function dot(x,y,color){
      ctx.fillStyle=color;ctx.beginPath();ctx.arc(X(x),Y(y),3.8,0,2*Math.PI);ctx.fill();
    }
    function text(x,y,v,align='center'){
      ctx.textAlign=align;ctx.fillStyle='#b1b1bb';ctx.fillText(v,x,y);
    }
    for(const [y,s] of yt){
      line([[x0,y],[x1,y]],y===0?'#47474d':'#28282d');
      text(l-7,Y(y)+4,s,'right');
    }
    for(const [x,s] of xt){
      line([[x,y0],[x,y1]],'#232328');text(X(x),h-7,s);
    }
    text(w,h-7,xlab,'right');
    const cursor=x=>line([[x,y0],[x,y1]],'#bbbcc5',1,[3,4]);
    function shade(a,c){ctx.fillStyle='#b79bff17';ctx.fillRect(X(a),t,X(c)-X(a),b-t)}
    return {line,dot,shade,cursor};
  }
  function focus(){
    const v=+$('cutoff').value,i=(v-300)/10;
    const xt=$('lengthChart').clientWidth<430?[300,1500,2800]:[300,900,1500,2100,2800];
    const g=axes('lengthChart',300,2800,-70,4,xt.map(x=>[x,x]),[0,-20,-40,-60].map(y=>[y,ten(y)]),'v');
    g.cursor(v);
    for(const [key,id,color] of [['directed','inward',green],['sheet','both',purple]]){
      const row=data.focus[key];
      g.line(row.map((x,j)=>[300+10*j,Math.log10(x)]),color,2.3);
      g.dot(v,Math.log10(row[i]),color);write(id,'≤ '+sci(row[i]));
    }
    write('cursor',v);
    $('lengthChart').setAttribute('aria-label',`Upper bound on affine length at v = ${v}. Inward emission ${sci(data.focus.directed[i])}, emission in both directions ${sci(data.focus.sheet[i])}.`);
  }
  function config(){
    const c=weakView.locate(data.cases,choice('launch'),+$('cut').value,+choice('beta'),choice('rule'));
    const m=c.meter.find(r=>r.duration===+choice('duration')&&r.tau===+choice('tau'));
    return {c,m,x0:Math.floor(Math.log10(m.N95))-1,x1:Math.log10(.004)};
  }
  function crossing(){
    const {c,m}=config();
    const max=Math.max(...c.wave.map(Math.abs)),order=Math.floor(Math.log10(max));
    const scale=10**order,y=Math.ceil(max/scale*10)/10;
    const xt=$('postChart').clientWidth<420?[0,.011,.022]:[0,.005,.01,.015,.022];
    const label=order<-3?unit(y)+'·'+ten(order):sci(y*scale);
    const g=axes('postChart',0,.022,-1.12*y,1.12*y,xt.map(x=>[x,unit(x)]),
      [[-y,'−'+label],[0,'0'],[y,label]],'T',order<-3?84:65);
    g.shade(.002,.002+m.duration);
    for(const sign of [1,-1]){
      const color=sign>0?green:pink;
      g.line(c.wave.map((x,j)=>[j*.0001,sign*x/scale]),color,2.4);
      const j=20+Math.round(m.duration*10000);
      g.dot(j*.0001,sign*c.wave[j]/scale,color);
    }
    write('focus',unit(c.Zc.toFixed(3)));
    write('strain',unit((100*c.strain).toFixed(2))+'%');
    write('signal',sci(c.wave.at(-1)/4e6));
    write('currentCase',`${c.model==='sheet'?'Both directions':'Inward'} · v₀ = ${c.cut} · β = ${unit(c.beta)} · ${c.mode==='chi'?'χ':'rφ'}`);
    $('postChart').setAttribute('aria-label',`Opposite signals as a function of receiver proper time. For bit 1 the input at T = 0.022 is ${sci(c.wave.at(-1))}.`);
  }
  function risk(){
    const {x0,x1,m}=config(),x=x0+(x1-x0)*Number($('noiseLevel').value)/1000;
    const small=$('riskChart').clientWidth<430;

    const spacing=Math.ceil((-3-x0)/(small?2:6));
    const ticks=Array.from({length:1+Math.floor((-3-x0)/spacing)},(_,i)=>x0+i*spacing);
    const g=axes('riskChart',x0,x1,0,51,ticks.map(k=>[k,ten(k)]),[0,10,20,30,40,50].map(y=>[y,y]),'N',33);
    const noise=10**x;
    g.line([[x0,5],[x1,5]],'#85858c',1,[2,4]);g.cursor(x);
    for(const [q,color,dash] of [[m.N95,green,[]],[m.ideal_N95,purple,[5,4]]]){
      const pts=Array.from({length:401},(_,i)=>{
        const k=x0+(x1-x0)*i/400;
        return [k,100*weakView.error(q,10**k)];
      });
      g.line(pts,color,2.1,dash);g.dot(x,100*weakView.error(q,noise),color);
    }
    const actual=weakView.error(m.N95,noise),ideal=weakView.error(m.ideal_N95,noise);
    write('risk',percent(actual));write('best',percent(ideal));
    write('noise',sci(noise));write('threshold',sci(m.N95));
    $('noiseLevel').setAttribute('aria-valuetext',sci(noise));
    const status=noise<=m.N95*(1+1e-10)?'Predicted accuracy is at least 95%.':'Accuracy is below 95%.';
    write('verdict',status+' The baseline noise intensity is '+sci(.004/m.N95)+' times the threshold. Without a reset the receiver would retain '+unit((100*m.memory).toFixed(2))+'% of its previous reading.');
    $('riskChart').setAttribute('aria-label',`Filter error ${percent(actual)}, optimal processing ${percent(ideal)} at noise intensity ${sci(noise)}.`);
  }
  function display(){crossing();risk()}
  $('cutoff').addEventListener('input',focus);
  $('noiseLevel').addEventListener('input',risk);
  $('reference').addEventListener('click',()=>{$('noiseLevel').value=1000;risk()});
  $('target').addEventListener('click',()=>{
    const {x0,x1,m}=config();
    $('noiseLevel').value=1000*(Math.log10(m.N95)-x0)/(x1-x0);risk();
  });
  function reset(){
    // Keep the physical noise level if an instrument setting changes.
    const prior=Number($('noiseLevel').dataset.noise||.004);
    const {x0,x1}=config();
    $('noiseLevel').value=Math.max(0,1000*(Math.log10(prior)-x0)/(x1-x0));
    display();
  }
  for(const input of document.querySelectorAll('input[type=radio],#cut')){
    input.addEventListener('change',()=>{
      if(input.name==='launch'){
        $('cut').options[2].text=input.value==='sheet'?'830':'1440';
        $('noiseLevel').dataset.noise=.004;
      }
      reset();
    });
  }
  const remember=()=>{
    const {x0,x1}=config();
    $('noiseLevel').dataset.noise=10**(x0+(x1-x0)*Number($('noiseLevel').value)/1000);
  };
  $('noiseLevel').addEventListener('input',remember);
  for(const id of ['target','reference'])$(id).addEventListener('click',remember);
  window.addEventListener('resize',()=>{focus();display()});
  focus();display();
})();
