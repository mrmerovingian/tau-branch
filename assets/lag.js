(() => {
  'use strict';
  const {curves,samples,bat}=window.lagData,ru=document.documentElement.lang==='ru';
  const $=id=>document.getElementById(id),val=id=>$(id).value,put=(id,s)=>{$(id).textContent=s;};
  const f=(x,n=1)=>x.toFixed(n).replace('.',ru?',':'.').replace('-','−');
  const bands={g:'#8ce5bd',r:'#ff85c6'};
  const seasons=()=>val('season')==='0'?[1,2,3,4,5,6,7,8]:val('season')==='9'?[5,6,7,8]:[+val('season')];
  function scale(x,n,d,flip=false){
    const a=Math.min(...x),b=Math.max(...x),pad=Math.max((b-a)*.09,10**(-d)*.01);
    const step=(b-a)/n;
    const ticks=Array.from({length:n+1},(_,i)=>[a+step*i,f(a+step*i,d)]);
    return [flip?[b+pad,a-pad]:[a-pad,b+pad],ticks];
  }
  function plot(id,x,y,dx,dy,flip=false){
    const [a,u]=scale(x,$(id).clientWidth<470?2:4,dx);
    const [b,v]=scale(y,4,dy,flip);
    return tauAxes(id,a,b,u,v,'',53);
  }
  function light(){
    const rows=samples.filter(r=>seasons().includes(r[3]));
    const p=plot('optical',rows.map(r=>r[0]),rows.map(r=>r[2]),0,2,true);
    for(const [x,b,m] of rows)p.dot(x,m,bands[b]+'bc',rows.length>250?1.8:2.7);
    put('total',rows.length);
  }
  function delay(){
    const ids=seasons(),model=curves[val('noise')],grid=model[ids[0]];
    const sum=(i,j)=>ids.reduce((a,k)=>a+model[k][i][j],0);
    const scores=grid.map((_,i)=>sum(i,0)),best=Math.max(...scores),i=scores.indexOf(best);
    const n=sum(0,2),trial=+val('trial'),t=k=>k/2-40;
    const [yr,yt]=scale(scores,4,1);
    const p=tauAxes('likelihood',[-40,40],yr,[-40,-20,0,20,40].map(x=>[x,x]),yt,'',56);
    p.marker(trial);p.paint(scores.map((s,i)=>[t(i),s]),'#8ce5bd',1.8);
    p.dot(t(i),best,'#8ce5bd');p.dot(trial,scores[80+trial*2],'white',3);
    put('best',f(t(i)));put('trialOut',f(trial));put('used',n);
    put('gap',f(best-scores[80+trial*2],2));put('score',f(best,2));
    put('chi',f(sum(i,1),1)+' / '+(n-4*ids.length));
  }
  function xray(){
    const mode=val('pairs'),b=val('filter'),k='neg_mag_'+b;
    const rows=bat.filter(r=>r.n>=15&&r[k]!==null&&
      (mode!=='same'||(r.neg_mag_r!==null&&r.neg_mag_g!==null))&&
      (mode!=='early'||(r.start+r.stop)/2<60523));
    const X=rows.map(r=>r[k]),Y=rows.map(r=>r.rate*1e4),p=plot('bat',X,Y,2,1);
    const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
    const x=mean(X),y=mean(Y);let xx=0,xy=0,yy=0;
    X.forEach((v,i)=>{
      p.dot(v,Y[i],bands[b],3);xx+=(v-x)**2;xy+=(v-x)*(Y[i]-y);yy+=(Y[i]-y)**2;
    });
    put('corr',f(xy/Math.sqrt(xx*yy),3));put('windows',X.length);
  }
  function draw(){light();delay();xray();}
  $('season').onchange=draw;$('noise').onchange=delay;$('trial').oninput=delay;
  $('pairs').onchange=xray;$('filter').onchange=xray;
  window.addEventListener('resize',draw);draw();
})();
