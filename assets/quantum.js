(() => {
  'use strict';
  const $=id=>document.getElementById(id),num=id=>Number($(id).value);
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const put=(id,s)=>{$(id).textContent=s;};
  const fmt=(x,k=0)=>x.toFixed(k).replace('.',t(',','.')).replace('-','−');
  const tick=(xs,k)=>xs.map(x=>[x,fmt(x,k)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';
  const power=x=>'10'+String(x).split('').map(z=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(z)]).join('');
  function sci(x,down=false){
    const e=Math.floor(Math.log10(x)),m=x/10**e;
    return fmt(down?Math.floor(100*m)/100:m,2)+' × '+power(e);
  }
  function fields(){
    const m=num('sourceMass'),p=num('species'),metres=2*1.3271244e20/299792458**2;
    const y=x=>1.8e-5*(x*metres/1.616255e-35)**2;
    const bound=y(m);
    put('boundN','> '+sci(bound,true));put('speciesOut',p===0?'1':power(p));
    put('checkN',10**p<=bound?t('Исключено','Excluded'):t('Не решено','Unresolved'));
    put('radiusL',sci(m*metres)+t(' м',' m'));put('planckRatio',sci(m*metres/1.616255e-35));
    const a=tauAxes('fieldsPlot',[0,10],[-4,99],tick([0,2,4,6,8,10]),tick([0,20,40,60,80,94]),'');
    a.paint([[0,Math.log10(y(1))],[10,Math.log10(y(1e10))]],green,2.4);
    a.paint([[0,p],[10,p]],pink,2);
    const x=Math.log10(m);
    a.marker(x);a.dot(x,Math.log10(bound),green);a.dot(x,p,pink,3);
  }
  function windows(){
    const a=tauAxes('windowPlot',[0,.044],[-.03,1.06],tick([0,.01,.02,.03,.04],2),tick([0,.5,1],1),'T');
    for(const [start,col] of [[0,green],[.01,purple]]){
      a.paint(Array.from({length:129},(_,i)=>{
        const y=i/128;return [start+(.044-start)*y,(16*y*y*(1-y)**2)**2];
      }),col,2);
      a.dot((start+.044)/2,1,col,3);
    }
    for(const r of window.quantumData.quantum){
      const f=r.sample==='joint'?1e5:1;
      if(r.name==='K'||r.name==='C'){
        const lo=fmt(Math.floor(r.lower*f*100)/100,2),hi=fmt(Math.ceil(r.upper*f*100)/100,2);
        put(r.name==='C'?'jointC':'counter'+r.sample,'['+lo+' … '+hi+']'+(f>1?' × 10⁻⁵':''));
      }
    }
  }
  function trace(){
    // r and the minimax residual E are computed in notes/anomaly.md, section 3.
    const p=num('traceFraction')/100,E=4.105369339380237;
    const r=[0,2.1011409121,15.428532598,12];
    const residual=r.map((x,i)=>100*((1-p)*x+p*(i===1||i===2?E:-E))/12);
    const peak=Math.max(...residual.map(Math.abs)),step=peak>100?50:peak>50?40:20;
    put('traceFractionOut',fmt(p*100)+' %');put('traceGap',fmt(peak,2)+' %');
    const bottom=Math.min(-1,Math.floor(Math.min(...residual)/step));
    const top=Math.max(1,Math.ceil(Math.max(...residual)/step));
    const a=tauAxes('tracePlot',[-.5,3.5],[(bottom-.16)*step,(top+.14)*step],
      [.02,.022,.03,.04].map((x,i)=>[i,fmt(x,3)]),tick(Array.from({length:top-bottom+1},(_,i)=>(i+bottom)*step)),'T',43);
    residual.forEach((v,i)=>{
      a.paint([[i-.24,0],[i+.24,0],[i+.24,v],[i-.24,v]],v<0?pink:green,0);
    });
  }
  for(const id of ['sourceMass','species'])$(id).addEventListener('input',fields);
  $('traceFraction').addEventListener('input',trace);
  function render(){fields();windows();trace();}
  addEventListener('resize',render);render();
})();
