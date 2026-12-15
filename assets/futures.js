(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const out=(id,s)=>{el(id).textContent=s;};
  const ru=document.documentElement.lang==='ru',t=(r,e)=>ru?r:e;
  const fmt=(x,n=2)=>Number(x).toFixed(n).replace('.',t(',','.')).replace('-','−');
  const green='#8ce5bd',violet='#bd9cff',pink='#ff88bf',white='#efeff2';
  const K=1+Math.SQRT2;
  function causal(){
    const n=Number(el('send46').value),a=n/100,possible=n<80;
    const node=el('causal46Plot'),w=node.clientWidth,h=node.clientHeight;
    const ratio=window.devicePixelRatio||1;
    node.width=Math.round(w*ratio);node.height=Math.round(h*ratio);
    const c=node.getContext('2d');
    c.setTransform(ratio,0,0,ratio,0,0);
    const s=Math.min(w/2.42,h/1.91),x=v=>w/2+s*v,y=v=>.4*h-s*v;
    const P=[a/2,-1+.75*a],Q=[-a/2,-1+1.25*a],O=[0,-1],M=[-a/4,-1+1.5*a];
    const shape=(pts,color,width=1,dash=[])=>{
      c.beginPath();c.setLineDash(dash);
      for (const [i,j] of pts)c.lineTo(x(i),y(j));
      if(!width){c.fillStyle=color;c.fill();}
      else {c.strokeStyle=color;c.lineWidth=width;c.stroke();}
    };
    const badge=([i,j],text,dx,dy,col)=>{
      c.textAlign=dx===0?'center':dx<0?'right':'left';
      c.fillStyle=col;c.lineWidth=3;c.setLineDash([]);c.strokeStyle='#09090b';
      c.font=(w<400?11:13)+'px Menlo,monospace';
      c.strokeText(text,x(i)+dx,y(j)+dy);c.fillText(text,x(i)+dx,y(j)+dy);
    };
    const mark=(pt,col,label,dx,dy)=>{
      c.beginPath();c.arc(x(pt[0]),y(pt[1]),w<400?3:4,0,2*Math.PI);
      c.fillStyle=col;c.fill();badge(pt,label,dx,dy,col);
    };
    shape([[-1.5,1.5],[0,0],[-1.5,-1.5]],green+'18',0);
    shape([[0,0],[1.5,0],[1.5,-1.5]],violet+'1d',0);
    shape([[0,0],[-1.5,-1.5]],'#55555f',1,[3,4]);
    shape([[0,0],[1.5,-1.5]],pink,1.35,[5,4]);
    shape([[-1.5,1.5],[0,0],[1.5,0]],white,1.9);
    badge([-.94,.02],t('Милн','Milne'),0,0,green);
    badge([.8,-.26],t('де Ситтер','de Sitter'),0,0,violet);
    badge([.86,-.93],t('горизонт','horizon'),0,6,pink);
    if(w>415)badge([.7,.39],t('вне решения','outside spacetime'),0,0,'#93939f');
    shape([O,P],violet,2.1);shape([O,Q],green,2.1);
    if(possible){
      shape([P,M,Q],white,1.9);
    }else{
      // The first ray moves left at fixed t+x. The second moves right at fixed t-x.
      const stopP=[-1+1.25*a,0],stopQ=[.5-.875*a,-.5+.875*a];
      shape([P,stopP],white,1.9);shape([Q,stopQ],white,1.9);
      shape([stopP,M,stopQ],pink,1.4,[3,4]);
    }
    mark(O,white,'O',0,16);mark(P,violet,'P',8,11);mark(Q,green,'Q',-8,6);
    mark(M,possible?white:pink,'M',a<.25?6:0,-9);
    out('send46Out',fmt(a));out('causal46Value',possible?t('Возможен','Possible'):t('Невозможен','Impossible'));
    out('causal46N0',fmt(M[1],4));out('causal46N1',fmt(M[0],4));out('causal46N2',fmt((5*n-400)/400,4));
    out('causal46Note',possible?t('Свет от обоих событий достигает точки M. Она принадлежит решению, поскольку t* + x* < 0.','Light from both events reaches M. It is inside the solution because t* + x* < 0.'):
      n===80?t('Точка M попала на световую границу. Для физической встречи нужно событие внутри области.','M is on the null boundary. A physical meeting requires an event in the interior.'):
      t('Уже в P величина t + x положительна, а в Q положительно t. Обе величины не убывают вдоль сигналов. Область решения исключает их одновременную положительность.','At P, t + x is positive. At Q, t is positive. Neither can decrease along a signal. The spacetime excludes events where both are positive.'));
  }
  function vacua(){
    const angle=+el('angle46').value;
    function V(d){
      const u=d*Math.PI/180,b=Math.cos(u),s=Math.sin(u);
      return (1-K*b-s)*Math.cos(2*u)+3*((b-K)**2-(s-1)**2);
    }
    const grid=xs=>xs.map(x=>[x,String(x)]);
    const g=tauAxes('vacua46Plot',[90,315],[-2,39],grid([90,135,180,225,270,315]),grid([0,10,20,30]),'°',32);
    for(const [a,b,c] of [[90,135,violet],[135,225,white],[225,315,green]]){
      const points=Array.from({length:181},(_,j)=>{const x=a+(b-a)*j/180;return [x,V(x)];});
      g.paint(points,c,2.4);
    }
    g.marker(angle);g.dot(angle,V(angle),pink);
    out('angle46Out',angle+'°');out('vacua46Value',fmt(angle===315?0:V(angle),4));
    out('vacua46N0',fmt(3*K*K,3));out('vacua46N1','0');out('vacua46N2',fmt(35.6818919,3));
    out('vacua46Note',t('В точном решении ни одна замкнутая поверхность не имеет двух неположительных будущих световых расширений. Такую геометрию можно отличить от сферической модели с коллапсом.','No closed surface in this solution has two nonpositive future null expansions. This distinguishes it from the spherical collapse model.'));
  }
  for(const [id,fn] of [['send46',causal],['angle46',vacua]]){
    el(id).addEventListener('input',fn);addEventListener('resize',fn);fn();
  }
})();
