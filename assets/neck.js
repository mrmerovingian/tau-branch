(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'76');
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


  const pi=Math.PI,blue='#7bafff',d=window.neck76;
  const sample=(key,fmt)=>{const i=val(key);pressed(key,i);put(key+'Out',fmt(i));return i;};
  const at=(i,n,fn)=>Array.from({length:n+1},(_,j)=>fn(i*j/n));
  const title=t(['Начальный срез','Обычная область','Захват','Отскок','Приём'],['Initial slice','Normal region','Trapping','Bounce','Readout']);
  const hint=t([
    'От центра до шва радиус строго растёт. Дальше он продолжает расти во внешней космологии. Фиолетовые сферы уже расширяются в обоих световых направлениях.',
    'В узкой полосе около χ = 1,55 запись локализована на обычных сферах. У них один световой луч увеличивает площадь, а другой уменьшает.',
    'Оба будущих луча у записи уменьшают площадь. Розовая полоса уже захвачена. За ней появился обратный наклон.',
    'Правее экватора в точке Q исходящий свет уменьшает площадь, входящий увеличивает. Поскольку снаружи снова встречаются большие сферы, между ними есть минимум.',
    'Приёмник на оси измеряет поле после отскока. Показан только участок, чья эволюция определяется данными внутренней области.'
  ],[
    'The radius increases up to the join and continues to grow in the exterior cosmology. The purple spheres already expand in both light directions.',
    'The record is localised near χ = 1.55 on normal spheres. One future light direction increases area and the other decreases it.',
    'At the record both future directions decrease area. Pink spheres are trapped. Farther out the radial orientation has already reversed.',
    'Beyond the equator at Q, outgoing light decreases area and incoming light increases it. Large spheres reappear in the exterior, forcing a minimum in between.',
    'A central receiver reads the field after the bounce. Only the region determined by interior initial data is shown.'
  ]);
  function geometry(){
    const stage=sample('slice',i=>'0'+(i+1)),angle=sample('tilt',i=>i+'°')*pi/180;
    const eta=[0,-d.I-.052,-d.I-.002,0,1.5-d.I][stage];
    const cmax=pi/2+.8, c=stage?cmax-1.01*(eta-d.seam)-.002:cmax;
    const q=[1,d.path[0][1],d.path[50][1],1,d.path.at(-1)[1]][stage];
    const z=[0,d.path[0][2],d.path[50][2],0,d.path.at(-1)[2]][stage];
    const orbit=x=>{
      if(!stage){
        const found=d.cap.findIndex(p=>p[0]>=x),j=found<0?d.cap.length-1:Math.max(1,found);
        const a=d.cap[j],b=d.cap[j-1];
        const f=(x-b[0])/(a[0]-b[0]);
        const interp=k=>a[k]*f+b[k]*(1-f);
        return [Math.sin(x)*interp(4),interp(2),interp(3)];
      }
      const nr=Math.tan(z)*Math.sin(x);
      return [Math.sin(x)/q,nr+Math.cos(x),nr-Math.cos(x)];
    };
    const max=stage?Math.sin(Math.min(pi/2,c))/q:Math.sin(c)*d.cap.at(-1)[4];
    const rad=100/max, mid=142, X=x=>68+419*x/c, shift=.61*Math.sin(angle);
    const point=(x,phi)=>{
      const r=orbit(x)[0]*rad;
      return [X(x)+shift*r*Math.cos(phi),mid-r*Math.sin(phi)];
    };
    let art=start+line(20,mid,537,mid,'#55555e');
    for(const phi of [0,pi/4,pi/2,pi*.75,pi,pi*1.25,pi*1.5,pi*1.75]){
      art+=trace(at(c,124,x=>point(x,phi).join(',')),'#62626a',1);
    }
    for(let j=1;j<=61;j++){
      const x=c*(shift>0?62-j:j)/61,[r,p,m]=orbit(x);
      const color=p>=0?(m>=0?purple:green):m>=0?blue:pink;
      const rr=r*rad;
      art+='<ellipse cx="'+X(x)+'" cy="'+mid+'" rx="'+Math.max(.15,Math.abs(shift*rr))+'" ry="'+rr+'" fill="none" stroke="'+color+'" stroke-width="1.4" opacity="'+(j%3?.7:.98)+'"/>';
    }
    art+=dot(X(0),mid,'#fff');
    const marker=[0,1.55,1.5,1.5+.002+d.I,0][stage];
    if(marker){
      const [x,y]=point(marker,pi/2);
      art+=dot(x,y,'#fff',5)+label(x,y-15,['','E','S','Q'][stage]);
    }
    art+=label(22,282,t('Центр','Centre'),'start')+label(538,282,t('Наружу →','Outwards →'),'end');
    get('rings').innerHTML=art+'</g>';
    put('when',title[stage]);put('time',stage?'η = '+fmt(eta,3):'η = T(χ)');
    put('limit',fmt(c,4));put('radius',fmt(max,5));put('hint',hint[stage]);
  }

  function rays(){
    const j=sample('beam',i=>String(i)),row=d.beams[j];
    const X=x=>60+470*(x-1.37)/1.03,Y=y=>34-y*252;
    const from=d.beams[0],to=d.beams.at(-1);
    let art=start;
    for(const y of [0,-.2,-.4,-.6,-.8])art+=line(60,Y(y),532,Y(y))+label(48,Y(y)+4,shown(y),'end');
    for(const x of [1.4,1.6,1.8,2,2.2,2.4])art+=label(X(x),280,shown(x));
    art+=label(51,16,'η')+label(546,255,'χ');
    art+=trace(d.cap.filter(p=>p[0]>=1.37).map(p=>X(p[0])+','+Y(p[1])),purple,2.9);
    const arc=(z,c,w)=>line(X(z[0]),Y(z[1]),X(z[5]),Y(z[4]),c,w);
    for(let k=0;k<=120;k+=10)art+=arc(d.beams[k],'#47474e',1.1);
    art+=line(X(from[5]),Y(from[4]),X(to[5]),Y(to[4]),pink,3.4)+arc(row,green,2.8);
    art+=dot(X(row[5]),Y(row[4]),green,5)+dot(X(row[0]),Y(row[1]),green,5);
    art+=label(X(from[5])-16,Y(from[4])+6,'S')+label(X(to[5])+10,Y(to[4])-11,'Q')+label(X(1.46),Y(-.836)+21,'Σ');
    get('cone').innerHTML=art+'</g>';
    put('cross','χ = '+fmt(row[5],4));
    put('initial',fmt(row[2],6));put('past',fmt(Math.ceil(row[7]*1e6)/1e6,6));
  }

  function envelope(){
    const j=sample('ratio',i=>fmt(i/100,2)),x=j/100;
    const X=v=>64+454*v,Y=w=>195-(w-1)*218;
    const bound=u=>Math.sqrt(3/(1+u+u*u));
    let art=start;
    for(const a of [1,1.25,1.5,1.75])art+=line(X(0),Y(a),X(1),Y(a))+label(52,Y(a)+5,shown(a),'end');
    for(const s of [0,.25,.5,.75,1])art+=label(X(s),224,shown(s));
    const points=at(1,128,v=>X(v)+','+Y(bound(v)));
    art+='<polygon points="64,18 518,18 '+points.slice().reverse().join(' ')+'" fill="'+blue+'" opacity=".095"/>';
    art+=trace(points,blue,2.7)+line(X(x),Y(bound(x)),X(x),195,'#aaa',1.3);
    art+=dot(X(x),Y(bound(x)),blue,5.5)+label(543,224,'x');
    get('envelope').innerHTML=art+'</g>';
    put('relative',j===100?'P / L = ∞':'P / L ≈ '+fmt(x/(1-x),3));
    put('cut','≈ '+fmt(bound(x),6));
  }
  function record(){
    const e=sample('noise',i=>fmt(i/1000,3))/1000;
    const X=x=>280+1040*x;
    let art=start+line(35,152,525,152)+line(280,17,280,165,'#aaa');
    for(const v of [-.2,-.1,0,.1,.2])art+=label(X(v),184,shown(v));
    for(const [sign,y,c] of [[1,47,green],[-1,117,pink]]){
      const x=X(sign*(.1-e)),b=X(sign*.21);
      art+=line(x,y,b,y,c,3.2)+line(b,y,b-10*sign,y+7,c,3)+line(b,y,b-10*sign,y-7,c,3);
      art+='<circle cx="'+x+'" cy="'+y+'" r="5" fill="#060607" stroke="'+c+'" stroke-width="2"/>';
      art+=label(sign>0?530:30,y+5,sign>0?'+':'−');
    }
    get('bands').innerHTML=art+'</g>';
    put('clock',fmt(d.clock,6));put('gain',fmt(d.gain,6));
    put('ok',e<=.1?t('Различимы','Resolved'):t('Нет гарантии','Uncertain'));
    put('readout',e<=.1?t('Для достаточно малого A знак однозначен. При равенстве границе ноль исключён строгим неравенством.',
       'For sufficiently small A the sign is unambiguous. At equality the strict bound still excludes zero.'):
       t('Границы перекрываются. Этой оценки недостаточно, чтобы заключить, что запись потеряна или сохранена.',
         'The bounds overlap. They no longer determine whether the record is preserved or lost.'));
  }
  for(const [k,update] of Object.entries({slice:geometry,tilt:geometry,beam:rays,ratio:envelope,noise:record})){
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
  }
  geometry();rays();envelope();record();
})();
