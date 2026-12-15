(() => {
  'use strict';
  const [rows, samples] = window.bending61;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'61');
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

  const mode={branch:0,view:0};
  const superText = v=>String(v).split('').map(x=>x==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+x]).join('');
  const power = v=>v<0?shown(2**v):v>12?'2'+superText(v):String(2**v);
  function limits(){
    const e=val('energy'),k=val('bend'),z=val('cap');
    for(const id of ['energy','bend','cap'])put(id+'Out', power(val(id)));
    const terms=[k,z/2,e/2+z/4,(3*e+k)/4],m=Math.min(...terms);
    const names=['K','√ln b','√(E √ln b)','(E³K)¹⁄⁴'];
    const active=terms.map((q,i)=>m===q?i:-1).filter(i=>i>=0);
    put('limit',active.length>1?t('Совпадение','Tie'):names[active[0]]);
    put('scale',fmt(2**m,3));
    const reasons=[
      t('Предел задаёт начальная кривизна.','Initial curvature sets the scale.'),
      t('Предел задают допустимые приливы.','The tidal cap sets the scale.'),
      t('Порядок роста зависит от энергии и приливов.','Energy and tides jointly set the scale.'),
      t('Порядок роста зависит от энергии и начальной кривизны.','Energy and initial curvature jointly set the scale.')
    ];
    put('explain',active.length>1?t('На границе режимов совпадают ','At this transition equal terms are ')+active.map(i=>names[i]).join(' = ')+'.':reasons[active[0]]);
    const raw=x=>Math.min(x/2,e/2+x/4);
    const bounded=x=>Math.min(raw(x),k,(3*e+k)/4);
    const x=j=>67+14*j;
    const lo=Math.floor(bounded(0)),hi=Math.ceil(raw(32));
    const y=q=>200-(q-lo)*172/(hi-lo);
    let s=start;
    for(let i=lo;i<=hi;i+=Math.ceil((hi-lo)/5))s+=line(67,y(i),515,y(i))+label(56,y(i)+4,power(i),'end');
    for(let i=0;i<=32;i+=8)s+=label(x(i),228,power(i));
    s+=label(515,249,'ln b','end');
    const map=f=>Array.from({length:65},(_,i)=>[x(i/2),y(f(i/2))]);
    s+=trace(map(raw),purple,2.3)+trace(map(bounded),green,2.8);
    s+=line(x(z),19,x(z),208,'#92929a')+dot(x(z),y(raw(z)),purple)+dot(x(z),y(m),green,6);
    get('series').innerHTML=s+'</g>';
  }
  function profile(){
    const v=mode.view,i=val('power')-6+7*mode.branch;
    const q=rows[i],curves=samples[i];
    for(const name in mode)pressed(name,mode[name]);
    put('powerOut',q[1]);put('number','λ = '+shown(q[2].toPrecision(4)));
    put('first',fmt(q[5],7));put('second',fmt(q[6],7));
    put('density',fmt(q[13],5));put('cost',fmt(q[11],8));
    put('axis',['nA / nB','H λ / n²','D₀'][v]);
    put('caption',[
      t('Положение x / d. Зелёная линия показывает nA, фиолетовая — nB. Обе возвращаются к 0,035.','Position x / d. Green shows nA and violet shows nB. Both return to 0.035.'),
      t('Положение x / d. Продольная кривизна H меняет знак при переходе между наклонами среза.','Position x / d. The radial curvature H changes sign as the slope of the slice changes.'),
      t('Положение x / d. Это плотность энергии на начальном срезе.','Position x / d. This is the initial proper energy density.')
    ][v]);
    const ticks=[[.032,.033,.034,.035,.036,.037,.038],[-9000,-4500,0,4500,9000],[0,2,4,6]][v];
    const y=k=>205-181*(k-ticks[0])/(ticks.at(-1)-ticks[0]);
    const x=k=>72+440*k;
    let s=start;
    for(const k of ticks)s+=line(x(0),y(k),x(1),y(k))+label(60,y(k)+5,shown(k),'end');
    for(let j=0;j<=5;j++)s+=label(x(j/5),230,shown(j/5));
    for(const a of [[0,1],[2],[3]][v]){
      const color=[green,purple,pink,green][a];
      s+=trace(curves[a].map((f,j)=>[x(j/400),y(f)]),color,2.4);
    }
    get('profile').innerHTML=s+'</g>';
  }
  for(const key of ['energy','bend','cap'])get(key).addEventListener('input',limits);
  for(const key in mode)document.querySelectorAll('[data-'+key+']').forEach(b=>b.addEventListener('click',()=>{mode[key]=Number(b.dataset[key]);profile();}));
  get('power').addEventListener('input',profile);
  limits();profile();
})();
