(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'75');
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

  const series=window.tension75;
  const tick=(k,d)=>{const i=val(k);pressed(k,i);put(k+'Out',fmt(i/d,d===10000?4:d===100?2:3));return i;};
  const mapped=(n,X,F)=>Array.from({length:n+1},(_,i)=>X(i)+','+F(i));
  function path(){
    const launch=val('launch'), early=!launch, row=series[launch], idx=tick('moment',1000);
    const [q,z,plus,minus]=row.path[idx], trapped=plus<0 && minus<0;
    put('launchOut',early?'I':'II');pressed('launch',launch);
    const X=i=>50+480*i/882,Y=x=>246-163*x,chi=i=>Math.max(0,.88-i/1000);
    const edge=i=>pi/2+row.path[i][1];
    let art=start;
    for(const v of [0,.4,.8,1.2])art+=line(X(0),Y(v),X(882),Y(v))+label(38,Y(v)+5,shown(v),'end');
    for(const i of [0,200,400,600,882])art+=label(X(i),271,shown(i/1000));
    art+=label(18,25,'χ')+label(551,237,'t');
    const m=row.path.findIndex(a=>pi/2+a[1]>=1.3);
    const edgePts=mapped(m,X,i=>Y(edge(i)));
    art+=polygon([...edgePts,X(0)+','+Y(edge(m))],pink)+trace(edgePts,pink,2);
    art+=line(X(row.bounce*1000),Y(1.3),X(row.bounce*1000),Y(0),purple,2);
    art+=trace(mapped(882,X,i=>Y(chi(i))),green,2.6);
    for(let i=1;i<=882;i++) if((row.path[i-1][2]<0)!==(row.path[i][2]<0))art+=dot(X(i),Y(chi(i)),pink,4.5);
    const at=early?65:0;
    art+=line(X(at),Y(early?.80935:.875),X(at),Y(early?.95065:.885),'white',3);
    art+=label(X(at)+6,21,'Σ','start');
    art+=line(X(idx),Y(1.3),X(idx),Y(0),'#aaa')+dot(X(idx),Y(chi(idx)),'white',6);
    get('route').innerHTML=art+'</g>';
    put('ray',fmt(Math.sin(chi(idx))/q,5));put('scale',fmt(1/q,5));
    put('stage',trapped?t('Захват','Trapped'):idx>=880?t('Центр','At centre'):t('Вне захвата','Untrapped'));
    put('state',(early?
       t('На срезе Σ при t = 0,065 все различия данных находятся в захвате. По сетке центральный луч входит в него при t ≈ 0,036 и выходит при t ≈ 0,085.',
         'On slice Σ at t = 0.065 all differences in the data are trapped. On this grid the central ray enters trapping near 0.036 and leaves near 0.085.'):
       t('Запись на срезе Σ уже в захвате. По сетке центральный луч выходит из него при t ≈ 0,053.',
         'The record on slice Σ starts trapped. On this grid the central ray leaves trapping near 0.053.'))+
       t(' Минимум масштаба при t ≈ ',' The scale factor reaches its minimum near t = ')+fmt(row.bounce,4)+'.');
  }

  function pulse(){
    const k=val('launch'), row=series[k], j=tick('sample',10000)-8700;
    const X=i=>49+474*i/250,Y=y=>114-50*y;
    let art=start;
    for(const y of [-1.5,0,1.5])art+=line(X(0),Y(y),X(250),Y(y))+label(40,Y(y)+4,shown(y),'end');
    for(const i of [0,50,120,180,250])art+=label(X(i),236,shown((8700+i)/10000));
    art+=line(X(120),11,X(120),216,purple,2);
    art+=line(X(j),11,X(j),216,'#aaa');
    for(const [sign,c] of [[1,green],[-1,pink]]){
      art+=trace(mapped(250,X,i=>Y(row.trace[i]*sign)),c,2.4)+dot(X(j),Y(row.trace[j]*sign),c,5);
    }
    get('pulse').innerHTML=art+'</g>';
    const y=row.trace[j];
    put('mode',k?t('II · В захвате','II · Trapped'):t('I · До захвата','I · Before trapping'));
    put('plus',fmt(y,6));put('minus',fmt(y===0?0:-y,6));
    put('gain',fmt(row.gain,6));put('clock',fmt(row.tau,6));
    put('window',k?
      t('Знак в момент чтения следует из оценки (17). Фиолетовая линия отмечает назначенное время чтения.',
        'Bound (17) fixes the sign at readout. The purple line marks the scheduled reading.'):
      t('При усреднении в окне ±0,0005 по часам станции знак сохраняется, если модуль ошибки не превосходит 0,75 A a₀². Здесь a₀ — масштаб при запуске. См. (E5).',
        'Averaging within ±0.0005 on the station clock preserves the sign for error up to 0.75 A a₀². Here a₀ is the launch scale factor. See (E5).'));
  }
  const zero=f=>{let lo=0,hi=1;for(let i=0;i<60;i++){const x=(lo+hi)/2;if(f(x)>0)lo=x;else hi=x;}return (lo+hi)/2;};
  const a=2/R, h=x=>1-lam*x*x,low=(Math.SQRT2-Math.sqrt(2-a))**2;
  const star=zero(x=>2*(1-x)*h(x)-a+x-lam*x**3/3),high=2*h(star);
  function minimum(mu){
    const g=Math.min(mu,high);
    const z=g<=low?0:zero(x=>2*Math.sqrt(2*g*h(x))-g-a-x+5*lam*x**3/3);
    const c=g<=low?(a+g)**2/(4*g):2*h(z);
    return [z,4/3*Math.sqrt(g)*c**1.5-z*c*c-g*g/3];
  }
  function mass(){
    const mu=tick('mass',100)/100,[z,j]=minimum(mu);
    const X=x=>50+475*(x-.05)/2.15,Y=y=>200-87*Math.log(y/.8);
    let art=start;
    for(const y of [1,2,4,6])art+=line(X(.05),Y(y),X(2.2),Y(y))+label(38,Y(y)+4,shown(y),'end');
    for(const x of [.05,.5,1,1.5,2.2])art+=label(X(x),236,shown(x));
    art+=label(550,203,'μ');
    for(const x of [low,high])art+=line(X(x),9,X(x),212,purple,1.5);
    art+=line(X(.05),Y(minimum(2)[1]),X(2.2),Y(minimum(2)[1]),pink);
    const curve=i=>.05+2.15*i/500;
    art+=trace(mapped(500,i=>X(curve(i)),i=>Y(minimum(curve(i))[1])),green,2.6);
    art+=line(X(mu),Y(j),X(mu),212,'white')+dot(X(mu),Y(j),'white',5);
    get('bound').innerHTML=art+'</g>';
    put('inf',fmt(j,6));put('root',fmt(z,6));
    put('regime',mu<=low?
      t('Радиус стремится к нулю в последовательности гладких профилей. Граница не достигается.','The radius tends to zero along smooth profiles. The bound is unattained.'):
      mu<=high?t('Радиус положителен. Предельный профиль имеет излом, гладкие профили лишь приближаются к границе.',
                 'The radius is positive. The limiting profile has a corner, so smooth profiles only approach the bound.'):
      t('Достаточно внешней массы для точного достижения J∗ гладким профилем.',
        'A smooth profile can now attain J∗ exactly.'));
  }
  const both=()=>{path();pulse();};
  for(const [k,update] of Object.entries({launch:both,moment:path,sample:pulse,mass})){
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
  }
  both();mass();
})();
