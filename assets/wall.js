(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.wallData;
  const sci=v=>v<.0001?fmt(v*1e8,3)+' × 10⁻⁸':fmt(v,6);
  function draw(){
    const wide=$('law34').value==='wide';
    const j=get('epoch34');
    const rows=data.wall.filter(z=>z.run===(wide?'g16':'t8'));
    const p=rows[j*(wide?10:2)],x=wide?-.27:.054,k=wide?1:1.e6;
    put('epoch34Out',fmt(p.time,wide?3:5));put('point34',fmt(x,3));
    put('result34',p.plus<0&&p.minus<0?t('Антизахваченная','Anti-trapped'):t('Обычная','Untrapped'));
    put('value34',fmt(p.compact,wide?7:10));put('ric34',fmt(p.ric,4));
    put('in34',fmt(-p.plus,6));put('out34',fmt(-p.minus,6));put('peak34',fmt(p.maxCompact,7));
    put('context34',wide?t('На метке x = −0,27 обе волны расходятся к t = 0,352. Время отсчитывается от начального среза в прошлое.','At x = −0.27 both waves expand by t = 0.352. Time runs backwards from the initial slice.'):t('Исходный диапазон рассчитан только до t = 0,0001. Знак кривизны меняется. Захвата на этом участке нет.','The original range was followed only to t = 0.0001. Curvature changes sign. The patch remains untrapped.'));
    const profiles=data[wide?'wall-wide':'wall-thin'];
    const track=pos=>profiles.filter(e=>e.time===pos).map(e=>[e.x,e.compact]);
    const g=wide?tauAxes('compact34',[-.39,.45],[.58,1.035],ticks([-.3,-.1,.1,.3],1),ticks([.6,.7,.8,.9,1],1),'x',41):
      tauAxes('compact34',[.052,.057],[.93653,.93727],ticks([.052,.054,.056],3),ticks([.9366,.9368,.9370,.9372],4),'x',58);
    if(wide)g.paint([[-.39,1],[.45,1]],pink,1.3,[4,4]);
    g.paint(track(0),'#90909b',1.6,[5,3]);g.paint(track(p.time),purple,2);
    g.marker(x);g.dot(x,p.compact,p.compact>1?pink:green);
    const a=wide?tauAxes('signs34',[0,.38],[-1.05,.58],ticks([0,.1,.2,.3],1),ticks([-1,-.5,0,.5],1),'t',45):
      tauAxes('signs34',[0,100],[-.3,.3],ticks([0,25,50,75]),ticks([-.25,0,.25],2),'t × 10⁶',53);
    a.paint([[0,0],[k*rows.at(-1).time,0]],'white',1,[3,3]);
    a.marker(k*p.time);
    for(const [key,col] of [['minus',pink],['plus',green]]){
      a.paint(rows.map(r=>[k*r.time,-r[key]]),col,2);a.dot(k*p.time,-p[key],col);
    }
  }
  function width(){
    const rows=data['wall-width'].filter(a=>a.delta===($('widthLaw').value==='thin'?.0001:.09));
    const p=rows[get('widthScale')];
    put('widthScaleOut',fmt(p.ratio,3));put('slope34',Math.abs(p.minimum)<1.e-8?'≈ 0':fmt(p.minimum,5));
    put('physical34',sci(p.width));put('label34',fmt(p.arg,4));put('critical34',sci(rows[40].width));
    const g=tauAxes('slopePlot34',[.8,1.2],[-.075,.052],ticks([.8,.9,1,1.1,1.2],1),ticks([-.06,-.03,0,.03],2),'w / w∗',53);
    g.paint([[.8,0],[1.2,0]],'white',1,[3,3]);
    g.paint(rows.slice(0,41).map(r=>[r.ratio,r.minimum]),pink,1.8);
    g.paint(rows.slice(40).map(r=>[r.ratio,r.minimum]),green,1.8);
    g.marker(p.ratio);g.dot(p.ratio,p.minimum,'white');
  }
  $('law34').addEventListener('change',()=>{
    const n=$('law34').value==='wide'?19:10;
    $('epoch34').max=n;$('epoch34').value=n===19?18:10;draw();
  });
  $('epoch34').addEventListener('input',draw);
  $('widthScale').addEventListener('input',width);
  $('widthLaw').addEventListener('change',width);
  function all(){draw();width();}
  addEventListener('resize',all);all();
})();
