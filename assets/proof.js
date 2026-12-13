'use strict';
const proofView={
  success(n){ return .5*(1+Math.sqrt(-Math.expm1(-4*n))); },
  route(u){
    const limit=1.602069-u,start=u-.04,end=u+.04;
    return {start,end,limit,region:end<limit?'before':start>limit?'after':'split'};
  },
  pair(rows,v){
    return ['directed','sheet'].map(name=>rows.find(r=>r.model===name&&r.h===.05&&r.v===v));
  }
};
if(typeof module!=='undefined')module.exports=proofView;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id),value=id=>Number($(id).value);
  const put=(id,t)=>$(id).textContent=t,data=window.proofData;
  const green='#8ce5bd',purple='#bd9aff',pink='#ff85c6',white='#eeeeef';
  const dec=(x,n)=>x.toFixed(n).replace('.',',').replace('-','−');
  const short=x=>String(x).replace('.',',');
  const ten=n=>'10'+[...String(n)].map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  const number=x=>{
    if(x===0)return '0';
    if(x>=.01&&x<1e4)return short(+x.toPrecision(5));
    const [a,e]=x.toExponential(3).split('e');
    return short(a)+' × '+ten(+e);
  };
  const ticks=(arr,fmt=short)=>arr.map(x=>[x,fmt(x)]);
  const narrow=id=>$(id).clientWidth<410;
  const axes=window.tauAxes;
  function bounds(){
    const row=data.coherent[value('extent')-1],d=row.radius,budget=value('budget')/100;
    const percent=r=>100*proofView.success(budget*r.N_max);
    put('sizeVal',dec(d,3));put('cost',dec(budget,2));
    $('extent').setAttribute('aria-valuetext',dec(d,3));
    $('budget').setAttribute('aria-valuetext',dec(budget,2)+' Mc²');
    put('accuracy',dec(percent(row),4)+' %');put('need',dec(row.energy_ratio,4)+' Mc²');
    const g=axes('boundChart',[0,1],[50,100],ticks([0,.25,.5,.75,1]),ticks([50,60,70,80,90,100]),'d');
    const curve=[[0,50],...data.coherent.map(r=>[r.radius,percent(r)])];
    g.paint([...curve,[1,50]],'#8ce5bd12',0);
    g.paint([[0,95],[1,95]],pink,1.6,[6,5]);
    g.paint(curve,green,2.35);g.marker(d);g.dot(d,percent(row),green,5);
  }
  function path(){
    const u=value('place')/1000,r=proofView.route(u);
    put('radius',dec(u,3));$('place').setAttribute('aria-valuetext',dec(u,3));
    put('window',dec(r.start,3)+' – '+dec(r.end,3));
    put('where',{before:'До предельного луча',split:'Луч пересекает пакет',after:'За предельным лучом'}[r.region]);
    const g=axes('pathChart',[0,1],[0,1.2],ticks([0,.25,.5,.75,1]),ticks([0,.3,.6,.9,1.2]),'u');
    const a=1.602069,cross=a/2;
    g.paint([[0,0],[.04,0],[1,.96],[1,1.04],[0,.04]],'#8ce5bd22',0);
    g.paint([[0,0],[cross,cross]],green,2);
    g.paint([[cross,cross],[1,1]],green,2,[4,4]);
    g.paint([[a-1.2,1.2],[1,a-1]],purple,2);
    g.marker(u);g.paint([[u,r.start],[u,r.end]],white,4);g.dot(u,u,white);
    g.dot(cross,cross,purple,3);
  }
  function tail(){
    const v=value('epoch'),rows=data['long-tail'],reference=data.transfer.at(-1).lower;
    const [one,two]=proofView.pair(rows,v);
    put('time',v.toLocaleString('ru-RU'));put('directed',dec(one.ratio,8));put('sheet',dec(two.ratio,8));
    const xt=narrow('tailChart')?[1000,5000,10000]:[1000,3000,5000,7000,10000];
    const g=axes('tailChart',[1000,10000],[.0107,.0142],ticks(xt),ticks([.011,.012,.013,.014]),'v',51);
    g.paint([[1000,reference],[10000,reference]],white,1.4,[6,4]);
    g.marker(v);
    for(const [row,color,style] of [[one,green,[]],[two,purple,[6,5]]]){
      const curve=rows.filter(r=>r.h===.05&&r.model===row.model).map(r=>[r.v,r.ratio]);
      g.paint(curve,color,2.3,style);g.dot(v,row.ratio,color,style.length?3:5.5);
    }
  }
  function mass(){
    const index=value('added'),row=data.degenerate[index],label=index?ten(index-16):'0';
    put('delta',label);$('added').setAttribute('aria-valuetext',label);
    put('gravity',number(row.g_minus));
    put('clock',index?number(row.redshift_time):'∞');
    put('stability',index?
      'При неизменной внешней среде внутренняя граница стала простым корнем. Даже малое поступление массы возвращает экспоненциальное усиление.':
      'Без добавки массы внутренний корень кубический. Экспоненциальное усиление отсутствует. Точка δM = 0 лежит вне логарифмической шкалы.');
    const xs=narrow('massChart')?[-15,-9,-3]:[-15,-12,-9,-6,-3];
    const g=axes('massChart',[-15,-3],[-10,-1],ticks(xs,ten),ticks([-10,-8,-6,-4,-2],ten),'δM',48);
    const series=key=>data.degenerate.slice(1).map((r,i)=>[i-15,Math.log10(r[key])]);
    g.paint(series('g_minus'),green,2);
    g.paint(series('g_asymptotic'),purple,2,[5,5]);
    for(const [x,y] of series('g_minus'))g.dot(x,y,green,2.7);
    if(index){g.marker(index-16);g.dot(index-16,Math.log10(row.g_minus),white,4.5);}
  }
  for(const [id,v] of [['pulse',40],['whole',1000],['inside',770],['beyond',880]]){
    const first=id==='pulse'||id==='whole';
    $(id).onclick=()=>{$(first?'extent':'place').value=v;(first?bounds:path)();};
  }
  const actions={extent:bounds,budget:bounds,place:path,epoch:tail,added:mass};
  for(const [id,fn] of Object.entries(actions))$(id).addEventListener('input',fn);
  function draw(){bounds();path();tail();mass();}
  window.addEventListener('resize',draw);draw();
})();
