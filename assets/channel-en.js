'use strict';
const channelView={
  row(data,name){return data.central.find(r=>r.N===1600&&r.case===name);},
  minimum(e){return Math.floor(100*1.0149/e)/100;},
  quantum(data,mode,i){
    const [basis,half]=data.receiver;
    if(mode==='basis'){
      const p=.5+i/200;
      const {K,I}=data['receiver-check'].at(-1);
      const gap=Math.sqrt(K/I)/(.04*(3*2.13**2/(16*Math.PI*.41)));
      return {x:p*100,success:p,ratio:basis.ratio-gap*Math.sqrt(p*(1-p))};
    }
    if(mode==='weak'){
      const n=basis.budget*i/100;
      return {x:i/100,success:.5+2*(basis.P_max-.5)*Math.sqrt(n*(1-n)),ratio:i/100};
    }
    const sample=data['receiver-noise'][i];
    return {x:sample.sigma,success:sample.success,ratio:half.ratio};
  }
};
if(typeof module!=='undefined')module.exports=channelView;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id),val=id=>$(id).value,n=id=>Number(val(id));
  const put=(id,v)=>$(id).textContent=v, data=window.channelData, axes=window.tauAxes;
  const green='#8ce5bd',purple='#bd9aff',pink='#ff85c6';
  const short=x=>String(x).replace('-','−');
  const dec=(x,k=2)=>short(x.toFixed(k)),pct=p=>dec(100*p)+'%';
  const ticks=arr=>arr.map(x=>[x,short(+x.toPrecision(5))]);
  const unit=x=>'10'+[...String(x)].map(i=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(i)]).join('');
  function sci(x){
    if(!x)return '0';
    const [a,k]=x.toExponential(2).split('e');
    return short(a)+' × '+unit(+k);
  }
  function bound(){
    const rows=data.radial.filter(r=>r.case===val('window')),r=rows[n('budget')];
    put('cost',dec(r.budget/100));put('accuracy',dec(Math.ceil(10000*r.bound)/100)+'%');
    put('required',dec(channelView.minimum(rows[100].e))+' Mc²');
    $('budget').setAttribute('aria-valuetext',dec(r.budget/100)+' Mc²');
    const g=axes('limitChart',[0,1],[50,100],ticks([0,.25,.5,.75,1]),ticks([50,60,70,80,90,100]),'E/Mc²');
    const points=rows.map(p=>[p.budget/100,100*p.bound]);
    g.paint([...points,[1,50]],'#8ce5bd12',0);
    g.paint([[0,95],[1,95]],pink,1.5,[6,5]);g.paint(points,green,2.5);
    g.marker(r.budget/100);g.dot(r.budget/100,100*r.bound,green,5);
  }
  function path(){
    const name=val('flow'),r=channelView.row(data,name),key=val('quantity');
    const series=data['central-path'].filter(w=>w.case===name),p=series[n('clock')];
    put('time',dec(p.eta,3));put('radius',dec(p.r_mid,4));put('exit','η = '+dec(r.t_exit,5));
    put('valueA',sci(p.field));put('valueB',sci(p.dust));
    put('where',p.eta<=r.eta_cut_ray?'Before the data change':'Prescribed extension');
    $('clock').setAttribute('aria-valuetext','η = '+dec(p.eta,3));
    const max=Math.max(...series.map(w=>w[key]));
    const k=key==='r_mid'||!max?0:Math.floor(Math.log10(max));
    const factor=10**(-k),top=Math.max(1,Math.ceil(max*factor*2)/2);
    const labels={r_mid:'Radius in units of Rᵦ',flux:'Field and radiation flux',field:'Integrated field flux',dust:'Integrated radiation flux'};
    put('plotName',labels[key]+(k?', '+unit(k):''));
    const g=axes('pathChart',[0,1],[0,top],ticks([0,.25,.5,.75,1]),ticks([0,top/2,top]),'η',45);
    const c=r.eta_cut_ray;
    g.paint([[c,0],[c,top],[1,top],[1,0]],'#bd9aff20',0);
    g.paint([[c,0],[c,top]],purple,1.5,[5,4]);
    g.paint(series.map(w=>[w.eta,w[key]*factor]),green,2.25);
    g.marker(p.eta);g.dot(p.eta,p[key]*factor,green,5);
  }
  function signal(){
    const name=val('source'),r=channelView.row(data,name),perturbed=name.startsWith('common');
    const series=data['central-wave'].filter(w=>w.case===name);
    const signed=x=>(x>0?'+':'')+dec(x,6);
    put('raw',signed(r.y_surface));put('score',signed(r.out_score));put('residual',sci(Math.abs(r.residual)));
    put('readout',perturbed?'The same incoming wave makes the field negative for both messages. The sign of the response J distinguishes them.':'Without added interference, both readout methods recover the correct sign. The total wave and the contribution from the centre nearly coincide.');
    const g=axes('wave',[.94,1.06],[-2.75,1.25],ticks([.94,.97,1,1.03,1.06]),ticks([-2,-1,0,1]),'η');
    g.paint(series.map(w=>[w.eta,w.total]),purple,3.5);
    g.paint(series.map(w=>[w.eta,w.tag]),green,2,[5,3]);
    g.marker(1);g.dot(1,r.y_surface,purple,5);
  }
  function quantum(){
    const mode=val('code'),weak=mode==='weak',basis=mode==='basis';
    const count=weak||basis?100:200;
    const curve=Array.from({length:count+1},(_,i)=>channelView.quantum(data,mode,i));
    const r=curve[n('control')];
    put('controlLabel',weak?'Mean energy / Mc²':basis?'Target accuracy':'Detector noise σ');
    put('level',basis?pct(r.success):dec(r.x));
    put('max',basis?'100%':weak?'1':'2');
    $('control').setAttribute('aria-valuetext',$('level').textContent);
    put('quality',basis?'Ideal readout accuracy':'Probability of a correct answer');
    put('success',pct(r.success));put('energyName',basis?'Minimum in this family':'Encoding energy');
    put('energy',dec(r.ratio)+' Mc²');
    put('quantLabel',basis?'Minimum energy / Mc²':'Correct answers, %');
    put('explain',basis?'For two levels of the selected oscillator, an ideal projective measurement can recover the bit exactly. The energy includes the cost of removing vacuum correlations with the rest of the field.':weak?'With a shared phase reference, a sign measurement distinguishes the two superpositions of the vacuum and one quantum. At the original small amplitude, accuracy is about 50.00020%.':'At σ = 0 the two states give opposite signs without error. The model assumes independent Gaussian noise in units of the measured coordinate. The energy cost applies to the chosen encoding profile.');
    const x=basis?[50,62.5,75,87.5,100]:weak?[0,.25,.5,.75,1]:[0,.5,1,1.5,2];
    const y=basis?[100,125,150,175,200]:weak?[50,52,54,56,58]:[50,60,70,80,90,100];
    const g=axes('quantChart',[x[0],x[4]],[y[0],y[y.length-1]],ticks(x),ticks(y),basis?'P, %':weak?'E/Mc²':'σ');
    const Y=w=>basis?w.ratio:100*w.success;
    g.paint(curve.map(w=>[w.x,Y(w)]),green,2.4);g.marker(r.x);g.dot(r.x,Y(r),green,5);
  }
  function probe(){
    const start=n('total')*101,series=data.probe.slice(start,start+101);
    const r=series[n('share')];
    put('split',r.share+' / '+(100-r.share)+'%');
    $('share').setAttribute('aria-valuetext',r.share+'% for encoding');
    put('chance',dec(50*(1+r.TV),[5,6,7,11][n('total')])+'%');
    put('bits',sci(r.information)+' bits');
    const k=Math.floor(Math.log10(Math.max(...series.map(w=>w.information))));
    const factor=10**(-k);
    put('probeUnits','Information per readout, '+unit(k)+' bits');
    const g=axes('probeChart',[0,100],[0,7],ticks([0,25,50,75,100]),ticks([0,2,4,6]),'%');
    const pts=series.map(w=>[w.share,w.information*factor]);
    g.paint(pts,'#8ce5bd12',0);g.paint(pts,green,2.5);
    g.marker(r.share);g.dot(r.share,r.information*factor,green,5);
  }
  function choose(){
    const half=val('code')==='half';
    $('control').max=half?200:100;$('control').value=half?50:100;
    quantum();
  }
  for(const [id,fn] of Object.entries({budget:bound,window:bound,clock:path,flow:path,quantity:path,source:signal,share:probe,total:probe,control:quantum,code:choose})){
    $(id).addEventListener('input',fn);
  }
  for(const [id,time] of Object.entries({axis:0,meeting:156,end:200})){
    $(id).addEventListener('click',()=>{$('clock').value=time;path();});
  }
  const redraw=()=>{bound();path();signal();probe();quantum();};
  window.addEventListener('resize',redraw);
  choose();bound();path();signal();probe();
})();
