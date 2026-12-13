'use strict';
function classifyTail(row){
  const density=row.k<2?'Расходится':row.k===2?'Конечна':'Стремится к нулю';
  const jump=row.k<=1?'Расходится':'Конечен';
  return {density,jump,valid:row.wave.length>0};
}
if(typeof module!=='undefined')module.exports=classifyTail;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id);
  const put=(id,value)=>$(id).textContent=value;
  const select=name=>document.querySelector(`input[name="${name}"]:checked`).value;
  const fmt=(v,n=2)=>v.toFixed(n).replace('.',',').replace('-','−');
  const power=n=>String(n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  const sci=v=>{
    if(!v||v>=.01&&v<1000)return fmt(v,4);
    const [base,exp]=v.toExponential(2).split('e');
    return base.replace('.',',')+' × 10'+power(Number(exp));
  };
  const mint='#8ce5bd',pink='#ff85c6',violet='#be9dff',grey='#9999a4';
  let row,shell=false,frame=0;
  function graph(id){
    const canvas=$(id),ctx=canvas.getContext('2d'),dpr=window.devicePixelRatio||1;
    const w=canvas.clientWidth,h=canvas.clientHeight;
    canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
    ctx.setTransform(dpr,0,0,dpr,0,0);ctx.font='12px Menlo, monospace';
    const l=id==='signal'?40:53,r=w-24,t=14,b=h-28;
    const line=(pts,color,width=1,dash=[])=>{
      ctx.beginPath();ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);
      for(const p of pts)ctx.lineTo(...p);
      ctx.stroke();ctx.setLineDash([]);
    };
    const label=(x,y,s,align='center',color='#adadb5')=>{
      ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(s,x,y);
    };
    const dot=(x,y,color)=>{
      ctx.fillStyle=color;ctx.beginPath();ctx.arc(x,y,4,0,2*Math.PI);ctx.fill();
    };
    return {ctx,l,r,t,b,w,h,line,label,dot};
  }
  function evolution(){
    const {l,r,t,b,w,h,line,label,dot}=graph('evolution');
    const pos=Number($('tailTime').value),[at,I,ratio]=row.path[pos];
    const X=x=>l+x*(r-l)/48;
    const log=!shell||row.ratio_end>100;
    const value=p=>shell?p[2]:p[1];
    const data=row.path.slice(shell?0:1).map(p=>[p[0],log?Math.log10(value(p)):value(p)]);
    const lo=Math.min(...data.map(p=>p[1])),hi=Math.max(...data.map(p=>p[1]));
    const step=log?Math.max(1,Math.ceil((hi-lo)/4)):0;
    const a=log?step*Math.floor(lo/step):1,c=log?step*Math.ceil(hi/step):hi;
    const Y=y=>b-(y-a)*(b-t)/(c-a);
    const n=log?Math.round((c-a)/step):4;
    for(let j=0;j<=n;j++){
      const v=a+(c-a)*j/n;
      line([[l,Y(v)],[r,Y(v)]],'#29292e');
      label(l-8,Y(v)+4,log?'10'+power(Math.round(v)):fmt(v,c<1.01?4:c<1.1?3:2),'right');
    }
    for(let x=0;x<=48;x+=w<460?12:6)label(X(x),h-6,String(x));
    label(w-2,h-6,'x','right');
    const cut=!shell && row.exit_x>0 && row.exit_x<48?row.exit_x:null;
    const curve=data.map(([x,y])=>[X(x),Y(y)]);
    const color=shell?violet:mint;
    if(cut){
      const split=data.findIndex(p=>p[0]>=cut);
      line(curve.slice(0,split+1),color,2.4);
      line(curve.slice(split),grey,1.7,[5,5]);
      line([[X(cut),t],[X(cut),b]],pink,1,[4,4]);
      label(X(cut)+5,t+12,'Γ = 0','left',pink);
    }else line(curve,color,2.4);
    line([[X(at),t],[X(at),b]],'#b5b5bc',1,[3,4]);
    const v=shell?ratio:I;
    dot(X(at),Y(log?Math.log10(v):v),'white');
    put('now','x = '+fmt(at));
    $('tailTime').setAttribute('aria-valuetext',fmt(at));
    put('quantity',shell?'δ / δ₀ = '+sci(ratio):'I = '+sci(I));
    let note=shell?'Отношение скачков массы на отдельной исходящей оболочке.':
      cut?`При x ≈ ${fmt(cut,3)} нормальная производная радиуса Γ обращается в нуль. Пунктиром показано продолжение внешней геодезической за границей модели вещества.`:
      row.exit_x>48?`Первый нуль Γ за пределами графика при x ≈ ${fmt(row.exit_x)}.`:
      `Нормальная производная радиуса Γ остаётся положительной. При x = 48 она равна ${fmt(row.gamma_end,5)}.`;
    put('caption',note);
    $('evolution').setAttribute('aria-label',`${$('quantity').textContent} при x = ${fmt(at)}. ${note}`);
  }
  function receiverPlot(){
    if(!row.wave.length)return;
    const bit=select('bit'),col=bit==='1'?1:2;
    const {l,r,t,b,w,h,ctx,line,label,dot}=graph('signal');
    const start=row.arrival-.06,end=row.arrival+.05;
    const X=x=>l+(x-start)*(r-l)/(end-start),Y=y=>t+(1.12-y)*(b-t)/2.24;
    const span=readWindow(row.wave,bit),{hit}=receiver(row.wave,bit,0);
    ctx.fillStyle='rgba(140,229,189,.13)';
    ctx.fillRect(X(span.start),t,X(span.end)-X(span.start),b-t);
    for(const v of [-1,-.5,0,.5,1]){
      const level=Math.abs(v)===.5;
      line([[l,Y(v)],[r,Y(v)]],level?'#9898a4':'#29292e',1,level?[4,5]:[]);
      label(l-6,Y(v)+4,fmt(v,Number(level)),'right');
    }
    const gap=w<450?.04:.02;
    for(let j=Math.ceil(start/gap);j*gap<end-.003;j++)label(X(j*gap),h-5,fmt(j*gap));
    label(w-3,h-5,'T','right');
    line(row.wave.filter(([t])=>t>=start&&t<=end).map(p=>[X(p[0]),Y(p[col])]),bit==='1'?mint:violet,2.2);
    dot(X(hit[0]),Y(hit[1]),pink);
    put('peak','Пик |Y| ≈ '+fmt(Math.max(...row.wave.map(p=>Math.abs(p[col]))),5));
    put('answer',`Принят бит ${hit[1]>0?'1':'0'}. Интервал уверенного чтения длится ${fmt(span.end-span.start,5)} при шаге выборки 0,005.`);
    put('clock',`Первое срабатывание без шума при T = ${fmt(hit[0],3)}. Начальный сдвиг выборки равен нулю.`);
    $('signal').setAttribute('aria-label',$('answer').textContent+' '+$('clock').textContent);
  }
  function update(){
    const exp=select('law')==='exp';
    $('exp').hidden=!exp;$('power').hidden=exp;
    const k=exp?Number(select('k')):-Number(select('n'));
    row=window.tailsData.find(p=>p.k===k&&p.energy===Number(select('energy')));
    const {density,jump,valid}=classifyTail(row);
    put('density',density);put('jump',jump);
    put('status',valid?'Прочитан':'Исход неизвестен');
    $('density').dataset.tone=k<2?'warn':'good';
    $('jump').dataset.tone=k<=1?'warn':'good';
    $('status').dataset.tone=valid?'good':'';
    $('write').hidden=$('readout').hidden=!valid;
    $('limit').hidden=$('example').hidden=valid;
    put('radius',fmt(row.yc,6));put('gravity',fmt(row.g,6));
    if(!valid){
      put('answer','Судьба бита неизвестна.');
      if(row.exit_x>0){
        put('reason','Нарушено условие Γ > 0');
        put('detail',`При x ≈ ${fmt(row.exit_x,3)} нормальная производная радиуса на поверхности шара обращается в нуль. Уравнения среды в выбранных координатах теряют регулярность до чтения.`);
      }else if(k<2){
        put('reason','Плотность расходится');
        put('detail','Скачок массы на оболочке остаётся конечным. При этом плотность излучения неограниченно растёт, что исключает гладкий переход в рассматриваемой модели.');
      }else{
        put('reason','Пограничный случай k = 2');
        put('detail','Плотность имеет конечный ненулевой предел. Для гладкого перехода нужно задать согласованное продолжение потока за горизонтом. Сквозной расчёт для этого случая не выполнялся.');
      }
    }
    evolution();receiverPlot();
  }
  function stop(){cancelAnimationFrame(frame);frame=0;put('play','Пуск')}
  for(const e of document.querySelectorAll('input[type=radio]')) e.onchange=()=>{stop();update()};
  for(const id of ['local','shell'])$(id).onclick=()=>{
    shell=id==='shell';
    $('shell').setAttribute('aria-pressed',String(shell));
    $('local').setAttribute('aria-pressed',String(!shell));evolution();
  };
  $('tailTime').oninput=()=>{stop();evolution()};
  $('evolution').onclick=e=>{
    stop();const rect=$('evolution').getBoundingClientRect();
    $('tailTime').value=Math.round(192*(e.clientX-rect.left-53)/(rect.width-77));evolution();
  };
  $('example').onclick=()=>{
    stop();
    document.querySelector('input[name=law][value="exp"]').checked=true;
    document.querySelector('input[name=k][value="4"]').checked=true;
    update(); $('write').querySelector('input:checked').focus({preventScroll:true});
  };
  $('play').onclick=()=>{
    if(frame){stop();return}
    put('play','Пауза');
    let i=Number($('tailTime').value);
    const start=performance.now()-(i>=192?0:i)*45;
    function tick(now){
      i=Math.max(1,Math.round((now-start)/45));
      $('tailTime').value=i;evolution();
      if(i>=192)stop();else frame=requestAnimationFrame(tick);
    }
    frame=requestAnimationFrame(tick);
  };
  update();
  new ResizeObserver(()=>{evolution();receiverPlot()}).observe($('evolution'));
})();
