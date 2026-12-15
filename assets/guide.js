(() => {
const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru',t=(a,b)=>ru?a:b;
const button=document.querySelector('.menu'),menu=$('menu');
button.onclick=()=>button.setAttribute('aria-expanded',menu.classList.toggle('open'));
function close(){button.setAttribute('aria-expanded','false');menu.classList.remove('open')}
menu.onclick=close;document.addEventListener('keydown',e=>{if(e.key==='Escape')close()});
function jump(){
 const id=decodeURIComponent(location.hash.slice(1)),el=$(id);
 for(const a of document.querySelectorAll('.langs a')){a.hash=location.hash;a.search=location.search;}
 if(el&&el.tagName==='DETAILS'){el.open=true;requestAnimationFrame(()=>el.scrollIntoView())}
}
window.addEventListener('hashchange',jump);
if($('search')){
 $('search').value=new URLSearchParams(location.search).get('q')||'';
 const entries=Array.from(document.querySelectorAll('[data-entry]'));
 const filter=()=>{
  let n=0;const q=$('search').value.toLowerCase().trim().split(/\s+/);
  for(const e of entries){
   const match=q.every(f=>e.dataset.entry.toLowerCase().includes(f));
   e.hidden=!match;n+=match?1:0;
  }
  for(const g of document.querySelectorAll('.group'))g.hidden=!g.querySelector('[data-entry]:not([hidden])');
  $('count').textContent=n+' / '+entries.length;
  $('empty').hidden=n!==0
 };
 $('search').oninput=filter;
 const reset=()=>{$('search').value='';filter()};
 $('empty').onclick=reset;for(const a of document.querySelectorAll('aside a'))a.onclick=reset;
 window.addEventListener('hashchange',reset);filter()
}
jump();
if(!$('cap'))return;
const num=x=>x.toLocaleString(ru?'ru-RU':'en-US',{maximumFractionDigits:4,minimumFractionDigits:3});
function plot(){
 const m=+$('cap').value,x=+$('ray').value/100;
 $('amount').textContent=m===100?'⅓':num(m/300);
 $('ratio').textContent=num(x);$('B').textContent=num(Math.sqrt(3/(1+x+x*x)));
 const py=200-435*m/300;
 $('massLine').setAttribute('d','M30 '+py+'H420');
 $('massPath').setAttribute('d',Array.from({length:301},(_,i)=>{const b=Math.sqrt(3)*i/300;return(i?'L':'M')+(30+195*b)+' '+(200-435*b*(1-b*b/3)/2)}).join(' '));
 $('status').textContent=m<=100?t('При таком ограничении путь из строго захваченной сферы к неограниченному расширению исключён.','Under this cap a strictly trapped sphere cannot reach unbounded expansion.'):t('Порог допускает специальные примеры. Для вывода о конкретном решении одной массы мало.','The cap allows special examples. Mass alone cannot decide the fate of a particular solution.')
}
$('cap').oninput=$('ray').oninput=plot;$('exact').onclick=()=>{$('cap').value=100;plot()};plot();
})();
