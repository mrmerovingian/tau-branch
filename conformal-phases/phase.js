(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const el = id => document.getElementById(id);
  const fmt = x => x.toLocaleString(ru?'ru-RU':'en-US',{maximumFractionDigits:3});
  const input = el('family');
  function update(){
    const k = Math.max(1+Math.SQRT2,Number(input.value));
    const m = 2*k/(k*k-1);
    const leftY = 229-204*m;
    el('left').setAttribute('d','M16 '+leftY+' L220 229');
    el('patch').setAttribute('d','M16 '+leftY+' L220 229 H424 V309 H16Z');
    // Equal-angle rays in the physical (x,t) plane. They are not geodesics.
    const theta = Math.PI+2*Math.atan((k+1)/(k-1));
    let rays='';
    for(let i=1;i<25;i++){
      const angle=Math.PI/2+(theta-Math.PI/2)*i/25;
      const dx=Math.sin(angle), dy=-Math.cos(angle);
      const r=Math.min(204/Math.abs(dx),dy>0 ? 80/dy : -229/dy);
      rays+='M220 229L'+(220+r*dx)+' '+(229+r*dy);
    }
    el('rays').setAttribute('d',rays);
    el('value').textContent=fmt(k);
    input.setAttribute('aria-valuetext',fmt(k));
    el('vplus').textContent=fmt(Math.max(0,3*k*k*(1-8*k*k/(k*k+1)**2)));
    el('vminus').textContent=fmt(3*k*k);
    el('type').textContent=k===1+Math.SQRT2 ?
      (ru?'Левая грань световая. Правая пространственноподобна.':'The left face is null. The right face is spacelike.') :
      (ru?'Обе грани пространственноподобны.':'Both faces are spacelike.');
  }
  input.addEventListener('input',update);
  update();
  const gamma=el('gamma');
  function critical(){
    const g=Number(gamma.value);
    el('gammaOut').textContent=fmt(g);
    el('weightValue').textContent=g>7?fmt(7/(g-7)):'∞';
    el('verdict').textContent=g>7?
      (ru?'Интеграл сходится. При условиях теоремы C значение исключено на любой последовательности к границе.':'The integral converges. Theorem C excludes the value on every sequence to the boundary.'):
      (ru?'Интеграл расходится. Существует пример с бесконечным числом пересечений уровня на одной геодезической.':'The integral diverges. One example crosses the level infinitely often on a single geodesic.');
  }
  gamma.addEventListener('input',critical);
  critical();
})();
