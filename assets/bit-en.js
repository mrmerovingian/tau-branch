(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const scope = byId('scope');
  const fmt = (number,n=6) => number.toFixed(n).replace('-', '−');
  function plot() {
    const input = Number(document.querySelector('[name=bit]:checked').value);
    const square = document.querySelector('[name=read]:checked').value==='square';
    const values = window.bitTrace.map(([time,positive,negative])=>{
      const value = input===1 ? positive : input===-1 ? negative : 0;
      return [time, square ? value*value : value];
    });
    const center = values.find(([time])=>time===0)[1];
    byId('amplitude').textContent = (center>0 && !square?'+':'')+fmt(center);
    byId('decoded').textContent = center===0 ? 'No signal' : square ? 'Indistinguishable bits' :
      'Received bit '+(center>0 ? 1 : 0);
    byId('legend').textContent = square?'Field squared Y²':'Normalised field Y';
    byId('caption').textContent = !input ? 'Zero initial data give zero response. This control is distinct from encoding bit 0.'
      : square ? 'Both inputs yield the same curve. Squaring the field removes its sign.'
      : 'The sign at the pulse centre identifies the input. The dashed line marks the readout time.';
    const width = Math.max(275,scope.clientWidth), height=Math.max(220,Math.min(315,width*.49));
    const left=32, right=width-24, top=16, bottom=height-34;
    const X=t=>left+(t+.04)*(right-left)/.08;
    const Y=v=>top+(bottom-top)*(1-v)/2;
    const svg = [];
    for(const level of [-1,0,1]){
      svg.push(`<path d="M${left} ${Y(level)}H${right}" stroke="${level===0?'#585860':'#2a2a31'}"/>
        <text x="18" y="${Y(level)+4}">${level}</text>`);
    }
    for (const time of [-.04,-.02,0,.02,.04]){
      svg.push(`<text x="${X(time)}" y="${bottom+21}">${time===0?'0':fmt(time,2)}</text>`);
    }
    const points=values.map(([t,v])=>X(t).toFixed(2)+','+Y(v).toFixed(3)).join(' ');
    svg.push(`<path d="M${X(0)} ${top}V${bottom}" stroke="#888" stroke-dasharray="3 5"/>
      <polyline points="${points}" fill="none" stroke="#bc98ff" stroke-width="2.3"/>
      <circle cx="${X(0)}" cy="${Y(center)}" r="4.8" fill="white" stroke="#070707" stroke-width="1.2"/>`);
    scope.setAttribute('viewBox','0 0 '+width+' '+height);
    scope.innerHTML=svg.join('');
  }
  document.querySelectorAll('input').forEach(radio=>radio.onchange=plot);
  new ResizeObserver(plot).observe(scope);
  plot();
})();
