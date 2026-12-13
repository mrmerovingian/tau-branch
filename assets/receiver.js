'use strict';
function receiver(wave,bit,phase) {
  const samples=[];
  if(bit==='off') return {samples,hit:null};
  let i=1;
  const col=bit==='1'?1:2;
  for(let n=0; ;n++){
    const t=(phase+100*n)/20000;
    if(t>wave.at(-1)[0])break;
    while(wave[i][0]<t)i++;
    const a=wave[i-1], b=wave[i];
    const y=a[col]+(b[col]-a[col])*(t-a[0])/(b[0]-a[0]);
    samples.push([t,y]);
  }
  const hit=samples.find(s=>Math.abs(s[1])>.5);
  return {samples,hit};
}
// Conservative interval, measured between stored samples. Linear interpolation
// keeps the signed waveform above 0.9 throughout this entire interval.
function readWindow(wave,bit){
  const sign=bit==='1'?1:-1,col=bit==='1'?1:2;
  const first=wave.findIndex(p=>sign*p[col]>.9);
  if(first<0 || wave.slice(0,first).some(p=>sign*p[col]<=-.1))return null;
  let last=first;
  while(last+1<wave.length && sign*wave[last+1][col]>.9)last++;
  return {start:wave[first][0],end:wave[last][0]};
}
if(typeof module!=='undefined') module.exports={receiver,readWindow};
