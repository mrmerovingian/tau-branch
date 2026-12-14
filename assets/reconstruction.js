(function(){
  'use strict';
  // D is the total variation distance of two conditional laws of the observations.
  function series(k,p,e,n) {
    if(!Number.isInteger(k)||k<1||k>4||!(p>=0 && p<=1)||!(e>=0 && e<=.5)||
       !Number.isInteger(n)||n<0||n>10000)throw new RangeError('Invalid tree or error rate');
    let s=1,z=1,l=1;
    const th=1-2*e,lambda=k*p*th**2,out=[];
    const union=x=>x===0?0:-Math.expm1(k*Math.log1p(-x));
    for(let i=0;i<=n;i++) {
      const one=s*th**i;
      out.push({n:i,lo:Math.max(l,one),hi:Math.min(s,Math.sqrt(z)),one,s});
      s=union(p*s);z=union(p*th**2*z);
      l=lambda*l/(1+(1-1/k)*lambda*l);
    }
    return out;
  }
  function threshold(k,successPercent,errorPercent){
    // Integer comparisons, including critical points like k=4, p=1, e=1/4.
    const product=k*successPercent*(100-2*errorPercent)**2;
    const bound=product>1e6?k*(product-1e6)/((k-1)*product):
        Number(k===1 && product===1e6);
    return {lambda:product/1e6,bound};
  }
  const api={series,threshold};
  if(typeof module==='object')module.exports=api;
  else window.reconstruction=api;
})();
