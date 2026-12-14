/* An independent Bernoulli trial per potential child. No fitted parameters. */
(function () {
  'use strict';
  function check(k,p,n=0) {
    if (!Number.isInteger(k) || k<1 || k>4 || !(p>=0 && p<=1) ||
        !Number.isSafeInteger(n) || n<0) throw RangeError('Invalid branching parameters');
  }
  function survival(k,p,n) {
    check(k,p,n);
    if (!n || p===1) return 1;
    if (k===1) return p**n;
    let s=1;
    for (let i=0;i<n && s;i++) s=-Math.expm1(k*Math.log1p(-p*s));
    return s;
  }
  function limit(k,p) {
    check(k,p);
    if (p===1) return 1;
    if (k*p<=1) return 0;
    // Solve p sum (1-p*s)^j = 1, removing the trivial extinction root.
    // Expand around s=0 to keep precision close to criticality.
    let lo=0,hi=1;
    for (let i=0;i<90;i++) {
      const mid=(lo+hi)/2,x=p*mid;
      const loss=k===2?x:k===3?x*(3-x):x*(6-x*(4-x));
      if ((k*p-1)>p*loss) lo=mid;
      else hi=mid;
    }
    return (lo+hi)/2;
  }
  function hash(seed,id) {
    let h=seed|0;
    for (const d of id) h=Math.imul(h^d.charCodeAt(0),16777619);
    h=Math.imul(h^(h>>>16),0x7feb352d);
    h=Math.imul(h^(h>>>15),0x846ca68b);
    return ((h^(h>>>16))>>>0)/4294967296;
  }
  function tree(k,p,n,seed=1) {
    check(k,p,n);
    if (n>5) throw RangeError('At most five rendered generations');
    const nodes=[{id:'',level:0,parent:null}];
    for (const a of nodes) {
      if (a.level===n) break;
      for (let child=1;child<=k;child++) {
        const id=a.id+child;
        if (hash(seed,id)<p) nodes.push({id,level:a.level+1,parent:a.id});
      }
    }
    return nodes;
  }
  function learningError(n,q){
    if (!Number.isInteger(n) || n<1 || n>51 || !(n%2) || !(q>=0 && q<=.5))
      throw RangeError('Invalid training set or noise probability');
    let result=0,choose=1;
    for(let j=0;j<=n;j++){
      if(j>n/2)result+=choose*q**j*(1-q)**(n-j);
      choose*= (n-j)/(j+1);
    }
    return result;
  }
  const api={tree,survival,limit,hash,learningError};
  if (typeof module==='object') module.exports=api;
  else window.generations=api;
})();
