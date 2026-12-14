const test=require('node:test');
const assert=require('node:assert/strict');
const {learningError}=require('../assets/generations');
test('Neither separated record predicts the rule. Exchanging observations gives majority performance.',()=>{
  for(const n of [1,3,5,7]){
    const m=2**n;
    for(const q of [0,.1,.2,.5]){
      for(const b of [0,1]){
        const us=new Float64Array(m),vs=new Float64Array(m);
        let err=0;
        for(let u=0;u<m;u++)for(let v=0;v<m;v++){
          let p=1/m,ones=0;
          for(let i=0;i<n;i++){
            const bit=((u^v)>>i)&1;
            p*=bit===b?1-q:q;
            ones+=bit;
          }
          us[u]+=p;vs[v]+=p;
          if(Number(2*ones>n)!==b)err+=p;
        }
        for(const p of [...us,...vs])assert.ok(Math.abs(p-1/m)<1e-12);
        assert.ok(Math.abs(err-learningError(n,q))<1e-12);
      }
    }
  }
});
test('Finite training example and independent crosstalk',()=>{
  assert.ok(Math.abs(learningError(11,.1)-.00029570608)<1e-14);
  assert.ok(learningError(11,.1+.8*5e-7)>learningError(11,.1));
  assert.ok(Math.abs(learningError(51,.5)-.5)<1e-13);
  assert.throws(()=>learningError(6,.1),RangeError);
});
