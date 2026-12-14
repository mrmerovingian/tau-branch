// Generate the SI reference table with the same model used by the visualisation.
'use strict';
const fs=require('node:fs'),path=require('node:path');
const {model}=require('../assets/assembly-model.js');
const rows=[model()];
for(const R of [50,100,500])for(const w of [.005,.016,.05,.1])
  for(const lambda of [.01,.3,1])for(const eta of [.01,.1,.3]){
    if(R!==100||w!==.016||lambda!==.3||eta!==.1)rows.push(model(R,w,lambda,eta));
  }
const lines=[Object.keys(rows[0]).join(','),...rows.map(r=>Object.values(r).join(','))];
fs.writeFileSync(path.join(__dirname,'../data/assembly.csv'),lines.join('\n')+'\n');
console.log(rows.length,'growth scenarios',rows[0]);
