const paths=require('../data/model-paths.json');
module.exports=file=>file.replace(/^([\w-]+)(\.ru)?\.html$/,(_,key,ru)=>
  (paths[key]||key)+(ru||'')+'.html');
