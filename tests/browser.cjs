const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const path=require("node:path");
const modelPath=require('./model-path.cjs');
const url=file=>require("node:url").pathToFileURL(path.resolve(modelPath(file))).href;
(async()=>{ const browser=await chromium.launch({executablePath:process.env.BRANCH_BROWSER||undefined,headless:true,chromiumSandbox:true,args:["--disable-background-networking","--disable-component-update","--no-first-run"]});
try{const page=await browser.newPage({reducedMotion:"reduce",offline:true});const errors=[];page.on("pageerror",e=>errors.push([page.url(),e.message]));page.on("requestfailed",r=>errors.push(r.url()));page.setDefaultTimeout(3000);const fs=require("fs");const ids=JSON.parse(fs.readFileSync("data/guide.json","utf8")).flatMap(g=>g[2].map(e=>e[0]));let verified=0;let sizes=[];
for (const suffix of [".ru.html",".html"]){
await page.setViewportSize({width:suffix===".html"?1240:390,height:880});
for(const id of ids){
 const file=id+suffix;
 try{
 await page.goto(url(file),{timeout:20000});
 if(!await page.locator("h1").count()) console.log("no heading",file);
 if(!["conformal-phases/index","threshold"].includes(id)){
 const a=await page.locator('#model-picker .picker-groups a').count();
 assert.equal(a,112,file);
 }
 let size=await page.evaluate(()=>document.documentElement.scrollWidth-window.innerWidth);
 if(size>2)sizes.push([file,size]);verified++;
 }catch(e){console.log(file,e.message);errors.push(file)}
}
console.log("checked",verified);
}
console.log('overflow', sizes);assert(!sizes.length);
for(const [lang,w,h] of [['ru',1380,900],['en',1280,810],['ru',390,850],['en',320,820]]){
await page.setViewportSize({width:w,height:h});let ext=lang=='ru'?'.ru.html':'.html';await page.goto(url('index'+ext));await page.waitForTimeout(230);
for(const k of ['index','library','atlas','threshold','bounce','neck','affine']){
 if(k!='index')await page.goto(url(k+ext));let sw=await page.evaluate(()=>document.documentElement.scrollWidth);assert(sw<=w+1,[k,lang,w,sw].join(' '));
 if(k=='index'){await page.click('#motion');await page.click('#reset');await page.click('#motion')}
 if(k=='library'){await page.fill('#search','mass-threshold');assert(await page.locator('.asset:visible').count()>0)}
 if(k=='atlas'){await page.fill('#search','threshold');await page.locator('#m-threshold summary').click();assert(await page.locator('#m-threshold .formula').isVisible());}
 if(k=='threshold'){let first=await page.innerText('#status');await page.press('#cap','ArrowRight');assert.notEqual(first,await page.innerText('#status'));await page.click('#exact');assert.equal(first,await page.innerText('#status'))}
}
console.log(lang,w,'ok');
}await page.setViewportSize({width:1280,height:850});for(const k of ['threshold','atlas','library','bounce','index']){await page.goto(url(k+'.ru.html')+(k==='atlas'?'#m-threshold':''));if(k==='bounce'){
 await page.click('.model-switch');
 const search=page.locator('#model-picker input[type=search]');await search.fill('порог начальной массы');
 assert.equal(await page.locator('.picker-groups a:visible').count(),1);
 await search.fill('');
 assert.equal(await page.locator('.picker-groups a:visible').count(),112)
} if(k==='library')await page.fill('#search','масса');await page.waitForTimeout(220);
}
for (const file of ['notes/threshold.ru.html','notes/affine.ru.html','notes/neck.ru.html','origins/cosmos.html']) {
 await page.goto(url(file));assert(await page.locator('h1').count()>0);
 if(file.includes('threshold'))assert(await page.locator('math').count()>1200);
}
await page.goto(url('atlas.ru.html')+'#m-affine');await page.waitForTimeout(150);assert(await page.locator('#m-affine .essay').isVisible());
await page.locator('.langs a[lang=en]').click();await page.waitForTimeout(150);assert(await page.locator('#m-affine .essay').isVisible());
console.log("Navigation, search, language and mathematics OK");
console.log('errors',errors.slice(0,10)); assert(!errors.length)}finally{await browser.close()}})().catch(e=>{console.error(e);process.exitCode=1})
