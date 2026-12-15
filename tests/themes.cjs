// Playwright, local files, no online assets.
const { chromium } = require("playwright");
const { pathToFileURL } = require("node:url");
const { resolve } = require("node:path");
const assert = require("node:assert/strict");
const fs=require("node:fs");
const last=JSON.parse(fs.readFileSync('data/metrics.json','utf8')).combined_points.at(-1);
const modelPath=require('./model-path.cjs');
const url=f=>pathToFileURL(resolve(modelPath(f))).href;
(async()=>{
 const browser=await chromium.launch({executablePath:process.env.BRANCH_BROWSER||undefined,headless:true,chromiumSandbox:true,args:['--disable-background-networking','--disable-component-update']});
 try{
  const p=await browser.newPage({offline:true,reducedMotion:'reduce'});
  const errors=[];p.on('pageerror',e=>errors.push(e.message));p.on('requestfailed',r=>errors.push(r.url()));
  p.setDefaultTimeout(4000);
  const dir='tmp/run079';fs.mkdirSync(dir,{recursive:true});
  const theme=()=>p.getAttribute('html','data-theme');
  const change=async color=>{if(await theme()!==color)await p.click('.theme-toggle');assert.equal(await theme(),color)};
  async function fit(label){
    const issues=await p.evaluate(()=>{
      // Model canvases extend into the margins by design. Test the viewport and text separately.
      const pages=['html','header .wrap','.bar','.graph-card','.header-in','.ledger','.ledger-grid','.bench','.languages'];
      const issues=[...document.querySelectorAll(pages.join(','))].filter(a=>a.scrollWidth>a.clientWidth+2).map(a=>[a.className||a.tagName,a.scrollWidth-a.clientWidth]);
      for(const node of document.querySelectorAll('main p,main h1,main h2,main h3,main button,main input')){
        if(!node.clientWidth||node.closest('dialog,[hidden],.sr-only'))continue;
        const box=node.getBoundingClientRect();
        if(box.right>innerWidth+2||box.left<-2)issues.push([node.tagName,node.className,Math.round(box.right)]);
      }
      const links=[...document.querySelectorAll('header a,header button,.word,.brand,.languages span')].map(a=>a.getBoundingClientRect()).filter(a=>a.width);
      for(let i=0;i<links.length;i++)for(const b of links.slice(i+1)){
        const a=links[i];
        if(Math.min(a.right,b.right)>Math.max(a.left,b.left)+1 && Math.min(a.bottom,b.bottom)>Math.max(a.top,b.top)+1)issues.push('overlap');
      }
      return issues;
    });
    if(issues.length)errors.push([label,issues]);
  }
  const shot=async name=>p.screenshot({path:dir+'/'+name+'.png'});
  const jump=async id=>{await p.evaluate(id=>document.getElementById(id).scrollIntoView({behavior:'instant'}),id);await p.waitForTimeout(80)};
  for(const [lang,width] of [['ru',1440],['en',1240],['ru',1024],['ru',925],['en',801],['ru',801],['ru',421],['ru',420],['ru',390],['ru',375],['ru',320],['en',320]]){
    const suffix=lang==='ru'?'.ru.html':'.html';
    await p.setViewportSize({width,height:900});
    await p.goto(url('index'+suffix));
    const name=lang+width;
    for(const color of ['dark','light']){
      await change(color);await fit(name+color);
      await p.evaluate(()=>scrollTo(0,0));
      if([390,1440,801].includes(width)&&color==='light'){await shot(name+'Light')}
      await jump('numbers');
      if([390,1440].includes(width))await shot(name+color+'Stats');
      assert.equal(await p.locator('#samples span').count(),17);
      for(let i=0;i<4;i++){
        await p.click('[data-series="'+i+'"]');
        const slider=p.locator('#traceTime');
        await slider.press('Home');assert.equal(await slider.inputValue(),'0');
        await slider.press('End');assert.equal(await slider.inputValue(),'16');
        const digits=(await p.innerText('#traceCount')).replace(/\D/g,'');
        assert.equal(digits,String([last.output_tokens,last.input_tokens-last.cached_input_tokens,last.cached_input_tokens,last.followup_task_calls][i]));
      }
      await p.click('[data-series="0"]');
      const plot=await p.locator('#traceTime').boundingBox();
      await p.mouse.click(plot.x+plot.width/2,plot.y+plot.height/2);assert.equal(await p.inputValue('#traceTime'),'7');
      await p.locator('#traceTime').press('End');
      await p.locator('#numbers details summary').click();
      await fit(name+'details');
      await p.locator('#numbers details summary').click();
    }
    if([1440,390].includes(width)){
      for(const id of ['applications','route','limit','runs','direction','labtest','runtime']){await jump(id);await shot(name+'Light'+id)}
    }
    if(width<=800){await p.click('.menu');await p.click('#menu a[href$="#numbers"]');assert.equal(await p.getAttribute('.menu','aria-expanded'),'false')}
    await p.evaluate(()=>location.hash='numbers');
    await p.locator('.langs a[lang='+(lang==='ru'?'en':'ru')+']').click();
    await p.waitForURL('**#numbers');assert.equal(await theme(),'light');
    for(const model of ['sources','r2','atlas','library','threshold','bounce','bit','affine','multiverse']){
      if(!fs.existsSync(modelPath(model+suffix)))continue;
      await p.goto(url(model+suffix));assert.equal(await theme(),'light');await fit(name+model);
      if([1440,390].includes(width)&&['r2','bit','atlas','bounce','threshold'].includes(model))await shot(name+'Light'+model);
      if(model==='sources'){
        assert(await p.locator('.citation').count()>900);
        await p.fill('#search','1407.6995');assert(await p.locator('.citation:visible').count()>=1);
        await p.fill('#search','');if([390,1440].includes(width))await shot(name+'Sources');
      }
      if(model==='bit'){
        await p.click('.model-switch');assert.equal(await p.locator('#model-picker .picker-groups a').count(),112);
        if(width===1440)await shot('lightPicker');await p.keyboard.press('Escape');
      }
    }
    console.log(lang,width,errors.length);
  }
  await p.emulateMedia({reducedMotion:'no-preference'});await p.goto(url('index.html'));
  await jump('numbers');await p.click('[data-series="1"]');
  assert(await p.locator('#lineTrace').evaluate(e=>e.getAnimations().length>0));
  await p.emulateMedia({reducedMotion:'reduce'});await p.reload();await p.click('[data-series="2"]');
  assert.equal(await p.locator('#lineTrace').evaluate(e=>e.getAnimations().length),0);
  console.log(JSON.stringify(errors.slice(0,16)));assert.deepEqual(errors,[]);
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
