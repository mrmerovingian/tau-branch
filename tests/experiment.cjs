const { chromium } = require("playwright");
const { pathToFileURL } = require("node:url");
const { resolve } = require("node:path");
const assert = require("node:assert/strict");
const fs=require('node:fs');
(async()=>{
 const br=await chromium.launch({executablePath:process.env.BRANCH_BROWSER||undefined,headless:true,chromiumSandbox:true,args:['--disable-background-networking','--disable-component-update']});
 try{
 const p=await br.newPage({offline:true,reducedMotion:'reduce'});
 const errors=[];p.on('pageerror',e=>errors.push(e.message));p.on('requestfailed',r=>errors.push(r.url()));
 p.setDefaultTimeout(4500);
 const dir='tmp/run079';fs.mkdirSync(dir,{recursive:true});
 for(const [lang,w,h] of [['ru',1440,900],['ru',390,850],['en',1280,840],['en',320,815],['ru',820,840],['ru',1024,880],['ru',320,815],['en',768,840]]){
    const suffix=lang==='ru'?'.ru.html':'.html';
    await p.setViewportSize({width:w,height:h});
    await p.goto(pathToFileURL(resolve('index'+suffix)).href);
    await p.waitForTimeout(130);
    const shot=async key=>p.screenshot({path:dir+'/'+lang+w+key+'.png'});
    await shot('home');
    const sw=await p.evaluate(()=>document.documentElement.scrollWidth);
    const widthErr=await p.evaluate(()=>[...document.querySelectorAll('.opening,.feature,.chapter, header, .wrap')].map(a=>[a.id,a.scrollWidth-a.clientWidth]).filter(a=>a[1]>3));
    console.log(lang,w,sw,widthErr);
    assert(sw<=w+1);
    assert.equal(await p.evaluate(()=>branchData.density.reduce((s,r)=>s+r[2],0)),35857);
    await p.click('#reset');await p.click('#motion');await p.waitForTimeout(160);await p.click('#motion');
    await p.locator('#frame').press('End');
    assert.match(await p.innerText('#slice'),/1[.,]127/);
    await p.locator('#surface').press('ArrowRight');
    for(const id of ['limit','runs','direction','critique','labtest']){
       await p.evaluate(id=>document.getElementById(id).scrollIntoView({behavior:"instant"}),id);
       await p.waitForTimeout(60);
       if(w===1440||w===390)await shot(id);
       if(id==='limit'){
         await p.click('[data-radius="1200"]');assert.match(await p.innerText('#gval'),/2[.,]7129/);
         await p.locator('#bSlider').press('Home');assert.match(await p.innerText('#gval'),/0[.,]0120/);
         await p.locator('#bSlider').press('End');assert.equal(await p.inputValue('#bSlider'),'1308');
       }
       if(id==='runs'){await p.click('#closer');assert.equal(await p.getAttribute('#closer','aria-pressed'),'true');await p.click('#overview')}
       if(id==='direction'){
          assert(await p.locator('#direction img').evaluate(el=>el.complete&&el.naturalWidth>0));
          await p.locator('#direction + details summary').click();
          assert(await p.locator('#direction + details .formula').isVisible());
       }
       if(id==='critique'){
          assert(await p.locator('#critique details').count()>=4);
          for(const item of await p.locator('#critique details').all()){
              await item.locator('summary').click();
              assert(await item.locator('p').first().isVisible());
              await item.locator('summary').click();
          }
       }
       if(id==='labtest'){
          const sky=p.locator('#labtest details').nth(1);
          await sky.locator('summary').click();
          assert.match(await sky.innerText(),/27m²/);
          await sky.locator('summary').click();
          assert.match(await p.innerText('#yB'),/-0[.,]0563/);await p.locator('#labRange').press('Home');
          assert.match(await p.innerText('#yA'),/1[.,]0000/);
       }
    }
    await p.evaluate(()=>location.hash='runs');await p.waitForTimeout(40);
    await p.locator('.langs a').filter({hasText:lang==='ru'?'EN':'RU'}).click();
    await p.waitForURL('**#runs');assert(p.url().endsWith((lang==='ru'?'index.html':'index.ru.html')+'#runs'));
 }
 console.log(errors);assert.deepEqual(errors,[]);
 }finally{await br.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
