// Emulate a Pages project under a subpath. All responses come from the local tree.
const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const base='https://pages.invalid/tau-branch/';
const root=process.cwd();
const modelPath=require('./model-path.cjs');
(async()=>{
  const br=await chromium.launch({executablePath:process.env.BRANCH_BROWSER||undefined,headless:true,chromiumSandbox:true,args:['--disable-background-networking','--disable-component-update']});
  try{
    const page=await br.newPage({reducedMotion:'reduce',serviceWorkers:'block',offline:true,viewport:{width:1280,height:850}});
    const errors=[], hits=new Set();
    page.on('pageerror',e=>errors.push(e.message));
    page.on('requestfailed',r=>errors.push(r.url()));
    page.setDefaultTimeout(4500);
    await page.route('**/*',async route=>{
      const url=route.request().url();
      const name=decodeURIComponent(url.slice(base.length).split(/[?#]/)[0])||'index.html';
      if(name==='bit.html')return route.fulfill({status:404,path:path.resolve(root,'404.html')});
      const file=path.resolve(root,name);
      if(!url.startsWith(base)||!file.startsWith(root+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){
        errors.push(name);return route.abort();
      }
      hits.add(name);
      return route.fulfill({path:file});
    });
    await page.goto(base);
    assert.equal(await page.getAttribute('html','lang'),'en');
    await page.click('.theme-toggle');
    await page.click('.begin a[href="r2.html"]');
    await page.click('.langs a[lang=ru]');
    assert.equal(page.url(),base+'r2.ru.html');
    assert.equal(await page.getAttribute('html','data-theme'),'light');
    await page.click('#menu a[href$="#numbers"]');
    await page.waitForURL(base+'index.ru.html#numbers');
    await page.click('.langs a[lang=en]');
    await page.waitForURL(base+'index.html#numbers');
    assert.equal(await page.getAttribute('html','data-theme'),'light');
    const ids=JSON.parse(fs.readFileSync('data/guide.json','utf8')).flatMap(g=>g[2].map(e=>e[0]));
    for(const suffix of ['.html','.ru.html']){
      for(const id of ids){
        await page.goto(base+modelPath(id+suffix),{timeout:20000});
        if(!['threshold','conformal-phases/index'].includes(id)){
          const targets=await page.locator('#model-picker .picker-groups a').evaluateAll(links=>links.map(link=>link.href));
          assert.deepEqual(targets,ids.map(k=>base+modelPath(k+suffix)),id);
        }
        if(id!=='conformal-phases/index'){
          assert.equal(await page.getAttribute('html','data-theme'),'light',id);
          assert.equal(await page.locator('.theme-toggle').count(),1,id);
        }
        assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),id);
      }
    }
    for(const old of ['bit.html','affine.ru.html']){
      await page.goto(base+old+'?test=1#lab',{waitUntil:'commit'});
      await page.waitForURL(base+modelPath(old)+'?test=1#lab');
      await page.waitForSelector('h1');
    }
    assert.deepEqual(errors,[]);
    console.log('Project subpath, root, language, light theme and 224 model URLs checked.',hits.size,'local resources.');
  }finally{await br.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
