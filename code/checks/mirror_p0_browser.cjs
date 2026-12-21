const path=require('node:path'),fs=require('node:fs'),assert=require('node:assert/strict');
const {pathToFileURL}=require('node:url');
const {chromium} = require('playwright');
const root=path.resolve(__dirname,'../..');
require('node:fs').mkdirSync(path.join(root,'fig','排版检查'),{recursive:true});
const url=file=>pathToFileURL(path.join(root,'report',file+'.html')).href;
const shot=name=>path.join(root,'fig','排版检查','p0-'+name+'.png');
(async()=>{
 const browser=await chromium.launch({executablePath:process.env.CHROME_PATH || undefined,headless:true});
 try{
 const page=await browser.newPage({viewport:{width:1180,height:950},offline:true,acceptDownloads:true});
 const $=s=>page.locator(s),read=async s=>$(s).textContent();
 let errors=[];
 page.on('pageerror',e=>errors.push(e.message));page.on('console',msg=>{if(msg.type()==='error')errors.push(msg.text())});
 await page.goto(url('氘氚磁镜参数浏览器'));
 const resize=async width=>{
   await page.setViewportSize({width,height:950});await page.waitForTimeout(150);
   assert.equal(await page.evaluate(()=>document.body.scrollWidth),width);
 };
 await resize(1180);
 await page.screenshot({path:shot('viewer')});
 assert.match(await read('#means'),/828.7/);
 assert.match(await read('#gain'),/13.883/);
 await $('#high').click();assert.match(await read('#means'),/638.3/);
 await $('#options button:nth-child(2)').click();
 await $('#chart').screenshot({path:shot('energy')});
 await $('#bin').fill('127');assert.match(await read('#probe'),/35\.00 keV/);
 await $('#options button:nth-child(3)').click();assert.match(await read('#chart'),/时间谱/);
 await $('#options button:nth-child(4)').click();assert.match(await read('#chart'),/损失密度/);
 await $('#rise').click();assert.match(await read('#means'),/-91.54/);assert.match(await read('#warning'),/2.5033/);
 await $('#options button:nth-child(2)').click();
 await $('#chart').screenshot({path:shot('signed')});
 const promise=page.waitForEvent('download',{timeout:5000});await $('#export').click();const file=await promise;
 const csv=fs.readFileSync(await file.path(),'utf8').trim().split('\n').slice(1).map(r=>r.split(','));
 assert.equal(csv.length,512);
 const sum=m=>csv.filter(r=>r[2]===m).reduce((a,r)=>a+Number(r[8]),0);
 assert.ok(Math.abs(sum('sphere')-.02797143)<1e-7);
 assert.ok(Math.abs(sum('DE_monotone')-.05519098)<1e-7);
 await $('#ratio').selectOption('56');await $('#xa').selectOption('40');
 assert.ok(await $('#double').isDisabled());
 await $('#base').click();await $('#double').click();assert.match(await read('#gain'),/7.180/);
 for(const w of [880,390,330]){await resize(w);if(w===390)await page.screenshot({path:shot('mobile')})}
 await resize(1060);
 if(process.argv.includes('--report')){
   await page.goto(url('氘氚磁镜的逃逸谱与能量收支'));
   console.log('math',await $('math').count(),'figures',await $('img').count());
   assert.ok(await $('math').count()>40);
   assert.equal(await $('img').count(),6);
   assert.ok(await page.evaluate(()=>Array.from(document.images).every(im=>im.complete&&im.naturalWidth>1)));
   await page.screenshot({path:shot('report')});
   for(let i=0;i<6;i++)await $('img').nth(i).screenshot({path:shot('chart'+i)});
   for(const width of [920,760,390,330]){
     await resize(width);
     console.log(width,await page.evaluate(()=>[...document.querySelectorAll('p,table,math[display]')].filter(el=>el.scrollWidth>el.clientWidth+3).map(el=>el.tagName+':'+el.innerText.slice(0,24)).slice(0,12)))
   }
 }
 console.log('Offline file tests',file.suggestedFilename(),errors);assert.equal(errors.length,0);
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
