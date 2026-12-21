/* Check both the source manuscript and the local, self-contained reading copy. */
const path = require('node:path');
const fs = require('node:fs');
const assert = require('node:assert/strict');
const {pathToFileURL, fileURLToPath} = require('node:url');
const {chromium} = require('playwright');
const root = path.resolve(__dirname, '../..');
const folder = path.join(root, 'fig', '排版检查');
const article = process.argv.includes('--article');
const name = '有限势垒磁镜中的快离子损失与镜比收益_中文'+(article?'主稿':'底稿');
const base = path.join(root, 'report', name);
const markdown = fs.readFileSync(base+'.md','utf8');
fs.mkdirSync(folder, {recursive:true});
const shot = label => path.join(folder, (article?'article-':'draft-')+label+'.png');
const counts = (pattern) => (markdown.match(pattern)||[]).length;

function checkLinks(links) {
    for (const address of links) {
        const url = new URL(address, pathToFileURL(base+'.html'));
        if (url.protocol==='file:') assert.ok(fs.existsSync(fileURLToPath(url)),address);
    }
}
checkLinks(Array.from(markdown.matchAll(/\]\(([^)]+\.(?:png|py|md|html|csv))\)/g),m=>m[1]));
const markers = counts(/^\$\$$/gm);
assert.equal(markers%2,0);
const formulas = (counts(/\$/g) - markers)/2;
(async () => {
    const browser = await chromium.launch({
        executablePath:process.env.CHROME_PATH || undefined,
        headless:true
    });
    try {
        const page = await browser.newPage({offline:true});
        const errors = [];
        page.on('pageerror',e=>errors.push(e.message));
        page.on('console',m=>{if (m.type()==='error') errors.push(m.text())});
        await page.goto(pathToFileURL(base+'.html').href);
        await page.evaluate(()=>document.fonts.ready);
        const summary = await page.evaluate(()=>{
            const plain = document.body.cloneNode(true);
            plain.querySelectorAll('math,pre,code').forEach(e=>e.remove());
            const links = Array.from(document.links);
            return {formula: document.querySelectorAll('math').length,
                display:document.querySelectorAll('math[display="block"]').length,
                figure:document.images.length, tables:document.querySelectorAll('table').length,
                badImages:Array.from(document.images).filter(im=>!im.complete||!im.naturalWidth||!im.src.startsWith('data:image/png;')).length,
                mathErrors:document.querySelectorAll('merror').length, stray:(plain.textContent.match(/\$/g)||[]).length,
                anchors:links.filter(l=>l.hash && l.getAttribute('href').startsWith('#') && !document.getElementById(decodeURIComponent(l.hash.slice(1)))).length,
                links:links.map(l=>l.href)};
        });
        checkLinks(summary.links);
        delete summary.links;
        console.log('Manuscript',summary);
        assert.deepEqual(summary,{formula:formulas,display:markers/2,figure:article?3:16,tables:article?2:20,
            badImages:0,mathErrors:0,stray:0,anchors:0});
        for (const width of [1060,800,390,330]) {
            await page.setViewportSize({width,height:910});
            const size = await page.evaluate(()=>({
                width:document.documentElement.scrollWidth,
                inlineOverflow:[...document.querySelectorAll('p')].filter(p=>p.scrollWidth>p.clientWidth+2&&!p.querySelector('math[display="block"]')).map(p=>p.textContent.slice(0,70)),
                rows:[...document.querySelectorAll('table')].filter(t=>t.getBoundingClientRect().right>window.innerWidth).length
            }));
            console.log(width, size);
            if (size.width>width+1) errors.push([width,size]);
            if (width===1060) {
                await page.screenshot({path:shot('title')});
                for(const n of article?['2.2','3.2','4.2','5.2']:['6.7','6.8','6.9','6.10','6.11','6.12','6.13','6.14','6.15','6.16']){
                    const heading=page.locator('h3').filter({hasText:n+'　'});
                    await heading.evaluate(e=>e.scrollIntoView());
                    await page.screenshot({path:shot('section'+n)});
                }
                for (let i=0;i<summary.figure;i++) await page.locator('img').nth(i).screenshot({path:shot(i+1)});
                for (const index of article?[2,3,4,5,7]:[2,4,5,9,10,11,12,13,14,15,16,17,18,19,20,21]) {
                    await page.locator('h2').nth(index).evaluate(e=>e.scrollIntoView());
                    await page.screenshot({path:shot('section'+index)});
                }
            }
        }
        assert.deepEqual(errors,[]);
    } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
