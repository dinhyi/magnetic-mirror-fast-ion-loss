/* Offline rendering check for the P1 research notes. */
const path = require('node:path');
const fs = require('node:fs');
const assert = require('node:assert/strict');
const {pathToFileURL} = require('node:url');
const {chromium} = require('playwright');

const root = path.resolve(__dirname, '../..');
const folder = path.join(root, 'fig', '排版检查');
fs.mkdirSync(folder, {recursive:true});
const shot = name => path.join(folder, 'p1-' + name + '.png');
const pages = [
    ['磁镜四项验证与主要结论', 'inverse', 40],
    ['球面本征模与解析近似的误差分解', 'modes', 225],
    ['球面粒子模拟与独立验证', 'particles', 100],
    ['Volterra加速与精度', 'speed', 120],
    ['到端动能与镜比反求定理', 'proof', 340],
    ['磁镜研究的前作与贡献边界', 'prior', 9],
    ['Li论文的几何漂移与磁镜损失复核', 'li', 70]
];

(async () => {
    const browser = await chromium.launch({
        executablePath:process.env.CHROME_PATH || undefined,
        headless:true
    });
    try {
        const page = await browser.newPage({offline:true});
        const errors = [];
        page.on('pageerror', e => errors.push(e.message));
        page.on('console', m => { if (m.type()==='error') errors.push(m.text()); });
        for (const [title, key, required] of pages) {
            const url = pathToFileURL(path.join(root, 'report', title+'.html')).href;
            await page.goto(url);
            await page.evaluate(() => document.fonts.ready);
            assert.ok(await page.locator('math').count() >= required);
            assert.equal(await page.locator('merror').count(), 0);
            assert.equal(await page.locator('img').count(), ['prior','li'].includes(key) ? 0 : 1);
            const invalid = await page.evaluate(() => {
                const plain = document.body.cloneNode(true);
                plain.querySelectorAll('math,pre,code').forEach(el => el.remove());
                return [Array.from(document.images).filter(im=>!im.complete||!im.naturalWidth).length,
                        (plain.textContent.match(/\$/g)||[]).length];
            });
            assert.deepEqual(invalid,[0,0],title+' failed image or math parsing');
            for (const width of [1060, 800, 390, 330]) {
                await page.setViewportSize({width,height:925});
                const check = await page.evaluate(() => ({
                    width:document.documentElement.scrollWidth,
                    overflow:Array.from(document.querySelectorAll('p,li,table,h2,pre,math'))
                        .filter(t=>t.getBoundingClientRect().right>window.innerWidth+1 &&
                                !t.closest('p:has(>math[display="block"]),pre,table'))
                        .slice(0,4).map(t=>t.textContent.slice(0,70))
                }));
                if (check.width>width+1) errors.push([key,width,check]);
                if (width===1060 && !['proof','prior','li'].includes(key))
                    await page.locator('img').screenshot({path:shot(key)});
                if (width===1060 && key==='proof')
                    await page.screenshot({path:shot('theorem')});
                if (width===390 && key==='inverse')
                    await page.screenshot({path:shot('mobile')});
            }
            console.log(title, await page.locator('math').count(), 'formulas',
                        await page.locator('table').count(), 'tables');
        }
        assert.deepEqual(errors, []);
    } finally {
        await browser.close();
    }
})().catch(error=>{console.error(error);process.exitCode=1;});
