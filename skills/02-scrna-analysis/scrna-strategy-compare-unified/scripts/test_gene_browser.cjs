// Browser acceptance on a generated report with two distinct embeddings and two strategies.
// node test_gene_browser.cjs compare.html expressedGeneA expressedGeneB allZeroGene
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const path = require('node:path');
const {pathToFileURL} = require('node:url');
const {createHash} = require('node:crypto');
const {chromium} = require('playwright-core');
const [file, geneA, geneB, zero] = process.argv.slice(2);
if (!geneB) throw Error('Expected HTML path and two test genes, optional all-zero gene');
const root = path.dirname(path.resolve(file));

async function verify(browser, url, isHTTP) {
  const page = await browser.newPage({viewport:{width:1500,height:1000}});
  page.setDefaultTimeout(12000);
  const errors = [];
  const external = [], dataRequests = [];
  page.on('pageerror', err => errors.push(String(err)));
  page.on('request', req => {
    if (/^https?:/.test(req.url()) && (!isHTTP || new URL(req.url()).origin !== new URL(url).origin)) external.push(req.url());
    if (req.url().endsWith('.js')) dataRequests.push(req.url());
  });

  const input = side => page.locator('#'+side+'-gene-search');
  const canvas = side => page.locator('#'+side+'-canvas');
  async function query(side, gene) {
    await input(side).fill(gene);
    await input(side).press('Enter');
  }
  async function plotted(side, gene, embedding) {
    await page.waitForFunction(([side,gene,embedding]) => {
      const el = document.getElementById(side+'-canvas');
      return !el.hidden && el.getAttribute('aria-label').includes('放大 '+gene+' · '+embedding+' · ');
    },[side,gene,embedding]);
  }
  async function imageHash(side) {
    const uri = await canvas(side).evaluate(c => c.toDataURL());
    return createHash('sha256').update(uri).digest('hex');
  }
  async function staticImage(side) {
    await page.waitForFunction(side => {
      const el=document.getElementById(side+'-image');
      return !el.hidden && el.complete && el.naturalWidth>0;
    },side);
  }
  try {
    await page.goto(url);
    await Promise.all([staticImage('left'),staticImage('right')]);
    assert.equal(dataRequests.length,0,'no expression blocks on page open');
    const info = await page.evaluate(() => {
      const d=JSON.parse(document.getElementById('viewer-data').textContent);
      return {axes:d.axes, records:d.records.map(r=>({id:r.id,params:r.params,views:r.views})), coords:d.gene_expression.coordinates,
              f1:d.f1_targets, knn:d.knn_targets};
    });
    const initial=info.records[0], [emb1,emb2]=Object.keys(info.coords[initial.id]);
    assert(emb2,'test needs two embeddings');
    const second=info.records.find(r=>info.coords[r.id]?.[emb2] && info.coords[r.id][emb2]!==info.coords[initial.id][emb2]);
    assert(second,'test needs a second coordinate set');
    const pagePicker=page.locator('#right-page');
    const genePages=initial.views[emb1].gene;
    const unavailable=genePages.findIndex(p=>p.reason);
    if(unavailable!==-1){
      await pagePicker.selectOption(String(unavailable));
      assert(await page.locator('#right-image').isHidden(),'missing signal must clear old image');
      assert.equal(await page.locator('#right-error').innerText(),genePages[unavailable].reason);
    }
    const imagePage=genePages.findIndex((p,i)=>i>0 && p.path && second.views[emb2].gene[i]?.path);
    await pagePicker.selectOption(String(Math.max(0,imagePage)));
    await staticImage('right');
    const presetPage=await pagePicker.inputValue();
    await query('right',geneB.toLowerCase());
    await plotted('right',geneB,emb1);
    assert.equal(new Set(dataRequests).size,2,'one coordinate and one expression block');
    const firstHash=await imageHash('right');
    await staticImage('left');
    await page.selectOption('#left-mode','gene');
    await query('left',geneA);
    await plotted('left',geneA,emb1);
    assert.notEqual(await imageHash('left'),firstHash);
    assert.equal(await imageHash('right'),firstHash,'other pane changed');
    await query('left',geneB);
    await plotted('left',geneB,emb1);
    assert.equal(await imageHash('left'),firstHash,'same gene must draw the same scale and cells');
    await query('left',geneA);
    await plotted('left',geneA,emb1);
    await page.selectOption('#embedding',emb2);
    await Promise.all([plotted('left',geneA,emb2),plotted('right',geneB,emb2)]);
    const emb2Hash=await imageHash('right');
    assert.notEqual(emb2Hash,firstHash);
    for(const [i,axis] of info.axes.entries()) await page.selectOption('#axis-'+i,second.params[axis.key]);
    await Promise.all([plotted('left',geneA,emb2),plotted('right',geneB,emb2)]);
    assert.notEqual(await imageHash('right'),emb2Hash,'branch changed but embedding did not');
    await canvas('right').click();
    await page.waitForFunction(()=>document.getElementById('zoom').open && document.getElementById('zoom-image').naturalWidth>0);
    await page.click('#zoom-close');
    await query('right','__absent_gene__');
    assert.match(await page.locator('#right-error').textContent(),/未找到该基因/);
    assert(await canvas('right').isHidden());
    if (zero) {
      await query('right',zero);
      await plotted('right',zero,emb2);
      assert.match(await page.locator('#right-caption').textContent(),/当前细胞集未检出/);
    }
    await input('right').fill('');
    await staticImage('right');
    assert.equal(await pagePicker.inputValue(),presetPage);
    await plotted('left',geneA,emb2);
    for(const [metric,targets] of [['f1',info.f1],['knn',info.knn]]) {
      const target=(targets || []).find(t=>t.branch && ['gene','module'].includes(t.signal_type));
      if (!target) continue;
      await page.selectOption('#rank-metric',metric);
      const search=page.locator('#'+target.signal_type+'-search');
      await search.fill(target.label);
      await search.press('Enter');
      await Promise.all([staticImage('left'),staticImage('right')]);
      assert.equal(await page.locator('#left-mode').inputValue(),'cluster');
      assert.equal(await page.locator('#right-mode').inputValue(),target.signal_type);
    }
    // Intercept one data-only script to test both a late result and a readable load failure.
    if (isHTTP) {
      await page.reload();
      const [a,b] = await page.evaluate(([a,b])=>{
        const d=JSON.parse(document.getElementById('viewer-data').textContent).gene_expression;
        return [a,b].map(symbol=>{
          let row = d.genes.indexOf(symbol);
          for (const c of d.chunks) {
            if (row<c.offsets.length-1) return new URL(c.url,location.href).href;
            row-=c.offsets.length-1;
          }
        });
      },[geneA,geneB]);
      let release, seen;
      const intercepted=new Promise(resolve=>{seen=resolve;});
      const gate=new Promise(resolve=>{release=resolve;});
      let handled;
      const resumed=new Promise(resolve=>{handled=resolve;});
      await page.route(a,async route=>{seen();await gate;await route.continue();handled();});
      await query('right',geneA);
      await intercepted;
      // Genes in the same expression block also share its pending load.
      await query('right',geneB);
      if(a!==b) await plotted('right',geneB,emb1);
      release();
      await resumed;
      await page.waitForLoadState('networkidle');
      await plotted('right',geneB,emb1);
      await page.unroute(a);
      await page.reload();
      await page.route(a,route=>route.abort());
      await query('right',geneA);
      await page.locator('#right-error').waitFor({state:'visible'});
      assert.match(await page.locator('#right-error').textContent(),/无法加载本地数据块/);
      assert(await canvas('right').isHidden());
      await page.unroute(a);
      await query('right',geneA);
      await plotted('right',geneA,emb1);
    }
    await page.click('#reset');
    await page.selectOption('#compare-mode','strategies');
    await page.selectOption('#left-branch',initial.id);
    await page.selectOption('#right-branch',second.id);
    await page.selectOption('#left-mode','gene');
    await query('left',geneA);
    await Promise.all([plotted('left',geneA,emb1),plotted('right',geneA,emb1)]);
    assert.notEqual(await imageHash('left'),await imageHash('right'),'independent branch coordinates');
    const frozen = await imageHash('left');
    await page.uncheck('#sync-signals');
    await query('right',geneB);
    await plotted('right',geneB,emb1);
    assert.equal(await imageHash('left'),frozen);
    await page.check('#sync-signals');
    await plotted('right',geneA,emb1);
    if(await page.locator('#pair-picker').isVisible()) {
      await page.selectOption('#pair-picker',{index:1});
      await Promise.all([staticImage('left'),staticImage('right')]);
      assert.match(await page.locator('#pair-note').textContent(),/ARI .*NMI/);
      const adjacent=await page.evaluate(()=>JSON.parse(document.getElementById('viewer-data').textContent)
        .evaluation.pairs.find(p=>p.left_branch===p.right_branch&&p.left_resolution!==p.right_resolution));
      if(adjacent){
        await page.selectOption('#pair-picker',adjacent.pair);
        await Promise.all([staticImage('left'),staticImage('right')]);
        for(const side of ['left','right'])assert((await page.locator('#'+side+'-caption').textContent())
          .includes('r = '+adjacent[side+'_resolution']));
        assert.notEqual(await page.getAttribute('#left-image','src'),await page.getAttribute('#right-image','src'));
      }
    }
    await page.setViewportSize({width:390,height:840});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),'dual view overflows narrow display');
    await page.click('#reset');
    await page.selectOption('#right-mode','gene');
    await query('right',geneA);
    await canvas('right').waitFor({state:'visible'});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),'unexpected horizontal scrolling');
    assert.deepEqual(external,[]);
    assert.deepEqual(errors,[]);
    console.log((isHTTP?'HTTP':'file')+' verified '+[geneA,geneB,zero].filter(Boolean).join(', ')+' · '+initial.id+' to '+second.id);
  } finally { await page.close(); }
}

(async()=>{
  const server=http.createServer((req,res)=>{
    const pathname=decodeURIComponent(new URL(req.url,'http://localhost').pathname);
    const target=path.resolve(root,'.'+pathname);
    if(!target.startsWith(root+path.sep)||!fs.existsSync(target)||!fs.statSync(target).isFile()) {
      res.writeHead(404).end();return;
    }
    const types={'.html':'text/html; charset=UTF-8','.js':'application/javascript','.png':'image/png','.svg':'image/svg+xml'};
    res.setHeader('Content-Type',types[path.extname(target)]||'application/octet-stream');
    fs.createReadStream(target).on('error',()=>res.destroy()).pipe(res);
  });
  const browser=await chromium.launch({executablePath:process.env.CHROMIUM_PATH,headless:true});
  try {
    await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
    await verify(browser,pathToFileURL(path.resolve(file)).href,false);
    await verify(browser,'http://127.0.0.1:'+server.address().port+'/'+encodeURIComponent(path.basename(file)),true);
  } finally { server.close();await browser.close(); }
})().catch(err=>{console.error(err);process.exitCode=1;});
