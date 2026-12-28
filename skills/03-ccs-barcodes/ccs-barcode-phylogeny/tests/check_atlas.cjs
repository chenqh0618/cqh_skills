/* Run against a delivery extracted into a clean folder. Needs playwright-core. */
'use strict'
const fs=require('node:fs'), path=require('node:path'),assert=require('node:assert/strict')
const {pathToFileURL}=require('node:url')
const {chromium}=require('playwright-core')

async function verify(browser,dir){
  const page=await browser.newPage({viewport:{width:1440,height:940},acceptDownloads:true})
  page.setDefaultTimeout(8000)
  const errors=[]
  page.on('pageerror',e=>errors.push(e.message))
  page.on('requestfailed',r=>errors.push(r.url()))
  await page.route(/^https?:/,route=>{errors.push(route.request().url());return route.abort()})
  const file=p=>pathToFileURL(path.resolve(dir,p)).href
  await page.goto(file('results.html'))
  const {groups,methods}=await page.evaluate(()=>window.runIndex)
  assert.equal(await page.locator('#groups tr').count(),groups.length)
  const links=await page.locator('a[href]').evaluateAll(nodes=>nodes.map(a=>a.getAttribute('href')))
  for(const link of links)assert(fs.existsSync(path.join(dir,link.split(/[?#]/)[0])),link)
  await page.selectOption('#sample',groups[0].sample)
  assert.equal(await page.locator('#groups tr').count(),groups.filter(g=>g.sample===groups[0].sample).length)
  await page.click('#reset')
  await page.goto(file('method.html'))
  await page.goto(file('atlas.html'))
  const download=async selector=>{
    const [item]=await Promise.all([page.waitForEvent('download'),page.click(selector)])
    const content=fs.readFileSync(await item.path(),'utf8')
    await item.delete()
    await page.waitForTimeout(130) // space out automatic downloads in Chromium
    return content
  }
  let views=0,downloads=0
  for(const g of groups.slice(0,12)){
    await page.goto(file('atlas.html')+'?id='+g.id)
    assert.equal(await page.inputValue('#sample'),g.sample)
    if(g.state==='skipped'){
      assert(await page.isHidden('#ready'))
      assert((await page.textContent('#notice')).includes('未建树'))
      continue
    }
    await page.waitForSelector('#viewport svg')
    assert.equal(await page.locator('#method option').count(),methods.length)
    for(const m of methods){
      await page.selectOption('#method',m)
      for(const mode of ['classic','circular',...(m==='consensus50'?['topology']:[])]){
        await page.selectOption('#view',mode)
        for(const fold of ['off','standard','strict','custom']){
          await page.selectOption('#fold',fold)
          if(fold==='custom'){
            await page.fill('#uf','91.45')
            await page.locator('#uf').blur()
          }
          const scene=await page.evaluate(()=>{
            const all=s=>Array.from(document.querySelectorAll(s))
            const tips=all('svg .tip')
            const P=all('svg .badge rect').map(e=>e.getBoundingClientRect())
            return {
              count:tips.length,
              cells:tips.reduce((a,n)=>a+Number(n.dataset.cells),0),
              segments:tips.every(el=>Array.from(el.querySelectorAll('.segment')).reduce((v,a)=>v+Number(a.dataset.count),0)===Number(el.dataset.cells)),
              conflicts:P.some((a,i)=>P.slice(i+1).some(b=>a.left<b.right&&b.left<a.right&&a.top<b.bottom&&b.top<a.bottom)),
              valid:!document.querySelector('#notice').classList.contains('attention')||document.querySelector('#notice').innerText.includes('未收敛'),
              badges:P.length
            }
          })
          assert.equal(scene.count,g.haplotypes)
          assert.equal(scene.cells,g.cells)
          assert(scene.segments&&scene.valid&&!scene.conflicts,JSON.stringify(scene))
          views++
        }
        const newick=await download('#nwk')
        assert(newick.startsWith('(REF')&&newick.endsWith(';\n'))
        assert.equal(newick.includes(':'),mode!=='topology')
        assert.equal(newick.match(/H\d+/g).length,g.haplotypes)
        const svg=await download('#svg')
        assert(svg.includes('<svg ')&&svg.includes('class="head"')&&svg.includes('class="segment"'))
        const table=await download('#tsv')
        assert(table.startsWith('group\tmethod')&&table.includes('INGROUP'))
        downloads+=3
        await page.selectOption('#fold','off')
      }
    }
    const mixed=await page.evaluate(()=>[...document.querySelectorAll('.tip')].find(n=>n.querySelectorAll('.segment').length>1)?.id)
    if(g.mixed_tips)assert(mixed)
    await page.fill('#search',mixed||'H00001')
    await page.press('#search','Enter')
    const members=await download('#memberList')
    if(mixed)assert(new Set(members.trim().split('\n').slice(1).map(s=>s.split('\t')[2])).size>1)
    if(g.shared){
      await page.locator('.badge').first().dispatchEvent('click')
      if(await page.locator('#partner').count())await page.click('#partner')
    }
  }
  await page.close()
  assert.deepEqual(errors,[])
  console.log(path.basename(dir),views,'views and',downloads,'tree downloads verified')
}
;(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROME,headless:true})
  try{for(const dir of process.argv.slice(2))await verify(browser,dir)}
  finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
