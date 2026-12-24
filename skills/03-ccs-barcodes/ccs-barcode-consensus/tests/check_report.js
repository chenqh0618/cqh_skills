// Self-contained local report check over the Chrome DevTools pipe. Requires Node and Chromium.
const {spawn} = require('node:child_process');
const fs = require('node:fs');
const path = require('node:path');
const {pathToFileURL} = require('node:url');
const assert = require('node:assert/strict');
const directory = path.resolve(process.argv[2] || 'reports');


const temp = fs.mkdtempSync(path.join(require("node:os").tmpdir(), "ccs-report-"));
const binary = process.env.CHROME || 'chromium';
const browser = spawn(binary,['--headless',...(process.env.CCS_LOCAL_PREVIEW ? ['--no-sandbox','--host-resolver-rules=MAP * ~NOTFOUND'] : []),'--disable-gpu','--disable-background-networking','--no-first-run',
    '--user-data-dir='+temp,'--remote-debugging-pipe','about:blank'], {stdio:['ignore','ignore','pipe','pipe','pipe']});
let stderr='', data='', seq=0, session;
const pending=new Map(), errors=[];
browser.stderr.on('data',b=>stderr+=b);
for(const i of [3,4])browser.stdio[i].on('error',e=>{stderr+=e.message;});
browser.stdio[4].setEncoding('utf8');
browser.stdio[4].on('data',s=>{
    data+=s;
    while(data.includes('\0')) {
        const index=data.indexOf('\0'), msg=JSON.parse(data.slice(0,index));
        data=data.slice(index+1);
        if (msg.method==='Runtime.exceptionThrown') errors.push(msg.params.exceptionDetails);
        const target=pending.get(msg.id);
        if(target) {
            pending.delete(msg.id);
            if(msg.error)target.reject(new Error(JSON.stringify(msg.error)));
            else target.resolve(msg.result);
        }
    }
});
browser.on('exit',()=>{
    for(const task of pending.values()) task.reject(new Error('Chromium stopped '+stderr));
    if(fs.existsSync(temp)) fs.rmSync(temp,{recursive:true});
});
const ask=(method,params={},sessionId=session)=>new Promise((resolve,reject)=>{
    const id=++seq;
    pending.set(id,{resolve,reject});
    browser.stdio[3].write(JSON.stringify({id,sessionId,method,params})+'\0');
});
async function evaluate(expression){
    const {result,exceptionDetails}=await ask('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});
    if(exceptionDetails)throw new Error(JSON.stringify(exceptionDetails));
    return result.value;
}
async function run(){
    const {targetId}=await ask('Target.createTarget',{url:'about:blank'});
    session=(await ask('Target.attachToTarget',{targetId,flatten:true})).sessionId;
    await ask('Page.enable');
    await ask("Runtime.enable");
    const url=pathToFileURL(path.join(directory,"report.html")).href;
    for(const width of [1280,390]){
        await ask("Emulation.setDeviceMetricsOverride",{width,height:width===390?850:930,
            deviceScaleFactor:1,mobile:width===390});
        const nav=await ask("Page.navigate",{url});
        assert(!nav.errorText,nav.errorText);
        for(let i=0;i<150;++i){
            if(await evaluate("location.href==="+JSON.stringify(url)+"&&document.readyState==='complete'&&!!document.querySelector('#summary b')"))break;
            await new Promise(ok=>setTimeout(ok,40));
        }
        await evaluate("document.fonts.ready.then(()=>true)");
        assert.deepEqual(errors,[]);
        assert.equal(await evaluate("pct(1,191781)"),"0.00052%");
        assert.equal(await evaluate("pct(0,0)"),"NA");
        for(const panel of await evaluate("Array.from(document.querySelectorAll('nav button:not([hidden])'),x=>x.dataset.panel)")){
            const view=await evaluate("(()=>{document.querySelector('[data-panel="+panel+"]').click();return {width:document.documentElement.scrollWidth,tables:document.querySelectorAll('section:not([hidden]) table').length}})()");
            assert(view.width<=width,JSON.stringify({width,panel,view}));
            if(process.env.CCS_PREVIEW_DIR){
                const shot=await ask("Page.captureScreenshot",{format:"png"});
                fs.writeFileSync(path.join(process.env.CCS_PREVIEW_DIR,width+"-"+panel+".png"),Buffer.from(shot.data,"base64"));
                if(panel==="variants"){
                    await evaluate("document.querySelector('.siteControls').scrollIntoView()");
                    const image=await ask("Page.captureScreenshot",{format:"png"});
                    fs.writeFileSync(path.join(process.env.CCS_PREVIEW_DIR,width+"-sites.png"),Buffer.from(image.data,"base64"));
                    await evaluate("window.scrollTo(0,0)");
                }
            }
        }
        const result=await evaluate("("+function(){
            const select=(name,value)=>{
                const box=document.getElementById(name);
                box.value=value;
                box.dispatchEvent(new Event("change",{bubbles:true}));
            };
            const get=id=>document.getElementById(id);
            let calls=0;
            for(const target of Array.from(get("target").options,o=>o.value)){
                select("target",target);
                for(const meth of Array.from(get("method").options,o=>o.value)){
                    select("method",meth);
                    select("sample",get("sample").options[1].value);
                    for(const g of ["A","Fail",""]){
                        select("grade",g);
                        if(get("sbs").querySelectorAll("button").length!==96)throw Error("Missing SBS96");
                        get("sbs").querySelector("button").click();
                        if(!get("sbsdetail").textContent.includes("机会"))throw Error("Missing opportunities");
                        if(get("curves").children.length!==(meth==="cluster_based"?4:3))throw Error("Missing hotspot layers");
                        if(get("clusterbox").hidden!==(meth!=="cluster_based"))throw Error("Unexpected cluster panel");
                        if(get("eventbox").hidden!==(meth!=="previous"))throw Error("Unexpected event panel");
                        if(meth==="previous"){
                            if(!get("links").textContent.includes("cell_variant_votes.tsv.gz")||
                               !get("rules").textContent.includes("previous")||
                               !get("support").textContent.includes("REF"))throw Error("Missing event details");
                        }
                        select("cohort","pass");
                        select("position","1");
                        if(!get("siteReadout").textContent.includes(" 1 位"))throw Error("Position selector");
                        const hot=get("hot").querySelector("[data-pos]");
                        if(hot){
                            hot.click();
                            if(get("position").value!==hot.dataset.pos)throw Error("Hotspot drill down");
                        }
                        if(!get("links").textContent.includes("cell_consensus.fasta.gz"))throw Error("Downloads");
                        if(document.body.textContent.includes("[object Object]"))throw Error("Invalid values");
                        if(document.documentElement.scrollWidth>innerWidth)throw Error("Viewport overflow");
                        calls++;
                    }
                    select("sample","");
                }
            }
            const pairs=Array.from(get("pair").options,o=>o.value);
            const n=get("method").options.length;
            if(pairs.length!==n*(n-1)/2)throw Error("Incorrect pair selector");
            for(const choice of pairs){
                select("pair",choice);
                const [a,b]=choice.split(",");
                if(!get("transitionNote").textContent.includes(a)||!get("transitionNote").textContent.includes(b))
                    throw Error("Incorrect comparison axes");
                const expected=data.comparisons.filter(r=>r.target===get("target").value&&r.method_a===a&&r.method_b===b);
                if(get("comparecards").querySelector("b").textContent!==fmt(sum(expected,r=>r.both)))
                    throw Error("Overlapping pair totals");
            }
            return {calls,pairs:pairs.length,links:document.links.length};
        }.toString()+")()");
        assert(result.calls>0 && result.links>0);
        console.log(JSON.stringify({width,...result}));
    }
    assert.deepEqual(errors,[]);
}
const timer=setTimeout(()=>{console.error(stderr);browser.kill();process.exitCode=1},60000);
run().catch(e=>{console.error(e,stderr);process.exitCode=1}).finally(()=>{
    clearTimeout(timer);
    if(browser.exitCode===null)browser.kill('SIGTERM');
});
