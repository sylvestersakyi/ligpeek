// Run against the static site in a fresh, signed-out browser context.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const os = require("node:os");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { createRequire } = require("node:module");
const { chromium } = createRequire(path.resolve(__dirname, "../viewer-build/package.json"))(
  process.env.PLAYWRIGHT_CORE_PATH || "playwright-core"
);
(async () => {
  const origin = process.argv[2];
  const dir = await fs.mkdtemp(path.join(os.tmpdir(), "ligpeek-release-"));
  const browser = await chromium.launch({executablePath:process.env.CHROME_PATH,
    args:["--use-angle=swiftshader","--enable-unsafe-swiftshader"]});
  try {
    const context = await browser.newContext({acceptDownloads:true});
    const page = await context.newPage();
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    const frame = n=>page.waitForFunction(i=>document.body.dataset.frame===String(i) &&
      document.querySelector("#pocket").dataset.sourceFrame===String(i),n);
    await page.goto(origin);
    await frame(0);
    const m = JSON.parse(await page.locator("#manifest").textContent());
    assert.equal(m.frames.length,5000); assert.deepEqual(m.frames.at(-1),[4999,10000]);
    assert.match(await page.title(),/LigPeek/);
    async function credits(){
      await page.locator("#methodsBtn").click();
      const dialog=page.locator("#methods");
      assert.match(await dialog.textContent(),/Ross et al/);
      assert.ok((await dialog.innerText()).includes("v0.5.0b1"));
      for (const [group, references] of [
        ["Scientific software and methods", ["10.1186/s13321-021-00548-6", "10.1002/jcc.21787", "10.25080/majora-629e541a-00e", "10.1002/bip.360221211"]],
        ["TYK2 simulation references", ["10.1038/s42004-023-01019-9", "10.1021/acs.jctc.3c00039"]]
      ]) {
        await dialog.getByText(group, {exact: true}).click();
        for (const doi of references) assert.ok((await dialog.innerText()).includes(doi), doi);
      }
      for (const text of ["2024 Open Free Energy","2023 Gregory A. Ross","Permission is hereby granted","Crotone"])
        assert.ok((await dialog.textContent()).includes(text),text);
      await page.locator("#closeMethods").click();
    }
    await credits();
    await page.locator("#atom").selectOption("17");
    await page.locator("#change").click(); await frame(1);
    const id=m.contacts.findIndex(c=>c.anchors.includes(17) && c.rule==="HBDonor" && m.residues[c.residue].number==="981" && c.receptorNames==="O");
    assert.ok(id>=0); await page.locator('#activeList [data-id="'+id+'"]').click();
    await page.waitForFunction(id=>document.querySelector("#pocket").dataset.selectedContact===String(id),id);
    assert.equal(await page.locator("#clock").innerText(),"4 ps");
    console.log("Verified atom 17 → Val981 backbone O at 4 ps in both views.");
    await page.locator('#legend [data-family="hydrophobic"]').click();
    await page.locator("#receptorStyle").selectOption("cartoon");
    await page.locator("#windowLabel").click();
    await page.locator("#first").fill("61"); await page.locator("#last").fill("70");
    await page.locator("#windowForm button").first().click(); await frame(61);
    const pending=page.waitForEvent("download");
    await page.locator("#downloadRange").click();
    const output=path.join(dir,"interval.html");await (await pending).saveAs(output);
    const source = async n=>{
      const response=await context.request.get(new URL("chunks/"+n+".js",origin).href);
      assert.ok(response.ok());const s=await response.text();
      return JSON.parse(s.slice(s.indexOf(",")+1,s.lastIndexOf(");")));
    };
    const originals=await Promise.all([source(0),source(1)]);
    await context.setOffline(true); await page.goto(pathToFileURL(output).href); await frame(61);
    const sub=JSON.parse(await page.locator("#manifest").textContent());
    const block=JSON.parse(await page.locator("#chunk-0").textContent());
    assert.deepEqual(sub.frames,m.frames.slice(61,71));
    const xyz=Buffer.from(block.xyz,"base64"), stride=12*m.sites.length;
    for(let i=61;i<=70;i++){
      const original=originals[Math.floor(i/m.chunkSize)],j=i%m.chunkSize,k=i-61;
      assert.deepEqual(xyz.subarray(k*stride,(k+1)*stride),
        Buffer.from(original.xyz,"base64").subarray(j*stride,(j+1)*stride));
      assert.deepEqual(block.rows[k].map(([id,...r])=>[sub.contacts[id].id,...r]),
        original.rows[j].map(([id,...r])=>[m.contacts[id].id,...r]));
      assert.equal(block.secondary[k],original.secondary[j]);
    }
    assert.equal(await page.locator("#receptorStyle").inputValue(),"cartoon");
    assert.equal(await page.locator('#legend [data-family="hydrophobic"]').getAttribute("aria-pressed"),"false");
    await credits();await page.locator("#next").click();await frame(62);
    assert.deepEqual(errors,[]);console.log("Verified ten offline frames across two source chunks, contact geometry, DSSP, filters, licenses and offline playback.");
  } finally { await browser.close(); await fs.rm(dir,{recursive:true,force:true}); }
})().catch(e=>{console.error(e);process.exitCode=1;});
