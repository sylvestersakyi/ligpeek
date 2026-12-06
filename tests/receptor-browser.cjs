// Exercise a running local viewer with TYK2 and two additional validation players supplied as --bundle arguments.
const { createRequire } = require("node:module");
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const path = require("node:path");
const os = require("node:os");
const { chromium } = createRequire(path.resolve(__dirname, "../viewer-build/package.json"))(process.env.PLAYWRIGHT_CORE_PATH || "playwright-core");
const { pathToFileURL } = require("node:url");

(async () => {
  const origin = process.argv[2];
  const tmp = await fs.mkdtemp(path.join(os.tmpdir(), "pocket-ui-"));
  const browser = await chromium.launch({
    executablePath: process.env.CHROME_PATH,
    args: ["--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--disable-dev-shm-usage"],
  });
  try {
    const page = await browser.newPage({ acceptDownloads: true, viewport: {width: 1440, height: 1000} });
    const errors = [];
    page.on("pageerror", e => { errors.push(e.message); console.error(e.message); });
    const toggle = family => page.locator('[data-family="'+family+'"]');
    async function style(value) {
      await page.locator("#receptorStyle").selectOption(value);
      await page.waitForFunction(s => document.querySelector("#pocket").dataset.receptorStyle === s, value);
    }
    for (const id of [0,1,2]) {
      await page.goto(origin+"/b/"+id+"/");
      await page.waitForFunction(() => document.querySelector("#pocket").dataset.sourceFrame === "0" || !document.querySelector("#pocketError").hidden || !document.querySelector("#error").hidden);
      assert.equal(await page.locator("#pocketError").innerText(),"");
      assert.equal(await page.locator("#error").innerText(),"");
      assert.equal(await page.locator("#datasetInfo").count(),0);
      const m = JSON.parse(await page.locator("#manifest").textContent());
      const first = page.locator("#activeList [data-id]").first();
      await first.click();
      const contact = await first.getAttribute("data-id");
      await page.waitForFunction(id => document.querySelector("#pocket").dataset.selectedContact === id,contact);
      const tag = page.locator("#receptorPick");
      const position = () => tag.evaluate(e => [e.style.left,e.style.top,e.textContent]);
      const initial = await position();
      for (const value of ["trace","cartoon","spacefill","ball-stick"]) {
        await style(value);
        assert.deepEqual(await position(),initial,"Camera and contact endpoint must stay in place");
      }
      const family = "hydrophobic";
      const c = m.contacts.find(c => c.family !== family && c.runs.some(([a,b]) => a>0 || b<m.frames.length-1));
      assert.ok(c);
      const atom = c.anchors[0];
      await page.locator("#atom").selectOption(String(atom));
      await toggle(family).click();
      await page.waitForFunction(({contacts,family})=>[...document.querySelectorAll("#edges [data-contact]")].every(e=>contacts[+e.dataset.contact].family!==family),{contacts:m.contacts,family});
      const changes = m.contacts.filter(c=>c.family!==family && (c.anchors.includes(atom)||c.hydrogen===atom))
        .flatMap(c=>c.runs.flatMap(([a,b])=>[a,b+1])).filter(i=>i>0 && i<m.frames.length);
      await page.locator("#change").click();
      const expected = String(m.frames[Math.min(...changes)][0]);
      await page.waitForFunction(f=>document.querySelector("#pocket").dataset.sourceFrame===f,expected);
      for (const other of ["hydrogen-bond","pi-stacking","salt-bridge"]) await toggle(other).click();
      await page.waitForFunction(()=>document.querySelector("#edges").childElementCount===0 && document.querySelector("#activeList").innerText.includes("All interaction types hidden"));
      assert.equal(await page.locator("#change").isDisabled(),true);
      for (const other of ["hydrogen-bond","pi-stacking","salt-bridge"]) await toggle(other).click();
      await page.locator("#slider").evaluate(e=>{e.value=0;e.dispatchEvent(new Event("input"));});
      await page.locator("#speed").selectOption("2");
      await page.locator("#play").click();
      await style("cartoon");
      assert.equal(await page.locator("#play").getAttribute("aria-label"),"Pause");
      await toggle(family).click();
      await page.waitForFunction(()=>Number(document.querySelector("#pocket").dataset.sourceFrame)>0);
      await page.locator("#play").click();
      await toggle(family).click();
      if (id !== 0) continue;
      await page.locator("#windowLabel").click();
      await page.locator("#first").fill("61"); await page.locator("#last").fill("70");
      await page.locator("#windowForm button").first().click();
      const pending = page.waitForEvent("download");
      await page.locator("#exportInterval").click();
      const report=path.join(tmp,"cartoon.html");
      await (await pending).saveAs(report);
      await page.context().setOffline(true);
      await page.goto(pathToFileURL(report).href);
      await page.waitForFunction(()=>document.querySelector("#pocket").dataset.receptorStyle==="cartoon");
      assert.equal(await toggle(family).getAttribute("aria-pressed"),"false");
      await style("spacefill"); await toggle(family).click();
      for(let i=62;i<=65;i++) await page.locator("#next").click();
      await page.waitForFunction(()=>document.querySelector("#pocket").dataset.sourceFrame==="65");
      await page.context().setOffline(false);
    }
    assert.deepEqual(errors,[]);
    console.log("Passed receptor styles, selected contact projections, filtered navigation, playback and offline round trip.");
  } finally {
    await browser.close();
    await fs.rm(tmp,{recursive:true,force:true});
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
