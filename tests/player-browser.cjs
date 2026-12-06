/* Browser integration test. Arguments are exported full, short and fixture directories. */
const assert = require("node:assert/strict");
const fs = require("node:fs");
const http = require("node:http");
const path = require("node:path");
const { createRequire } = require("node:module");
const { chromium } = createRequire(path.resolve(__dirname, "../viewer-build/package.json"))(
  process.env.PLAYWRIGHT_CORE_PATH || "playwright-core",
);

async function main() {
  const [full, short, fixtures] = process.argv.slice(2);
  if (!full || !short || !fixtures)
    throw new Error("Provide the full player, 100-frame player and fixture directories.");
  const roots = {
    full,
    short,
    switch: path.join(fixtures, "switch", "player"),
    rings: path.join(fixtures, "rings", "player"),
  };
  const server = http.createServer((req, res) => {
    const [, key, ...parts] = new URL(req.url, "http://localhost").pathname.split("/");
    const root = roots[key];
    if (!root) {
      res.writeHead(404).end();
      return;
    }
    const file = path.resolve(root, parts.join("/") || "index.html");
    if (
      !file.startsWith(path.resolve(root) + path.sep) ||
      !fs.existsSync(file) ||
      !fs.statSync(file).isFile()
    ) {
      res.writeHead(404).end();
      return;
    }
    res.setHeader(
      "Content-Type",
      { ".js": "application/javascript", ".html": "text/html", ".css": "text/css" }[
        path.extname(file)
      ] || "text/plain",
    );
    fs.createReadStream(file).pipe(res);
  });
  await new Promise((ok) => server.listen(0, "127.0.0.1", ok));
  const origin = "http://127.0.0.1:" + server.address().port;
  let browser;
  try {
    browser = await chromium.launch({
      executablePath: process.env.CHROME_PATH || undefined,
      headless: true,
      args: ["--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
    });
    const page = await browser.newPage({
      viewport: { width: 1430, height: 940 },
      deviceScaleFactor: 1,
    });
    page.setDefaultTimeout(10000);
    const errors = [],
      urls = [];
    page.on("pageerror", (e) => errors.push(String(e)));
    page.on("request", (r) => urls.push(r.url()));
    const txt = (id) => page.locator("#" + id).innerText();
    const frame = async (n) =>
      page.waitForFunction(
        (i) =>
          document.body.dataset.frame === String(i) &&
          document.querySelector("#pocket").dataset.sourceFrame === String(i),
        n,
      );
    async function load(key) {
      await page.goto(origin + "/" + key + "/");
      await frame(0);
      assert.equal(await page.locator("#pocketError").isVisible(), false);
    }
    async function select(n) {
      await page.locator("#atom").selectOption(n === null ? "" : String(n));
      await page.waitForFunction(
        (v) => document.querySelector("#pocket").dataset.selectedAtom === v,
        n === null ? "" : String(n),
      );
    }
    async function seek(source) {
      await page.locator("#slider").evaluate((input, i) => {
        input.value = String(i);
        input.dispatchEvent(new Event("input"));
      }, source);
      await frame(source);
    }
    async function line(id) {
      const part = page.locator('#edges g[data-contact="' + id + '"] .edge-hit');
      const point = await part.evaluate((e) => {
        const p = e.getPointAtLength(0.81 * e.getTotalLength()).matrixTransform(e.getScreenCTM());
        return { x: p.x, y: p.y };
      });
      await page.mouse.click(point.x, point.y);
      await page.waitForFunction(
        (v) => document.querySelector("#pocket").dataset.selectedContact === String(v),
        id,
      );
    }
    await load("short");
    assert.equal(await txt("clock"), "2 ps");
    assert.equal(await page.locator("#edges g[data-contact]").count(), 8);
    const original = await page.locator("#residueLabels").innerHTML(),
      skeleton = await page.locator("#ligand path").first().getAttribute("d");
    await page.locator('#ligand [data-atom="17"]').click();
    await page.waitForFunction(() => document.querySelector("#pocket").dataset.selectedAtom === "17");
    assert.equal(await page.locator("#tracks .track").count(), 1);
    assert.equal(await txt("count"), "0 contacts");
    assert.match(await txt("tracks"), /Val981/);
    assert.match(await txt("tracks"), /55%/);
    await page.getByRole("button", { name: "Next contact change" }).click();
    await frame(1);
    const donor = Number(
      await page.locator('#edges [data-rule="HBDonor"]').getAttribute("data-contact"),
    );
    await line(donor);
    assert.match(await page.locator("#annotation").textContent(), /N3x.*O.*2\.71 Å/);
    assert.match(await txt("detail"), /2\.71 Å/);
    assert.match(await txt("detail"), /140\.4°/);
    assert.match(await txt("detail"), /ProLIF HBDonor/);
    assert.match(await txt("receptorPick"), /VAL 981/);
    if (process.env.PLAYER_SCREENSHOT) await page.screenshot({ path: process.env.PLAYER_SCREENSHOT });
    await page.getByRole("button", { name: "Next contact change" }).click();
    await frame(3);
    assert.equal(await page.locator("#annotation").textContent(), "");
    assert.equal(await page.locator('#edges [data-rule="HBDonor"]').count(), 0);
    assert.equal(await txt("count"), "0 contacts");
    await page.getByRole("button", { name: "Previous frame" }).click();
    await frame(2);
    assert.equal(await page.locator('#edges [data-rule="HBDonor"]').count(), 1);
    await select(null);
    await seek(0);
    assert.equal(await page.locator("#residueLabels").innerHTML(), original);
    assert.equal(await page.locator("#ligand path").first().getAttribute("d"), skeleton);

    // Pick a visible ligand atom on the actual Mol* canvas. The projected label supplies its screen coordinate.
    let picked = null;
    for (const n of [17, 14, 1, 19, 9, 12, 13, 3, 8, 24]) {
      await select(n);
      const point = await page.locator("#ligandPick").evaluate((tag) => {
        const r = tag.parentElement.getBoundingClientRect();
        return {
          x: r.x + (parseFloat(tag.style.left) * r.width) / 100,
          y: r.y + (parseFloat(tag.style.top) * r.height) / 100,
        };
      });
      await select(null);
      await page.mouse.click(point.x, point.y);
      try {
        await page.waitForFunction(
          (v) =>
            document.querySelector("#atom").value === String(v) &&
            document.querySelector("#pocket").dataset.selectedAtom === String(v),
          n,
          { timeout: 750 },
        );
        picked = n;
        break;
      } catch {}
    }
    assert.ok(picked, "A physical 3D atom pick must select its mapped 2D atom");
    const hydrogen = await page
      .locator("#manifest")
      .evaluate(
        (e) =>
          JSON.parse(e.textContent).contacts.find((c) => c.rule === "HBDonor" && c.anchors.includes(17))
            .hydrogen,
      );
    await select(hydrogen);
    assert.equal(await page.locator('#markers [data-hydrogen="' + hydrogen + '"]').count(), 1);
    assert.match(await txt("ligandPick"), new RegExp("SDF " + hydrogen));

    await select(null);
    await seek(63);
    await page.getByRole("button", { name: "Next frame", exact: true }).click();
    await frame(64);
    await seek(99);
    assert.equal(
      await page.getByRole("button", { name: "Next frame", exact: true }).isDisabled(),
      true,
    );
    await page.locator("#speed").selectOption("2");
    await page.getByRole("button", { name: "Play", exact: true }).click();
    await frame(0);
    await page.getByRole("button", { name: "Pause" }).click();

    await load("full");
    const scrubber = await page.locator("#slider").boundingBox();
    await page.mouse.click(scrubber.x + scrubber.width * .25, scrubber.y + scrubber.height / 2);
    await page.waitForFunction(() => Math.abs(Number(document.body.dataset.frame) - 1250) < 10);
    const head = await page.locator(".playhead").boundingBox();
    const cursor = await page.locator(".track-cursor").first().boundingBox();
    assert.ok(Math.abs((head.x + head.width / 2) - (cursor.x + cursor.width / 2)) < 1);
    await seek(4999);
    assert.equal(await txt("clock"), "10 ns");
    await seek(2499);
    assert.equal(await txt("clock"), "5 ns");
    await page.locator("#slider").evaluate((input) => {
      for (const i of [191, 260, 4998, 64, 3]) {
        input.value = String(i);
        input.dispatchEvent(new Event("input"));
      }
    });
    await frame(3);
    assert.equal(await txt("clock"), "8 ps");
    const chunks = new Set(urls.filter((u) => u.includes("/full/chunks/")));
    assert.ok(chunks.size < 12, "Browser must load pocket chunks on demand");

    await load("switch");
    await select(2);
    assert.equal(await page.locator("#tracks .track").count(), 2);
    for (const [i, count] of [
      [0, 1],
      [1, 2],
      [2, 1],
      [3, 0],
      [4, 1],
    ]) {
      if (i) await page.getByRole("button", { name: "Next contact change" }).click();
      await frame(i);
      assert.equal(await page.locator("#activeList .contact-item").count(), count);
      assert.equal(await page.locator("#edges [data-contact]").count(), count);
    }
    await page.locator("#windowLabel").click();
    await page.locator("#first").fill("1");
    await page.locator("#last").fill("2");
    await page.getByRole("button", { name: "Apply", exact: true }).click();
    await frame(2);
    assert.equal(await page.locator("#change").isDisabled(), true);
    assert.match(await txt("tracks"), /50%/);
    assert.match(await txt("tracks"), /100%/);
    await page
      .locator("#tracks .strip")
      .first()
      .click({ position: { x: 2, y: 10 } });
    await frame(1);
    assert.equal(await page.locator("#activeList .contact-item").count(), 2);

    await load("rings");
    await select(3);
    const ring = await page.locator("#markers [data-ring]").evaluate((e) => ({
      x: +e.getAttribute("cx"),
      y: +e.getAttribute("cy"),
      atoms: e.dataset.ring.split(" ").map(Number),
    }));
    assert.deepEqual(
      [...ring.atoms].sort((a, b) => a - b),
      [1, 2, 3, 4, 5, 6],
    );
    const center = await page.locator("#manifest").evaluate((e, ids) => {
      const m = JSON.parse(e.textContent);
      return [0, 1].map((k) => ids.reduce((sum, i) => sum + m.layout.points[i][k], 0) / ids.length);
    }, ring.atoms);
    assert.ok(Math.hypot(ring.x - center[0], ring.y - center[1]) < 0.002);
    assert.ok((await page.locator('#edges [data-rule="Cationic"]').count()) > 0);
    const stack = Number(
      await page.locator('#edges [data-rule="FaceToFace"]').getAttribute("data-contact"),
    );
    await page.locator('#activeList button[data-id="' + stack + '"]').click();
    await page.waitForFunction(() => !document.querySelector("#detail").hidden);
    assert.match(await txt("detail"), /Centroids 3\.80 Å/);
    await seek(1);
    assert.equal(await page.locator('#edges [data-rule="EdgeToFace"]').count(), 1);
    await seek(2);
    assert.equal(await page.locator("#edges [data-contact]").count(), 0);
    await page.setViewportSize({ width: 390, height: 844 });
    await seek(0);
    assert.equal(
      await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1),
      true,
    );
    await page.locator("#methodsBtn").click();
    assert.ok(await page.locator("#methods").isVisible());
    await page.locator("#closeMethods").click();
    assert.deepEqual(errors, []);
    assert.ok(urls.every((u) => u.startsWith(origin + "/") || u.startsWith("data:")));

    const fallback = await browser.newPage();
    await fallback.addInitScript(() => {
      const orig = HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext = function (k, ...a) {
        return k.includes("webgl") ? null : orig.call(this, k, ...a);
      };
    });
    await fallback.goto(origin + "/switch/");
    await fallback.waitForFunction(() => document.body.dataset.frame === "0");
    assert.ok(await fallback.locator("#pocketError").isVisible());
    await fallback.locator("#next").click();
    await fallback.waitForFunction(() => document.body.dataset.frame === "1");
    console.log(
      JSON.stringify({
        status: "passed",
        actual_3d_pick_sdf: picked,
        full_run_chunks_requested: chunks.size,
        boundaries: [63, 64, 2499, 4999],
        controlled_counts: [1, 2, 1, 0, 1],
        ring_modes: ["FaceToFace", "EdgeToFace"],
        mobile_width: 390,
        all_requests_local: true,
        webgl_fallback: true,
      }),
    );
  } finally {
    if (browser) await browser.close();
    server.close();
  }
}
main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
