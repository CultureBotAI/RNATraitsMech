// 2026-12-26, #54, #65, #66. Check the local Pages build under its project prefix.
// Run after just docs-build with Node 22, Playwright and installed Chrome.
// node scripts/adhoc/check_pages_browser.cjs prints observed catalogue
// sizes and fails on missing evidence, broken navigation or horizontal overflow.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright");

const root = path.resolve("site");
const base = "http://localhost/RNATraitsMech/";
const records = fs.readdirSync("data/traits", {recursive: true})
  .filter(p => p.endsWith(".yaml")).map(p => path.basename(p, ".yaml")).sort();
assert(records.includes("uncg_tetraloop"));

async function check(browser, width, colorScheme, javaScriptEnabled) {
  const page = await browser.newPage({ viewport: { width, height: 840 }, colorScheme, javaScriptEnabled });
  page.setDefaultTimeout(7000);
  const errors = [];
  page.on("pageerror", e => errors.push(e.message));
  page.on("console", msg => { if (msg.type() === "error") errors.push(msg.text()); });
  await page.route("**/*", route => {
    const url = route.request().url();
    if (!url.startsWith(base)) {
      // Stub MkDocs' optional repository badges, diagrams and web fonts offline.
      const repo = "https://api.github.com/repos/CultureBotAI/RNATraitsMech";
      if (url === repo) return route.fulfill({ json: {stargazers_count: 0, forks_count: 0} });
      if (url === repo + "/releases/latest") return route.fulfill({ json: {} });
      if (url.startsWith("https://fonts.googleapis.com/")) return route.fulfill({ contentType: "text/css", body: "" });
      if (url === "https://unpkg.com/mermaid@11/dist/mermaid.min.js") {
        return route.fulfill({ contentType: "application/javascript",
          body: "window.mermaid = {initialize() {}, render: () => ({svg: ''})};" });
      }
      errors.push(url);
      return route.abort();
    }
    const rel = decodeURIComponent(new URL(url).pathname.slice(new URL(base).pathname.length));
    const file = path.resolve(root, rel, rel.endsWith("/") || !rel ? "index.html" : "");
    if (!file.startsWith(root + path.sep) || !fs.existsSync(file) || !fs.statSync(file).isFile()) {
      errors.push(url);
      return route.fulfill({ status: 404 });
    }
    return route.fulfill({ path: file });
  });
  async function fits() {
    await page.evaluate(() => document.fonts.ready);
    const excess = await page.evaluate(() => document.documentElement.scrollWidth - innerWidth);
    assert(excess <= 1, page.url() + " overflow " + excess + " at " + width);
    const colors = await page.locator("header").first().evaluate(header => {
      const link = header.querySelector("a");
      return [getComputedStyle(header).backgroundColor, getComputedStyle(link).color];
    });
    // White on indigo has a 6.9:1 contrast ratio per just site-check.
    assert.deepEqual(colors, ["rgb(64, 81, 181)", "rgb(255, 255, 255)"]);
    for (const href of await page.locator("a[href]").evaluateAll(links => links.map(a => a.href))) {
      const url = new URL(href);
      if (url.origin !== new URL(base).origin) continue;
      assert(href.startsWith(base), "Link leaves project path: " + href);
      const rel = decodeURIComponent(url.pathname.slice(new URL(base).pathname.length));
      assert(fs.statSync(path.resolve(root, rel, rel.endsWith("/") || !rel ? "index.html" : "")).isFile(), href);
    }
  }
  await page.goto(base);
  await fits();
  const rows = page.locator("#records article");
  assert.equal(await rows.count(), records.length);
  assert.equal(await page.locator(".mech-content-strip").count(), records.length);
  if (javaScriptEnabled) {
    await page.locator("#filter").fill("PMID:24079463");
    assert.equal(await page.locator("#records article:visible").count(), 1);
    await page.locator("#filter").fill("");
  }
  if (process.env.RNA_PREVIEW) {
    await page.screenshot({path: path.join(process.env.RNA_PREVIEW, 'rna-' + width + '.png'), fullPage: true});
  }
  await page.getByRole("link", {name: "Browse the RNA traits"}).click();
  await rows.first().waitFor();
  assert.equal(await rows.count(), records.length);
  await fits();
  if (javaScriptEnabled) {
    const filter = page.locator("#filter");
    await filter.fill("<b>UNCG</b>");
    assert(await page.locator("#none").isVisible());
    const visible = page.locator("#records article:visible");
    assert.equal(await visible.count(), 0);
    await filter.fill("uncg tetraloop");
    assert.equal(await visible.count(), 1);
    await filter.press("Escape");
    assert.equal(await visible.count(), records.length);
    await filter.fill("rnatraitsmech:8e8add65-311f-4ad5-9a32-8e19150bcdd0");
    assert.match(await visible.locator("h2").innerText(), /UNCG tetraloop/);
    await filter.fill("");
    await page.locator("#content summary").press("Enter");
    await page.locator('[data-content-filter="datasets"]').selectOption("present");
    await page.locator("#axis").selectOption("STRUCTURE");
    assert.equal(await visible.count(), 0);
    await page.locator("#axis").selectOption("SEQUENCE_STRUCTURE");
    assert(await visible.locator('a[href$="/uncg_tetraloop.html"]').isVisible());
    await filter.fill("uncg");
    await visible.locator("h2 a").press("Enter");
    await page.locator("header .id").waitFor();
    await page.goBack();
    assert.equal(await filter.inputValue(), "uncg");
    assert.equal(await page.locator("#axis").inputValue(), "SEQUENCE_STRUCTURE");
    assert.equal(await page.locator('[data-content-filter="datasets"]').inputValue(), "present");
    assert.equal(await visible.count(), 1);
    assert.match(await visible.locator("h2").innerText(), /UNCG tetraloop/);
    await fits();
    await page.locator('button[type="reset"]').click();
    await page.waitForFunction(n => document.querySelectorAll("article:not([hidden])").length === n,
                               records.length);
    await page.locator("#order").selectOption("category");
    assert.equal(await visible.count(), records.length);
  } else {
    assert.equal(await page.locator("#filters").isVisible(), false);
  }
  for (const slug of records) {
    const link = page.locator('#records a[href="records/' + slug + '.html"]');
    const name = await link.innerText();
    await link.press("Enter");
    await page.locator("header .id").waitFor();
    assert.equal(await page.locator("header h1").innerText(), name);
    assert.match(await page.locator("header .id").innerText(), /^rnatraitsmech:/);
    assert.equal(await page.locator("blockquote").count(), 0);
    assert(await page.locator(".lead-quotes a").first().isVisible());
    await page.locator(".lead-quotes summary").press("Enter");
    assert.equal(await page.locator(".lead-quotes a").first().isVisible(), false);
    await page.locator(".lead-quotes summary").press("Enter");
    const source = page.locator(".lead-quotes a").first();
    const pmid = (await source.innerText()).match(/^PMID:(\d+)$/);
    assert(pmid && (await source.getAttribute("href")).includes(pmid[1]));
    await fits();
    if (process.env.RNA_PREVIEW && slug === "uncg_tetraloop") {
      await page.screenshot({path: path.join(process.env.RNA_PREVIEW, 'record-' + width + '.png'), fullPage: true});
    }
    await page.locator("header nav a").first().press("Enter");
    await rows.first().waitFor();
  }
  if (javaScriptEnabled) {
    for (const [route, name, destination] of [
      ["404.html", "Home", ""], ["elements/", "Guide", "guide/"], ["structure/", "Guide", "guide/"],
    ]) {
      await page.goto(base + route);
      assert(!await page.locator(".md-top[hidden]").isVisible(), "Hidden Back to top can take focus");
      const link = page.locator(".md-nav--primary").getByRole("link", { name, exact: true });
      for (let i = 0; i < 20 && !await link.evaluate(a => a === document.activeElement); i++) {
        await page.keyboard.press("Tab");
      }
      assert(await link.evaluate(a => a === document.activeElement), route + " focus on " + name);
      await page.waitForFunction(() => {
        const a = document.activeElement;
        const {x, y, width, height} = a.getBoundingClientRect();
        return a.contains(document.elementFromPoint(x + width / 2, y + height / 2));
      });
      await page.keyboard.press("Enter");
      await page.waitForURL(base + destination);
      if (!destination) await rows.first().waitFor();
    }
  }
  assert.deepEqual(errors, []);
  console.log(width, colorScheme, javaScriptEnabled ? "JS" : "no JS", records.length, "records verified");
  await page.close();
}

(async () => {
  const browser = await chromium.launch({channel: "chrome"});
  try {
    await check(browser, 390, "light", true);
    await check(browser, 320, "light", true);
    await check(browser, 1280, "light", true);
    await check(browser, 768, "dark", true);
    await check(browser, 390, "light", false);
  } finally {
    await browser.close();
  }
})().catch(e => { console.error(e); process.exitCode = 1; });
