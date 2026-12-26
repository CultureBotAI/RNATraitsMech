// 2026-12-26, #54. Check the local Pages build under its project prefix.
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
  const errors = [];
  page.on("pageerror", e => errors.push(e.message));
  page.on("console", msg => { if (msg.type() === "error") errors.push(msg.text()); });
  await page.route("**/*", route => {
    const url = route.request().url();
    if (!url.startsWith(base)) {
      // Stub MkDocs' optional repository badges and web fonts offline.
      const repo = "https://api.github.com/repos/CultureBotAI/RNATraitsMech";
      if (url === repo) return route.fulfill({ json: {stargazers_count: 0, forks_count: 0} });
      if (url === repo + "/releases/latest") return route.fulfill({ json: {} });
      if (url.startsWith("https://fonts.googleapis.com/")) return route.fulfill({ contentType: "text/css", body: "" });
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
  }
  await page.goto(base);
  await fits();
  await page.getByRole("link", {name: "Browse the RNA traits"}).click();
  const rows = page.locator("#records tbody tr");
  await rows.first().waitFor();
  assert.equal(await rows.count(), records.length);
  await fits();
  if (javaScriptEnabled) {
    const filter = page.locator("#filter");
    await filter.fill("<b>UNCG</b>");
    assert(await page.locator("#none").isVisible());
    assert.equal(await page.locator("#records tbody tr:visible").count(), 0);
    await filter.fill("uncg");
    assert.equal(await page.locator("#records tbody tr:visible").count(), 1);
    await filter.press("Escape");
    assert.equal(await page.locator("#records tbody tr:visible").count(), records.length);
  }
  for (const slug of records) {
    const link = page.locator('#records a[href="records/' + slug + '.html"]');
    const name = await link.innerText();
    await link.press("Enter");
    await page.locator("header .id").waitFor();
    assert.equal(await page.locator("header h1").innerText(), name);
    assert.match(await page.locator("header .id").innerText(), /^rnatraitsmech:/);
    await page.locator(".lead-quotes summary").press("Enter");
    assert(await page.locator(".lead-quotes blockquote").first().isVisible());
    const source = page.locator(".lead-quotes a").first();
    const pmid = (await source.innerText()).match(/^PMID:(\d+)$/);
    assert(pmid && (await source.getAttribute("href")).includes(pmid[1]));
    await fits();
    await page.locator("header nav a").first().press("Enter");
    await rows.first().waitFor();
  }
  assert.deepEqual(errors, []);
  console.log(width, colorScheme, javaScriptEnabled ? "JS" : "no JS", records.length, "records verified");
  await page.close();
}

(async () => {
  const browser = await chromium.launch({channel: "chrome"});
  try {
    await check(browser, 320, "light", true);
    await check(browser, 1280, "dark", true);
    await check(browser, 390, "light", false);
  } finally {
    await browser.close();
  }
})().catch(e => { console.error(e); process.exitCode = 1; });
