// The parts of the web app's pages that Extended Data Figure 11 shows, and the answer of its HTTP API that the
// figure prints, made from an instance of the web app at the version the figure names, serving IDTrack's released
// human graph (docs/paper.md, Extended Data Figure 11).
//
// Each part is cut from the page as it stands (nothing on the page is hidden or restyled): a fresh light browser
// context, the page laid out at the part's width in CSS pixels (`layout`), a device scale factor of 2, the mouse
// resting in the window's corner. A part is the box of the elements it names (or of their text alone, `tight`),
// for a table its head and the rows it names and, where it names a number of columns, only those. The record
// `screens.json` holds, for each part, its file, its size and the size of its smallest type, both in CSS pixels
// (the figure prints no part whose type would print under 5 pt), and the versions the instance reported. No part
// shows the page's masthead or the instance's address: a part whose text holds the address is refused.
//
// The lists pasted are written by inputs.py beside this file. Needs Playwright with its Chromium (`npm install
// playwright`, `npx playwright install chromium`).
//
// usage: node screens.cjs <base address of the instance>
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright");

const base = process.argv[2].replace(/\/$/, "");
const lines = (file) => fs.readFileSync(path.join(__dirname, file), "utf8").trim();
const H = "homo_sapiens";
const ASK = `/api/v1/organisms/${H}/convert?identifier=GNB2L1&from_release=84&to_release=116`;
// The answer the figure prints in panel e: the single conversion of GNB2L1, read at release 84, to release 116.

async function settled(page, ms = 1200) {
  await page.waitForLoadState("networkidle", { timeout: 120000 }).catch(() => undefined);
  await page.evaluate(async () => { await document.fonts.ready; });
  await page.waitForTimeout(ms);
}
async function answer(page, id, tab) {
  await page.goto(`${base}/convert?organism=${H}&id=${id}&from=84&to=116&tab=${tab}`, { waitUntil: "domcontentloaded" });
  await page.waitForSelector(".result-area[aria-busy='false'] article.result", { timeout: 120000 });
  await settled(page);
}
async function statements(page) {  // GNB2L1's decision, its fold "Statement by statement" opened
  await answer(page, "GNB2L1", "decision");
  const fold = page.locator(".decision__compare-fold > button[aria-expanded]");
  if ((await fold.getAttribute("aria-expanded")) === "false") await fold.click();
  await page.waitForSelector(".decision__compare-fold table.compare", { state: "visible", timeout: 60000 });
  await settled(page, 800);
}
async function joined(page) {  // the renamed genes of Figure 1a with their molecules, list A read at 84, B at 93
  await page.goto(`${base}/batch?organism=${H}&lists=two`, { waitUntil: "domcontentloaded" });
  await settled(page);
  await page.locator("textarea[data-join-list='a']").fill(lines("renamed_older.tsv"));
  await page.locator("textarea[data-join-list='b']").fill(lines("renamed_newer.tsv"));
  await page.locator(".batch-form__setting button[aria-controls='join-setting']").click();
  await page.getByRole("combobox", { name: "List A from release" }).fill("84");
  await page.getByRole("combobox", { name: "List B from release" }).fill("93");
  await page.getByRole("button", { name: /^Join the lists/ }).click();
  await page.waitForSelector(".join-results__head", { timeout: 180000 });
  await settled(page, 2000);
}

// Each part: the page it is cut from, the width the page is laid out at, and what it holds.
const PARTS = [
  { name: "meg8_tie", layout: 760, open: (page) => answer(page, "MEG8", "path"),
    take: { tight: [".answer__codes", ".answer__sentence"] } },
  { name: "meg8_path", layout: 760, open: (page) => answer(page, "MEG8", "path"),
    take: { boxes: ["svg.pd.pd--full"] } },
  { name: "gnb2l1_decided", layout: 820, open: statements,
    take: { tight: ["p.decision__sentence"] } },
  { name: "gnb2l1_statements", layout: 820, open: statements,
    take: { table: ".decision__compare-fold table.compare", rows: 2 } },
  { name: "join_readings", layout: 880, open: joined,
    take: { tight: ["ul.join-results__readings"] } },
  { name: "join_ways", layout: 880, open: joined,
    take: { table: "section[aria-labelledby='join-methods'] table", columns: 3 } },
];

async function box(page, take) {
  return page.evaluate((take) => {
    let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity, least = Infinity, text = "";
    const grow = (r) => {
      x0 = Math.min(x0, r.left); y0 = Math.min(y0, r.top); x1 = Math.max(x1, r.right); y1 = Math.max(y1, r.bottom);
    };
    const read = (e, tight, clip) => {  // the type and text of e's visible text; with tight, its boxes too
      const walker = document.createTreeWalker(e, NodeFilter.SHOW_TEXT);
      for (let n = walker.nextNode(); n; n = walker.nextNode()) {
        if (!n.textContent.trim()) continue;
        const parent = n.parentElement;
        const style = getComputedStyle(parent);
        if (style.visibility === "hidden" || parent.closest(".visually-hidden")) continue;
        const range = document.createRange();
        range.selectNodeContents(n);
        const rects = [...range.getClientRects()].filter((r) => r.width > 0 && r.height > 0 && (!clip || r.left < clip));
        if (!rects.length) continue;
        let size = parseFloat(style.fontSize);
        if (parent instanceof SVGElement) size *= Math.abs(parent.getScreenCTM().a);
        least = Math.min(least, size);
        text += n.textContent + " ";
        if (tight) rects.forEach(grow);
      }
    };
    if (take.tight) for (const sel of take.tight) {
      const e = document.querySelector(sel);
      if (!e) throw new Error(`no element ${sel}`);
      read(e, true);
      for (const g of e.querySelectorAll("svg")) { const r = g.getBoundingClientRect(); if (r.width && r.height) grow(r); }
    }
    if (take.boxes) for (const sel of take.boxes) {
      const e = document.querySelector(sel);
      if (!e) throw new Error(`no element ${sel}`);
      read(e, false);
      grow(e.getBoundingClientRect());
    }
    if (take.table) {
      const t = document.querySelector(take.table);
      if (!t) throw new Error(`no table ${take.table}`);
      const head = t.querySelector("thead tr");
      const body = [...t.querySelectorAll("tbody tr")];
      const rows = [head, ...(take.rows ? body.slice(0, take.rows) : body)];
      const cells = [...head.children];
      const right = take.columns ? cells[take.columns - 1].getBoundingClientRect().right : t.getBoundingClientRect().right;
      for (const r of rows) {
        const b = r.getBoundingClientRect();
        grow({ left: t.getBoundingClientRect().left, top: b.top, right, bottom: b.bottom });
        for (const c of [...r.children].filter((c) => c.getBoundingClientRect().left < right - 1)) read(c, false, right);
      }
    }
    const pad = 4;
    return { x: x0 - pad + scrollX, y: y0 - pad + scrollY, width: x1 - x0 + 2 * pad, height: y1 - y0 + 2 * pad, least, text };
  }, take);
}

(async () => {
  const browser = await chromium.launch({ headless: true });
  const record = { parts: {} };
  {
    const context = await browser.newContext();
    const page = await context.newPage();
    const v = await (await page.goto(`${base}/api/v1/version`)).json();
    const graph = v.graphs.find((g) => g.organism === H);
    record.versions = { api: v.api_version, idtrack: v.idtrack_version, idtrack_commit: v.idtrack_commit,
                        graph_sha256: graph.file.sha256, graph_content_digest: graph.content_digest,
                        graph_built_by: graph.package_commit };
    const reply = await page.goto(`${base}${ASK}`);
    const api = { request: `GET ${ASK}`, status: reply.status(), answer: await reply.json() };
    fs.writeFileSync(path.join(__dirname, "api.json"), JSON.stringify(api, null, 1) + "\n");
    await context.close();
  }
  const host = new URL(base).host;
  for (const part of PARTS) {
    const context = await browser.newContext({ viewport: { width: part.layout, height: 1000 }, deviceScaleFactor: 2,
                                               colorScheme: "light", reducedMotion: "reduce" });
    const page = await context.newPage();
    await part.open(page);
    await page.mouse.move(1, 1);
    await page.waitForTimeout(300);
    const clip = await box(page, part.take);
    if (clip.text.includes(host) || /127\.0\.0\.1|localhost/.test(clip.text)) {
      throw new Error(`${part.name} shows the instance's address`);
    }
    const file = `${part.name}.png`;
    await page.screenshot({ path: path.join(__dirname, file), fullPage: true, animations: "disabled",
                            clip: { x: clip.x, y: clip.y, width: clip.width, height: clip.height } });
    record.parts[part.name] = { file, layout: part.layout, scale: 2, width: Math.round(clip.width * 10) / 10,
                                height: Math.round(clip.height * 10) / 10, least_type: clip.least };
    console.log(part.name, Math.round(clip.width), "x", Math.round(clip.height), "least type", clip.least, "px");
    await context.close();
  }
  fs.writeFileSync(path.join(__dirname, "screens.json"), JSON.stringify(record, null, 1) + "\n");
  await browser.close();
})().catch((error) => { console.error(error); process.exit(1); });
