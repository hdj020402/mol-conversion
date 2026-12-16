/* Render the self-contained guide and check layout, controls and accessibility.
 * npm install --prefix /tmp/mol-conversion-perception-render playwright-core
 * Set CHROMIUM_PATH to a local Chrome/Chromium binary, or use the default below.
 */
const fs = require('node:fs');
const path = require('node:path');
const { chromium } = require(process.env.PLAYWRIGHT_CORE_PATH || '/tmp/mol-conversion-perception-render/node_modules/playwright-core');

const root = path.resolve(__dirname, '../..');
const outDir = path.join(root, 'docs', 'assets', 'perception-preview');
fs.mkdirSync(outDir, { recursive: true });

(async () => {
  const browser = await chromium.launch({
    executablePath: process.env.CHROMIUM_PATH || '/root/.cache/ms-playwright/chromium_headless_shell-1248/chrome-headless-shell-linux64/chrome-headless-shell',
    headless: true,
    args: ['--no-sandbox'],
  });
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 }, deviceScaleFactor: 1 });
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  page.on('console', msg => { if (msg.type() === 'error') errors.push(msg.text()); });
  await page.goto('file://' + path.join(root, 'docs', 'perception.html'), { waitUntil: 'load' });
  await page.evaluate(() => document.fonts.ready);
  const sizes = [1440, 1180, 860, 768, 560, 390, 320];
  const report = [];
  for (const width of sizes) {
    await page.setViewportSize({ width, height: 1000 });
    await page.evaluate(() => window.scrollTo(0, 0));
    const stats = await page.evaluate(() => {
      const overflow = [...document.querySelectorAll('body *')].filter(el => {
        const r = el.getBoundingClientRect();
        const style = getComputedStyle(el);
        return style.display !== 'none' && r.width > 0 && (r.right > innerWidth + 1 || r.left < -1) && !el.closest('.table-wrap,.trace-tabs,.topnav');
      }).slice(0, 15).map(el => ({ tag: el.tagName, cls: el.className, left: el.getBoundingClientRect().left, right: el.getBoundingClientRect().right }));
      const overlaps = [];
      const visible = [...document.querySelectorAll('.card, .pipe, .flow-node, .file-card, .path-card, .bo-node, .limit-card, .next-card, .glossary-item, .trace-info, .molecule, .example-card')].filter(el => {
        const r = el.getBoundingClientRect(); const s = getComputedStyle(el);
        return r.width > 0 && r.height > 0 && s.display !== 'none' && s.visibility !== 'hidden';
      });
      for (let i = 0; i < visible.length; i++) {
        for (let j = i + 1; j < visible.length; j++) {
          if (visible[i].contains(visible[j]) || visible[j].contains(visible[i])) continue;
          const a = visible[i].getBoundingClientRect(), b = visible[j].getBoundingClientRect();
          const x = Math.min(a.right, b.right) - Math.max(a.left, b.left);
          const y = Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top);
          if (x > 2 && y > 2) overlaps.push([visible[i].className, visible[j].className, x, y]);
        }
      }
      return { width: innerWidth, docWidth: document.documentElement.scrollWidth, height: document.documentElement.scrollHeight, overflow, overlaps: overlaps.slice(0, 15), svg: document.querySelectorAll('svg').length };
    });
    report.push(stats);
    if (width === 1440 || width === 390) {
      await page.screenshot({ path: path.join(outDir, `full-${width}.png`), fullPage: true });
    }
  }
  await page.setViewportSize({ width: 1440, height: 1000 });
  const sections = ['overview','architecture','model','scoring','trace','electrons','bond-search','examples','limitations','history','regression','next','reference'];
  for (const id of sections) {
    await page.locator('#' + id).screenshot({ path: path.join(outDir, `${id}.png`) });
  }
  await page.locator('[data-step="3"]').click();
  await page.locator('#candidate-select').selectOption('1');
  const candidate = await page.locator('#candidate-summary').innerText();
  await page.locator('#trace').screenshot({ path: path.join(outDir, 'trace-candidate.png') });
  await page.locator('[data-step="6"]').click();
  const output = await page.locator('#trace-panel .output-smiles').innerText();
  await page.locator('#trace').screenshot({ path: path.join(outDir, 'trace-output.png') });
  await page.locator('#regression-filter').selectOption('nitrene-n-1bond');
  const regression = await page.locator('#regression-count').innerText();
  await page.locator('#regression-filter').selectOption('all');
  const annotationReport = await page.evaluate(() => {
    const missing = [];
    const clipped = [];
    const strayLegendGlyphs = [];
    const moleculeCounts = [];
    for (const [svgIndex, svg] of [...document.querySelectorAll('.molecule svg, .control-card svg')].entries()) {
      const isSkeleton = svg.classList.contains('skeleton-svg');
      const atomIndices = new Set([...svg.querySelectorAll('path[class]')].flatMap(el => (el.getAttribute('class') || '').match(/atom-\d+/g) || []).map(x => Number(x.slice(5))));
      const annotations = [...svg.querySelectorAll('.electron-annotation')];
      const labelled = new Set(annotations.map(el => Number(el.dataset.atom)));
      // Skeleton inputs deliberately carry no q/rad; every result image must
      // annotate every atom, including explicit hydrogens.
      if (isSkeleton && annotations.length) missing.push({ svgIndex, unexpected: annotations.length });
      if (!isSkeleton) {
        const absent = [...atomIndices].filter(i => !labelled.has(i));
        if (absent.length) missing.push({ svgIndex, absent });
      }
      const viewBox = svg.viewBox.baseVal;
      const outside = annotations.filter(el => {
        const box = el.getBBox();
        return box.x < 0 || box.y < 0 || box.x + box.width > viewBox.width || box.y + box.height > viewBox.height;
      }).length;
      if (outside) clipped.push({ svgIndex, outside });
      // RDKit renders its legend as glyph paths; those were the stray C/N/N
      // characters under the earlier step 05/06/07 images.
      if (svg.querySelector('path.legend')) strayLegendGlyphs.push(svgIndex);
      moleculeCounts.push({ svgIndex, skeleton: isSkeleton, atoms: atomIndices.size, annotations: annotations.length });
    }
    const captionTexts = [...document.querySelectorAll('.molecule svg > text:not(.electron-annotation)')].map(el => el.textContent).filter(Boolean);
    return { missing, clipped, strayLegendGlyphs, moleculeCounts, captionTexts };
  });
  if (annotationReport.missing.length || annotationReport.clipped.length || annotationReport.strayLegendGlyphs.length) {
    errors.push('SVG annotation validation failed: ' + JSON.stringify(annotationReport));
  }
  await page.emulateMedia({ media: 'print' });
  const print = await page.evaluate(() => ({ width: innerWidth, docWidth: document.documentElement.scrollWidth, traceTabs: getComputedStyle(document.querySelector('.trace-tabs')).display }));
  await page.pdf({ path: path.join(outDir, 'perception-preview.pdf'), format: 'A4', printBackground: true });
  console.log(JSON.stringify({ errors, candidate, output, regression, print, annotationReport, report }, null, 2));
  await browser.close();
  if (errors.length) process.exitCode = 1;
})().catch(error => { console.error(error); process.exitCode = 1; });
