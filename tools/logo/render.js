// Render an SVG to PNG with Playwright's Chromium.
// Usage: node render.js IN.svg OUT.png WIDTH HEIGHT [SCALE]
const { chromium } = require('playwright');
(async () => {
    const [, , inp, out, w, h, scale] = process.argv;
    const browser = await chromium.launch();
    const page = await browser.newPage({
        viewport: { width: +w, height: +h },
        deviceScaleFactor: +(scale || 1)
    });
    await page.goto('file://' + require('path').resolve(inp));
    await page.screenshot({
        path: out, omitBackground: true,
        clip: { x: 0, y: 0, width: +w, height: +h }
    });
    await browser.close();
})();
