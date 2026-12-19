// Bakes the procedural textures to image files so the browser never has to
// generate noise at view time. Run:  node --experimental-strip-types src/press/bake.mjs
// Needs Google Chrome and ImageMagick. Output: public/press/*.webp|png
import fs from 'fs';
import os from 'os';
import path from 'path';
import { execFileSync } from 'child_process';
import * as o from './ornaments.ts';

const CHROME = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const out = path.resolve('public/press');
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'bake-'));
const T = 512;
const jobs = [
  // name, background colour, tile svg, css size, device scale, format
  ['paper-light', '#faf6ec', o.paper('.5 .36 .22'), T, 2, 'webp'],
  ['paper-dark', '#2a2228', o.paper('1 .92 .8', 0.4, 0.55, true), T, 2, 'webp'],
  ['noise', '#000', o.noiseTile(), 256, 1, 'png'],
];
for (const [name, bg, tile, size, scale, fmt] of jobs) {
  const html = path.join(tmp, `${name}.html`), png = path.join(tmp, `${name}.png`);
  fs.writeFileSync(html, `<body style='margin:0;width:${size}px;height:${size}px;background:${bg} ${o.dataUrl(tile)} 0 0 / ${size}px ${size}px'></body>`);
  execFileSync(CHROME, ['--headless=new', '--disable-gpu', '--hide-scrollbars', `--force-device-scale-factor=${scale}`,
    `--window-size=${size},${size}`, `--screenshot=${png}`, `file://${html}`], { stdio: 'ignore' });
  const dest = path.join(out, `${name}.${fmt}`);
  execFileSync('magick', fmt === 'webp' ? [png, '-quality', '84', dest] : [png, '-strip', dest]);
  console.log(name, (fs.statSync(dest).size / 1024).toFixed(0) + ' KB');
}
