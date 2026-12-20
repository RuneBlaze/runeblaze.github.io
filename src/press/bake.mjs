// Bakes the procedural textures to image files so the browser never has to
// generate noise at view time. Run:  node --experimental-strip-types src/press/bake.mjs
// Needs Google Chrome and ImageMagick. Output: public/press/*.webp|png, public/favicon*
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

// ---- favicon --------------------------------------------------------------
// The wing mark pressed into a clear ground (wing.ts), in a day ink and a
// night ink. Each size is drawn at its own pixel size, shot on a transparent
// page and cropped; each .ico packs 16/32/64. The touch icon cannot be clear,
// so it is printed on the light sheet.
const { icon } = await import('./wing.ts');
const pub = path.resolve('public');
const shot = (dest, px, opts) => {
  const html = path.join(tmp, 'icon.html'), png = path.join(tmp, 'icon.png');
  fs.writeFileSync(html, `<body style='margin:0;background:transparent'>${icon(px, opts).replace('<svg ', "<svg style='display:block' ")}</body>`);
  execFileSync(CHROME, ['--headless=new', '--disable-gpu', '--hide-scrollbars', '--force-device-scale-factor=1', '--default-background-color=00000000',
    '--allow-file-access-from-files', '--window-size=600,600', `--screenshot=${png}`, `file://${html}`], { stdio: 'ignore' });
  execFileSync('magick', [png, '-crop', `${px}x${px}+0+0`, '+repage', '-strip', dest]);
  return dest;
};
const p = (n) => path.join(pub, n), t = (n) => path.join(tmp, n);
execFileSync('magick', [shot(p('favicon-16.png'), 16), shot(p('favicon-32.png'), 32), shot(p('favicon.png'), 64), '-type', 'TrueColorAlpha', p('favicon.ico')]);
const night = { night: true };
execFileSync('magick', [shot(t('n16.png'), 16, night), shot(t('n32.png'), 32, night), shot(p('favicon-dark.png'), 64, night), '-type', 'TrueColorAlpha', p('favicon-dark.ico')]);
shot(p('apple-touch-icon.png'), 180, { paper: `file://${path.join(out, 'paper-light.webp')}` });
console.log('favicon');
