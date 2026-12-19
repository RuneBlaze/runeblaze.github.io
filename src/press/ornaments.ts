// Letterpress type-ornament (飾り罫) drawings, after the Kohunkan Kappansho
// "retro pattern series" memo pads. Everything is drawn on a small unit grid,
// the way the originals are built from repeated metal sorts.

const n = (v: number) => +v.toFixed(2);
export const dataUrl = (s: string) =>
  `url("data:image/svg+xml,${encodeURIComponent(s).replace(/'/g, '%27').replace(/"/g, '%22')}")`;
export const dataUri = (s: string) =>
  `data:image/svg+xml,${encodeURIComponent(s).replace(/'/g, '%27').replace(/"/g, '%22')}`;
const svg = (w: number, h: number, body: string) =>
  `<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 ${w} ${h}' width='${w}' height='${h}'>${body}</svg>`;

const solid = (cx: number, cy: number, s: number) =>
  `<rect x='${n(cx - s / 2)}' y='${n(cy - s / 2)}' width='${s}' height='${s}'/>`;
const hollow = (cx: number, cy: number, s: number, sw = 0.62) =>
  `<rect x='${n(cx - s / 2)}' y='${n(cy - s / 2)}' width='${s}' height='${s}' fill='none' stroke-width='${sw}'/>`;
const dot = (cx: number, cy: number, r: number) => `<circle cx='${n(cx)}' cy='${n(cy)}' r='${r}'/>`;

/** eight-point cross-stitch star: the solid sort at each junction */
const star = (cx: number, cy: number, k = 1) =>
  solid(cx, cy, 2.2 * k) +
  [[1, 0], [-1, 0], [0, 1], [0, -1]].map(([x, y]) => solid(cx + x * 2.9 * k, cy + y * 2.9 * k, 1.5 * k)).join('') +
  [[1, 1], [-1, 1], [1, -1], [-1, -1]].map(([x, y]) => dot(cx + x * 2.45 * k, cy + y * 2.45 * k, 0.55 * k)).join('');

/** ring of twelve tiny open squares, with tick dots on the diagonals */
const ring = (cx: number, cy: number, r = 8.9) => {
  let s = '';
  for (let i = 0; i < 12; i++) {
    const a = ((15 + 30 * i) * Math.PI) / 180;
    s += hollow(cx + r * Math.cos(a), cy + r * Math.sin(a), 2.05);
  }
  for (const [x, y] of [[1, 1], [-1, 1], [1, -1], [-1, -1]]) s += dot(cx + x * 9.3, cy + y * 9.3, 0.5);
  return s;
};

/** A-3: cross-stitch band between rules, with a lace scallop hanging below */
export const band = (ink = '#000', eyelets = false) => {
  const u =
    solid(8, 8, 2.4) +
    [[1, 1], [-1, 1], [1, -1], [-1, -1]].map(([x, y]) => solid(8 + x * 3.1, 8 + y * 3.1, 1.8)).join('') +
    [[1, 0], [-1, 0], [0, 1], [0, -1]].map(([x, y]) => dot(8 + x * 4.3, 8 + y * 4.3, 0.55)).join('') +
    solid(0, 8, 1.5) + solid(16, 8, 1.5);
  const rules = `<path d='M0 1h16M0 15h16' stroke='#000' stroke-width='.8' fill='none'/><path d='M0 2.6h16M0 13.4h16' stroke='#000' stroke-width='.35' fill='none'/>`;
  const lace =
    `<path d='M0 17.6Q8 27.5 16 17.6' fill='none' stroke='#000' stroke-width='.7'/>` +
    `<path d='M2.6 17.6Q8 23.6 13.4 17.6' fill='none' stroke='#000' stroke-width='.4'/>` +
    dot(8, 19.2, 0.7) + dot(0, 18.4, 1) + dot(16, 18.4, 1);
  if (!eyelets) return svg(16, 25, `<g fill='${ink}'>${rules}${u}${lace}</g>`.replace(/#000/g, ink));
  // eyelet lace along the top: an upward scallop over each unit holding a
  // punched hole bound with stitches — the pad's ring holes, in the band's
  // own vocabulary
  const E = 12;
  const eye =
    `<path d='M0 ${E - 0.4}Q8 -2.6 16 ${E - 0.4}' fill='none' stroke='#000' stroke-width='.7'/>` +
    `<circle cx='8' cy='6.9' r='2.15' fill='none' stroke='#000' stroke-width='.75'/>` +
    [0, 1, 2, 3, 4, 5, 6, 7].map((i) => dot(8 + 3.75 * Math.cos((i * Math.PI) / 4 + Math.PI / 8), 6.9 + 3.75 * Math.sin((i * Math.PI) / 4 + Math.PI / 8), 0.42)).join('') +
    dot(0, E - 1.2, 1) + dot(16, E - 1.2, 1);
  return svg(16, 25 + E, `<g fill='${ink}'>${eye}<g transform='translate(0 ${E})'>${rules}${u}${lace}</g></g>`.replace(/#000/g, ink));
};

/** A-5: a hairline broken by a small centre ornament. Drawn as one long
    piece (line and ornament together), centred, so the two can never disagree
    about weight or height. */
export const flourish = (ink = '#000') => {
  const W = 1400, c = W / 2;
  return svg(
    W, 10,
    `<g fill='none' stroke='${ink}' stroke-width='.7' stroke-linecap='butt'>` +
      `<path d='M0 5H${c - 12.1}M${W} 5H${c + 12.1}M${c - 8.7} 5H${c - 3.6}M${c + 3.6} 5H${c + 8.7}'/>` +
      `<circle cx='${c - 10.4}' cy='5' r='1.7'/><circle cx='${c + 10.4}' cy='5' r='1.7'/>` +
      `<rect x='${c - 2.5}' y='2.5' width='5' height='5' transform='rotate(45 ${c} 5)'/>` +
    `</g><circle cx='${c}' cy='5' r='.8' fill='${ink}'/>`,
  );
};

/** the junction star alone, as a heading mark */
export const starMark = (ink = '#000') => svg(10, 10, `<g fill='${ink}'>${star(5, 5, 1.25)}</g>`);

/** the site's cat (from the washi tape), as the maker's mark at the foot of
    the box — where the pads' belly band carries its little printing press */
export const catMark = (ink: string) =>
  svg(
    15, 15,
    `<g transform='translate(-1.2 -2)'><path fill='${ink}' d='M5 7.2L5.4 3.6L7.4 5.6Q8.2 5.4 9 5.6L11 3.6L11.4 7.2Q11.9 8.4 11.4 9.4Q13 11.5 12.4 14.2Q12 15.6 10.4 15.8L6 15.8Q4.4 15.6 4 14.2Q3.4 11.5 5 9.4Q4.5 8.4 5 7.2Z'/>` +
      `<path fill='none' stroke='${ink}' stroke-width='1.1' stroke-linecap='round' d='M11.8 15.4Q15.2 15.4 14.6 12.4'/></g>`,
  );

/** theme toggle as two printed sorts: a stitched sun, a solid crescent */
export const sunSort = (ink: string) =>
  svg(
    16, 16,
    `<g fill='${ink}'><circle cx='8' cy='8' r='3'/>` +
      [[1, 0], [-1, 0], [0, 1], [0, -1]].map(([x, y]) => solid(8 + x * 5.9, 8 + y * 5.9, 1.7)).join('') +
      [[1, 1], [-1, 1], [1, -1], [-1, -1]].map(([x, y]) => `<rect x='${n(8 + x * 4.2 - 0.8)}' y='${n(8 + y * 4.2 - 0.8)}' width='1.6' height='1.6' transform='rotate(45 ${n(8 + x * 4.2)} ${n(8 + y * 4.2)})'/>`).join('') +
    `</g>`,
  );
export const moonSort = (ink: string) =>
  svg(
    16, 16,
    `<g fill='${ink}'><path d='M10.6 1.6A6.6 6.6 0 1 0 14.4 11.2A5.4 5.4 0 0 1 10.6 1.6Z'/>` +
      solid(12.6, 4.6, 1.5) + dot(14.3, 7.2, 0.6) + `</g>`,
  );

/** one pre-baked tile of opaque RGB noise. The type filters read it through
    feImage instead of each running its own feTurbulence, which is what made
    repaints (and the theme switch) slow. */
export const noiseTile = () =>
  svg(
    256, 256,
    `<filter id='n' x='0' y='0' width='100%' height='100%' color-interpolation-filters='sRGB'><feTurbulence type='fractalNoise' baseFrequency='1.25' numOctaves='2' seed='3' stitchTiles='stitch'/>` +
      `<feColorMatrix values='1 0 0 0 0 0 1 0 0 0 0 0 1 0 0 0 0 0 0 1'/></filter><rect width='256' height='256' filter='url(#n)'/>`,
  );

/** specks of bare sheet, to lay over running text: where one lands on a
    letter the ink looks broken; on the sheet itself it is invisible. One small
    tile drawn once, instead of a filter per paragraph. */
export const specks = (rgb: string) =>
  svg(
    256, 256,
    `<filter id='n' x='0' y='0' width='100%' height='100%' color-interpolation-filters='sRGB'><feTurbulence type='fractalNoise' baseFrequency='1.25' numOctaves='2' seed='6' stitchTiles='stitch'/>` +
      `<feColorMatrix values='0 0 0 0 ${rgb.split(' ')[0]} 0 0 0 0 ${rgb.split(' ')[1]} 0 0 0 0 ${rgb.split(' ')[2]} 3.9 0 0 0 -2.62'/></filter><rect width='256' height='256' filter='url(#n)'/>`,
  );

/** paper, after the Kohunkan pads' recycled thinning-wood stock. Read off
    the product photos, that sheet has four things going on:
      1. formation — small crumpled flakes a millimetre or two across, not
         big clouds: double domain-warped fbm at a fine pitch,
         A(p + k·B(p + k·C(p))), via two chained feDisplacementMaps;
      2. creases — pale veins where fibre clumps overlap: ridged
         (abs-value) noise dragged through the same warp, lightening only
         along its valleys;
      3. a slow drift in hue, peach against cream, rather than in lightness;
      4. inclusions — the odd short hair, pale fibre and dark fleck.
    Every noise is periodic and feTile'd past the edge so the warp can read
    across the seam; hairs are drawn explicitly from a seeded generator and
    kept off the edge, so the tile repeats cleanly. */
export const paper = (rgb: string, a = 1, contrast = 1, dark = false, vein = 1) => {
  const [r, g, b] = rgb.split(' ');
  const T = 512, M = 44;
  const noise = (id: string, type: string, f: string, oct: number, seed: number) =>
    `<feTurbulence type='${type}' baseFrequency='${f}' numOctaves='${oct}' seed='${seed}' stitchTiles='stitch' x='0' y='0' width='${T}' height='${T}' result='${id}0'/>` +
    `<feTile in='${id}0' result='${id}'/>`;
  const warp = (src: string, by: string, k: number, out: string, xc = 'R', yc = 'G') =>
    `<feDisplacementMap in='${src}' in2='${by}' scale='${k}' xChannelSelector='${xc}' yChannelSelector='${yc}' result='${out}'/>`;
  const tint = (src: string, c: string, k: number, o: number, out: string) =>
    `<feColorMatrix in='${src}' values='0 0 0 0 ${c.split(' ')[0]} 0 0 0 0 ${c.split(' ')[1]} 0 0 0 0 ${c.split(' ')[2]} ${n(k)} 0 0 0 ${n(o)}' result='${out}'/>`;
  const m = a * contrast;

  // seeded inclusions
  let seed = 20171;
  const rnd = () => ((seed = (seed * 1664525 + 1013904223) >>> 0) / 4294967296);
  const at = () => 14 + rnd() * (T - 28);
  const hair = (col: string, n0: number, len: [number, number], op: [number, number], w: number) => {
    let h = '';
    for (let i = 0; i < n0; i++) {
      const L = len[0] + rnd() * (len[1] - len[0]), th = rnd() * Math.PI * 2;
      const dx = Math.cos(th) * L, dy = Math.sin(th) * L, bend = (rnd() - 0.5) * L * 0.9;
      h += `<path d='M${n(at())} ${n(at())}q${n(dx / 2 - dy / L * bend)} ${n(dy / 2 + dx / L * bend)} ${n(dx)} ${n(dy)}' stroke='${col}' stroke-width='${n(w * (0.7 + rnd() * 0.6))}' stroke-opacity='${n((op[0] + rnd() * (op[1] - op[0])) * a)}'/>`;
    }
    return h;
  };
  let flecks = '';
  for (let i = 0; i < 12; i++)
    flecks += `<ellipse cx='${n(at())}' cy='${n(at())}' rx='${n(0.4 + rnd() * 0.6)}' ry='${n(0.3 + rnd() * 0.4)}' transform='rotate(${Math.round(rnd() * 180)})' transform-origin='center' fill='${dark ? '#000' : '#5a4030'}' fill-opacity='${n((0.16 + rnd() * 0.26) * a)}'/>`;
  const inclusions =
    `<g fill='none' stroke-linecap='round'>` +
    hair(dark ? '#0d0a0c' : '#7a573c', 20, [3.5, 10], [0.12, 0.28], 0.5) +
    hair(dark ? '#f3e8d2' : '#fffdf8', 34, [6, 17], dark ? [0.05, 0.12] : [0.3 * Math.min(1, vein * 1.2), 0.6 * Math.min(1, vein * 1.2)], 0.7) +
    `</g>`;
  // flecks use transform-origin per element poorly in images; rotate about own centre instead
  flecks = flecks.replace(/cx='([\d.]+)' cy='([\d.]+)'([^>]*?) transform='rotate\((\d+)\)' transform-origin='center'/g, "cx='$1' cy='$2'$3 transform='rotate($4 $1 $2)'");

  // Cost matters: this tile is rasterised afresh on every theme switch, and
  // feTurbulence is the expensive part. So there are only two noises. X is one
  // fbm whose four channels are four independent fields; it is warped by
  // itself, twice — X(p + k·X_ba(p + k·X_ba(p))) — and everything is read off
  // that one result: flakes from R, creases from G folded about its midpoint
  // (ridged noise without a second turbulence), and a single-octave
  // third noise for the slow hue drift (a blur of B cost five times as much).
  const row = (c: string, ch: number, k: number, o2: number) => {
    const al = [0, 0, 0, 0]; al[ch] = n(k);
    return `values='0 0 0 0 ${c.split(' ')[0]} 0 0 0 0 ${c.split(' ')[1]} 0 0 0 0 ${c.split(' ')[2]} ${al.join(' ')} ${n(o2)}'`;
  };
  const vk = 0.15 * m * vein * (dark ? 0.12 : 1);
  return svg(
    T, T,
    `<filter id='p' filterUnits='userSpaceOnUse' x='${-M}' y='${-M}' width='${T + 2 * M}' height='${T + 2 * M}' color-interpolation-filters='sRGB'>` +
      noise('X', 'fractalNoise', '.062 .042', 3, 7) + noise('G', 'fractalNoise', '.8 .95', 1, 11) + (dark ? '' : noise('H', 'fractalNoise', '.012', 1, 51)) +
      warp('X', 'X', 30, 'w1', 'B', 'A') + warp('X', 'w1', 36, 'w2', 'B', 'A') +
      `<feColorMatrix in='w2' ${row(`${r} ${g} ${b}`, 0, 0.14 * m, -0.056 * m)} result='flakes'/>` +
      `<feComponentTransfer in='w2' result='fold'><feFuncG type='table' tableValues='1 0 1'/></feComponentTransfer>` +
      `<feColorMatrix in='fold' ${row(dark ? '1 .95 .86' : '1 .995 .97', 1, -vk / 0.14, vk)} result='veins'/>` +
      (dark ? '' : `<feColorMatrix in='H' ${row('.9 .66 .5', 0, 0.1 * a, -0.04 * a)} result='hue'/>`) +
      `<feColorMatrix in='G' ${row(`${r} ${g} ${b}`, 0, 0.36 * a, -0.15 * a)} result='grain'/>` +
      `<feMerge>${dark ? '' : `<feMergeNode in='hue'/>`}<feMergeNode in='flakes'/><feMergeNode in='veins'/><feMergeNode in='grain'/></feMerge>` +
    `</filter><rect x='${-M}' y='${-M}' width='${T + 2 * M}' height='${T + 2 * M}' filter='url(#p)'/>` + inclusions + flecks,
  );
};
