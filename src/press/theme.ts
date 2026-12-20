// The printed-matter theme: one ink (salvia blue), one sheet, one stitch band.
// Ornaments are drawn in ornaments.ts and handed to CSS as custom properties;
// the paper and noise textures are baked to public/press/ by bake.mjs.
import * as o from './ornaments';

const u = o.dataUrl;
const ink = { spot: '#8490d2', deep: '#404d9c', night: '#a3aee6' };
const set = (spot: string) =>
  `--b-band:${u(o.band(spot))};--b-flourish:${u(o.flourish(spot))};--b-star:${u(o.starMark(spot))};--b-cat:${u(o.catMark(spot))};--b-eyelet:${u(o.band(spot, true))}`;

/** custom properties, for a <style> in the head */
export const vars =
  `:root{--spot:${ink.spot};--spot-deep:${ink.deep};${set(ink.spot)};` +
  `--specks:${u(o.specks('.98 .965 .925'))};--i-theme:${u(o.sunSort('#211a1f'))};--paper-tex:url(/press/paper-light.webp)}` +
  `:root.dark{--spot:${ink.night};--spot-deep:${ink.night};${set(ink.night)};` +
  `--specks:${u(o.specks('.165 .133 .157'))};--i-theme:${u(o.moonSort('#d2c9a5'))};--paper-tex:url(/press/paper-dark.webp)}`;

// ---- letterpress filters ------------------------------------------------
// The face of the type inks the floor of the impression; the walls stay bare
// paper. Lit from the upper left, the near wall falls in shade and the far
// wall catches light, and the sheet dishes very slightly round the word. The
// ink is ragged at the edge and salty. The noise is generated in the filter
// itself (it used to be a baked tile read through feImage, but
// iOS Safari left some elements blank when the tile arrived after their
// first paint, and never repainted them).
const noise = `<feTurbulence type="fractalNoise" baseFrequency="1.25" numOctaves="2" seed="3" result="t"/>` +
  `<feColorMatrix in="t" values="1 0 0 0 0 0 1 0 0 0 0 0 1 0 0 0 0 0 0 1" result="fine"/>`;
const inked = (rough: number, salt: number, dk: number, dc: number) =>
  `<feDisplacementMap in="SourceGraphic" in2="fine" scale="${rough}" xChannelSelector="R" yChannelSelector="G" result="rough"/>` +
  `<feColorMatrix in="fine" type="matrix" values="0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 -4.5 0 0 0 ${salt}" result="salt"/>` +
    `<feComposite in="rough" in2="salt" operator="in" result="ink"/>`;
const wall = (dx: number, dy: number, col: string, op: number, blur: number, out: string) =>
  `<feOffset in="rough" dx="${dx}" dy="${dy}" result="o${out}"/><feComposite in="o${out}" in2="rough" operator="out" result="w${out}"/>` +
  `<feFlood flood-color="${col}" flood-opacity="${op}"/><feComposite in2="w${out}" operator="in"/><feGaussianBlur stdDeviation="${blur}" result="${out}"/>`;
const press = (id: string, shade: [string, number], lit: [string, number], dish: [string, number]) =>
  `<filter id="${id}" x="-4%" y="-30%" width="108%" height="160%" color-interpolation-filters="sRGB">${noise}${inked(0.9, 3.85, 0.9, 0.52)}` +
  wall(-0.75, -1, shade[0], shade[1], 0.4, 'shade') + wall(0.75, 1, lit[0], lit[1], 0.3, 'lit') +
  `<feGaussianBlur in="SourceAlpha" stdDeviation="1.6" result="b"/><feFlood flood-color="${dish[0]}" flood-opacity="${dish[1]}"/><feComposite in2="b" operator="in" result="dish"/>` +
  `<feMerge><feMergeNode in="dish"/><feMergeNode in="lit"/><feMergeNode in="shade"/><feMergeNode in="ink"/></feMerge></filter>`;
const soft = (id: string, shade: [string, number]) =>
  `<filter id="${id}" x="-2%" y="-12%" width="104%" height="124%" color-interpolation-filters="sRGB">${noise}${inked(0.6, 4, 0.8, 0.58)}` +
  wall(-0.45, -0.6, shade[0], shade[1], 0.3, 'shade') + `<feMerge><feMergeNode in="shade"/><feMergeNode in="ink"/></feMerge></filter>`;
export const defs =
  press('press', ['#2e1c10', 0.4], ['#fffdf6', 0.6], ['#3a2416', 0.07]) +
  press('press-d', ['#000', 0.75], ['#fff1d8', 0.09], ['#000', 0.26]) +
  soft('press-soft', ['#2e1c10', 0.26]) + soft('press-soft-d', ['#000', 0.5]) +
  `<filter id="press-orn" x="0" y="-10%" width="100%" height="120%" color-interpolation-filters="sRGB">${noise}${inked(0.8, 3.9, 1.5, 0.2)}</filter>`;
