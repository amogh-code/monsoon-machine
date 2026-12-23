// Coastlines: Natural Earth (public domain) cut to the two views -> coast.json
import fs from 'fs';
import { createRequire } from 'module';
const req = createRequire(process.cwd() + '/');
const { feature } = req('topojson-client');
const load = n => feature(JSON.parse(fs.readFileSync(req.resolve('world-atlas/' + n))), 'land');
function clip(ring, axis, v, keep) {             // Sutherland-Hodgman against one edge
  const out = [];
  for (let i = 0; i < ring.length; i++) {
    const a = ring[i], b = ring[(i + 1) % ring.length], ia = keep * (a[axis] - v) >= 0, ib = keep * (b[axis] - v) >= 0;
    if (ia) out.push(a);
    if (ia !== ib) { const t = (v - a[axis]) / (b[axis] - a[axis]); out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]); }
  }
  return out;
}
function cut(file, W, E, S, N, d, minArea, step) {
  const rings = [];
  const g = load(file), feats = g.features || [g];
  for (const f of feats) {
    const polys = f.geometry.type === 'Polygon' ? [f.geometry.coordinates] : f.geometry.coordinates;
    for (const p of polys) for (const ring of p) for (const shift of [0, 360]) {
      const xs = ring.map(q => q[0]), ys = ring.map(q => q[1]);
      if (Math.max(...xs) - Math.min(...xs) > 350 && Math.max(...ys) - Math.min(...ys) < 12) continue; // small islands on the date line
      let r = ring.slice(0, -1).map(([x, y]) => [x + shift, y]);
      r = clip(clip(clip(clip(r, 0, W, 1), 0, E, -1), 1, S, 1), 1, N, -1);
      if (r.length < 4) continue;
      let a = 0; for (let i = 0; i < r.length; i++) { const q = r[(i + 1) % r.length]; a += r[i][0] * q[1] - q[0] * r[i][1]; }
      if (Math.abs(a) / 2 < minArea) continue;
      const o = []; let last = null;
      for (const q of r) { if (!last || Math.hypot(q[0] - last[0], q[1] - last[1]) > step) { o.push(+q[0].toFixed(d), +q[1].toFixed(d)); last = q; } }
      if (o.length > 6) rings.push(o);
    }
  }
  return rings;
}
const out = { near: cut('land-50m.json', -5, 155, -30, 55, 2, 0.02, 0.08), wide: cut('land-110m.json', 28, 300, -42, 48, 1, 0.5, 0.3) };
fs.writeFileSync(process.argv[2], JSON.stringify(out));
console.log(out.near.length, out.wide.length, fs.statSync(process.argv[2]).size);
