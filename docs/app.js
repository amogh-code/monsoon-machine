import { unpack } from './unpack.js';
import { Painter } from './paint.js';
const $ = s => document.querySelector(s), N = 4608, W = 96, H = 48;
const lonOf = i => i * 3.75, latOf = j => -87.16 + 3.709 * j, clamp = (x, a, b) => Math.max(a, Math.min(b, x));
const calm = matchMedia('(prefers-reduced-motion:reduce)').matches;
const signed = x => { const r = Math.round(x); return (r > 0 ? '+' : r < 0 ? '−' : '') + Math.abs(r) + '%'; };

const [D, geo, coast] = await Promise.all([unpack(), fetch('regions.json').then(r => r.json()), fetch('coast.json').then(r => r.json())])
  .catch(e => { $('#wait').textContent = 'The page did not load fully. Reload to try again.'; throw e; });
const reg = geo, nR = reg.length, total = reg.reduce((s, r) => s + r.area * r.normal, 0);
const isSea = new Uint8Array(N); for (let c = 0; c < N; c++) isSea[c] = D.land[c] < .75 ? 1 : 0;

/* ------------------------------------------------ the ocean and the instant answer */
const ocean = new Float32Array(N);
let brush = 1, pacificLocked = false, dare = null, chosenYear = null, seed = 1 + Math.floor(Math.random() * 1e6);
function answer(a) {                                   // rain in each region as a share of normal
  const r = new Float32Array(nR).fill(1), K = D.kernel, cells = D.kernel_cells, m = cells.length;
  for (let k = 0; k < m; k++) { const v = a[cells[k]]; if (v) for (let q = 0; q < nR; q++) r[q] += v * K[q * m + k]; }
  for (let q = 0; q < nR; q++) r[q] = clamp(r[q], .15, 2.2);
  return r;
}
const allIndia = r => 100 * (reg.reduce((s, g, q) => s + g.area * g.normal * r[q], 0) / total - 1);
let expect = answer(ocean), expectAll = 0;
const words = p => p < -10 ? 'a failed monsoon' : p < -4 ? 'less rain than normal' : p <= 4 ? 'a normal monsoon' : p <= 10 ? 'more rain than normal' : 'a drenching monsoon';

/* ------------------------------------------------ canvases */
let near, wide;
try { near = new Painter($('#sky'), true, coast, reg); wide = new Painter($('#sea'), false, coast, reg); }
catch (e) { $('#wait').textContent = 'This page needs WebGL 2. Try a newer browser.'; throw e; }
await new Promise(ok => { const im = new Image(); im.onload = () => { near.upload('relief', im); wide.upload('relief', im); ok(); }; im.onerror = ok; im.src = 'relief.png'; });
let dpr = Math.min(devicePixelRatio || 1, 1.6);
const fx = $('#wind').getContext('2d'), sfx = $('#seafx').getContext('2d'), pc = $('#pearls').getContext('2d');
function fit() {
  const a = $('#picture').getBoundingClientRect(), b = $('#ocean').getBoundingClientRect(), c = $('#string').getBoundingClientRect(), tall = a.width < 700;
  near.frame(a.width, a.height, dpr, tall ? { lon: 80, lat: 1, latSpan: 38, squash: .95, anchor: .5 } : { lon: 80, lat: -2.5, latSpan: 41, squash: .95, anchor: .57 });
  wide.frame(b.width, b.height, Math.min(dpr, 1.5), seaView);
  for (const [x, r] of [[fx, a], [sfx, b], [pc, c]]) { const d = Math.min(devicePixelRatio || 1, 2); x.canvas.width = r.width * d; x.canvas.height = r.height * d; x.setTransform(d, 0, 0, d, 0, 0); x.w = r.width; x.h = r.height; }
  near.grid('sst', ocean); wide.grid('sst', ocean); near.wet(wetNow()); drawString();
}

/* ------------------------------------------------ the season being simulated */
let frames = [], play = 0, seasonId = 0, live = null, done = false, pearls = [], doneAt = 0;
const zero = new Float32Array(4 * N);
const ends = [30, 61, 92, 122];
function normalSoFar(q, day) { let s = 0, a = 0; for (let m = 0; m < 4; m++) { const d = Math.min(day, ends[m]) - a; if (d <= 0) break; s += d * D.control[m * nR + q]; a = ends[m]; } return s; }
function regionRain(season, q) { const c = D.weights_cells[q], w = D.weights[q]; let s = 0; for (let k = 0; k < c.length; k++) s += season[c[k]] * w[k]; return s; }
function rolled(h) {                                   // this run's rain so far, as a share of normal so far
  const f = frames[h - 1], day = h / 2;
  // The engine's rain swings about twice as hard as real rain, so departures are scaled by one fixed number.
  return reg.map((_, q) => clamp(1 + D.damp * ((regionRain(f.season, q) * day + 60) / (normalSoFar(q, day) + 60) - 1), .1, 2.2));
}
const base = reg.map(r => .84 * (1 - Math.exp(-r.normal / 640)));
function wetNow() {
  const h = Math.floor(play), r = h > 0 && frames[h - 1] ? rolled(h) : expect, day = h / 2;
  return reg.map((g, q) => {
    const p = h ? normalSoFar(q, day) / normalSoFar(q, 122) : 0, x = done ? r[q] * .5 + expect[q] * .5 : r[q];
    return clamp(p * (base[q] + 1.25 * (x - 1)), 0, 1) + .03;
  });
}
const worker = new Worker('worker.js', { type: 'module' });
let ready = false;
worker.onmessage = ({ data: m }) => {
  if (m.ready) { ready = true; begin(); return; }
  if (m.failed) { toast('The live simulation could not start. The instant answer still works.'); return; }
  if (m.id !== seasonId) return;
  if (m.broke) { seed++; begin(); return; }
  frames.push(m);
};
function begin() {
  if (!ready) return;
  frames = []; play = 0; done = false; seasonId++; lastH = -1;
  worker.postMessage({ anomaly: ocean, seed, id: seasonId });
  $('#date').hidden = false;
}
let settle; const later = () => { clearTimeout(settle); settle = setTimeout(begin, 550); };
const DAY0 = Date.UTC(2026, 5, 1); let lastH = -1;
const monthDay = d => new Date(DAY0 + d * 864e5).toLocaleDateString('en-GB', { day: 'numeric', month: 'long', timeZone: 'UTC' });

/* ------------------------------------------------ changing the ocean */
function changed(run = true) {
  near.grid('sst', ocean); wide.grid('sst', ocean);
  expect = answer(ocean); expectAll = allIndia(expect);
  $('#title').classList.add('gone'); $('#verdict').hidden = false;
  shown.to = expectAll; $('#word').textContent = words(expectAll);
  drawString(); if (run) later();
}
const shown = { v: 0, vel: 0, to: 0 };
function dab(lon, lat, rad, amt) {
  for (let j = 0; j < H; j++) { const dy = (latOf(j) - lat) / rad; if (Math.abs(dy) > 2.6 || Math.abs(latOf(j)) > 34) continue;
    for (let i = 8; i < 78; i++) { const c = j * W + i, lo = lonOf(i); if (!isSea[c] || (pacificLocked && lo > 135)) continue;
      const dx = (lo - lon) / (rad * 1.35), g = Math.exp(-(dx * dx + dy * dy)); ocean[c] = clamp(ocean[c] + amt * g, -4, 4); } }
}
function painting(el, P, rad) {
  let on = null, t0 = 0;
  const tick = t => { if (!on) return; const dt = Math.min(.05, (t - t0) / 1000); t0 = t; const [lo, la] = P.geo(on.x, on.y); dab(lo, la, rad, brush * dt * 5); changed(false); requestAnimationFrame(tick); };
  const pos = e => { const r = el.getBoundingClientRect(); return { x: e.clientX - r.left, y: e.clientY - r.top }; };
  el.addEventListener('pointerdown', e => {
    const p = pos(e), [lo, la] = P.geo(p.x, p.y);
    if (P === near) { const q = regionAt(p); if (q >= 0) { showTag(q); return; } if (!isSea[cellAt(lo, la)]) return; el.style.touchAction = 'none'; }
    on = p; chosenYear = null; pickMood(-1); markYear(); clearUrl(); el.setPointerCapture(e.pointerId); t0 = performance.now(); hideTag(); requestAnimationFrame(tick); if (e.pointerType === 'mouse') e.preventDefault();
  });
  el.addEventListener('pointermove', e => { const p = pos(e); hover = P === wide ? p : null; if (on) on = p; });
  const up = () => { if (!on) return; on = null; pearls = []; changed(); checkDare(); };
  el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up); el.addEventListener('pointerleave', () => hover = null);
}
let hover = null;
const cellAt = (lo, la) => clamp(Math.round((la + 87.16) / 3.709), 0, 47) * W + ((Math.round(lo / 3.75) + 96) % 96);
const hitC = document.createElement('canvas').getContext('2d');
function regionAt(p) { const [lo, la] = near.geo(p.x, p.y); return near.paths.findIndex(q => hitC.isPointInPath(q, lo, la)); }
function showTag(q) { const [x, y] = near.at(...reg[q].at); const t = $('#tag'); t.innerHTML = '<b></b>'; t.firstChild.textContent = signed(100 * (expect[q] - 1)); t.append(reg[q].name); t.style.left = clamp(x, 95, near.w - 95) + 'px'; t.style.top = Math.max(70, y) + 'px'; t.hidden = false; clearTimeout(t.t); t.t = setTimeout(hideTag, 3500); }
const hideTag = () => $('#tag').hidden = true;
function setOcean(f, run = true) { ocean.set(f); pearls = []; changed(run); }
function yearOcean(y) {
  const k = D.years.indexOf(y), a = new Float32Array(N), [i0, i1, j0, j1] = D.window, w = i1 - i0, n = w * (j1 - j0);
  for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) a[j * W + i] = D.year_sst[k * n + (j - j0) * w + i - i0];
  return a;
}

/* ------------------------------------------------ ready-made oceans, dares, real years */
const moods = [['Calm', () => new Float32Array(N)], ...D.moods.map(([n, y]) => [n, () => yearOcean(y).map(v => clamp(v * 1.5, -4, 4))])];
const seaView = { lon: 34, lonSpan: 256, lat: -31, latSpan: 64, anchor: 0 };
function mini(c, f) { wide.grid('sst', f); wide.draw(7); c.getContext('2d').drawImage(wide.canvas, 0, 0, c.width, c.height); }
wide.frame(1088, 288, 1, seaView);
moods.forEach(([name, f], k) => { const b = document.createElement('button'), c = document.createElement('canvas'); c.width = 312; c.height = 90; mini(c, f()); b.append(c, name); b.dataset.touch = ''; b.setAttribute('aria-pressed', 'false'); b.onclick = () => { endDare(); chosenYear = null; markYear(); clearUrl(); setOcean(f()); pickMood(k); }; $('#moods').append(b); });
const pickMood = k => [...$('#moods').children].forEach((b, i) => b.setAttribute('aria-pressed', i === k));
document.querySelectorAll('[data-brush]').forEach(b => b.onclick = () => { brush = +b.dataset.brush; document.querySelectorAll('[data-brush]').forEach(x => x.setAttribute('aria-checked', x === b)); });
$('#roll').onclick = () => { seed++; begin(); };

const dares = D.dares.map(d => ({ ...d }));
const won = new Set((() => { try { return JSON.parse(localStorage.monsoonDares || '[]'); } catch { return []; } })());
dares.forEach((d, k) => { const b = document.createElement('button'); b.innerHTML = '<canvas width="640" height="400"></canvas><b></b>'; b.querySelector('b').textContent = d.say; b.classList.toggle('won', won.has(k)); d.el = b; b.onclick = () => { endDare(); dare = k; pacificLocked = !!d.locked; setOcean(d.year ? yearOcean(d.year) : new Float32Array(N)); pickMood(-1); chosenYear = null; markYear(); clearUrl(); scrollTo({ top: 0, behavior: calm ? 'auto' : 'smooth' }); toast(d.hint); }; $('#dares').append(b); });
function endDare() { dare = null; pacificLocked = false; }
function checkDare() { if (dare === null) return; const d = dares[dare]; if (d.below !== undefined ? expectAll <= d.below : expectAll >= d.above) { won.add(dare); try { localStorage.monsoonDares = JSON.stringify([...won]); } catch {} d.el.classList.add('won'); const s = $('#stamp'); s.textContent = d.cheer; s.hidden = false; s.style.animation = 'none'; s.offsetWidth; s.style.animation = ''; setTimeout(() => s.hidden = true, 2600); endDare(); } }
function dareArt() {                                    // little paintings made by the same brush
  const keep = ocean.slice();
  dares.forEach(d => {
    const o = d.art === 'nino' ? yearOcean(d.year) : new Float32Array(N); near.grid('sst', o); near.wet(base.map(b => d.art === 'dry' ? .02 : clamp(b + (d.art === 'wet' ? .3 : 0), 0, 1))); near.storm = 0; near.draw(3);
    const c = d.el.querySelector('canvas'), x = c.getContext('2d'), s = near.canvas.width / near.w, [cx, cy] = near.at(80, 22), w = Math.min(near.w, near.h * 1.6 * .84), h = w / 1.6;
    x.drawImage(near.canvas, clamp(cx - w / 2, 0, near.w - w) * s, clamp(cy - h / 2, 0, near.h - h) * s, w * s, h * s, 0, 0, 640, 400);
    if (d.art === 'nino') { const m = document.createElement('canvas'); m.width = 840; m.height = 224; mini(m, o); x.fillStyle = '#e3b657'; x.fillRect(16, 266, 424, 122); x.drawImage(m, 18, 268, 420, 118); }
  });
  near.grid('sst', keep);
}

function yearsChart() {
  const Y = D.years, w = 1480, h = 330, mid = 150, k = 5, step = w / Y.length, ns = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(ns, 'svg'); svg.setAttribute('viewBox', `0 0 ${w} ${h}`); svg.setAttribute('role', 'img'); svg.setAttribute('aria-label', 'Measured and simulated monsoon rain, 1950 to 2026');
  let s = `<line x1="0" x2="${w}" y1="${mid}" y2="${mid}" stroke="#e3b657" stroke-width="1.5"/>`;
  Y.forEach((y, i) => { const o = D.measured[i], m = D.machine[i], x = i * step, bw = step * .56;
    s += `<g data-y="${y}" tabindex="0" role="button" aria-label="${y}: measured ${signed(o)}, machine ${signed(m)}"><rect class="hit" x="${x}" y="0" width="${step}" height="${h}" fill="transparent"/><rect x="${x + (step - bw) / 2}" width="${bw}" y="${o > 0 ? mid - o * k : mid}" height="${Math.max(1, Math.abs(o) * k)}" fill="${o > 0 ? '#6aa84a' : '#dda15b'}"/><circle cx="${x + step / 2}" cy="${mid - m * k}" r="5.6" fill="#fdf7e8" stroke="#6d1228" stroke-width="2"/>${(y % 10 === 0 && y !== 2020) || y === 2026 ? `<text x="${i ? i > 74 ? w - 3 : x + step / 2 : 3}" y="${h - 8}" text-anchor="${i ? i > 74 ? 'end' : 'middle' : 'start'}">${y}</text>` : ''}</g>`; });
  svg.innerHTML = s; $('#years').append(svg); $('#years').scrollLeft = 1e5;
  const pick = e => { const g = e.target.closest('g[data-y]'); if (g) goYear(+g.dataset.y, true); };
  svg.addEventListener('click', pick); svg.addEventListener('keydown', e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(e); } });
  $('#score').textContent = D.score_line;
}
function fingerprints() {                              // which seas go with wet and dry years: measured, then simulated
  const [i0, i1, j0, j1] = D.window, w = i1 - i0, n = w * (j1 - j0);
  ['measured rain', 'this machine'].forEach((t, k) => {
    const f = new Float32Array(N), c = document.createElement('canvas'), fig = document.createElement('figure'), cap = document.createElement('figcaption');
    for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) f[j * W + i] = -5.2 * D.finger[k * n + (j - j0) * w + i - i0];
    c.width = 1088; c.height = 288; mini(c, f); cap.textContent = t; fig.append(c, cap); $('#finger').append(fig);
  });
}
const markYear = () => document.querySelectorAll('.years g').forEach(g => g.classList.toggle('on', +g.dataset.y === chosenYear));
function goYear(y, scroll) { const i = D.years.indexOf(y); if (i < 0) return; endDare(); pickMood(-1); setOcean(yearOcean(y)); chosenYear = y; markYear(); history.replaceState(null, '', '#' + y); if (scroll) scrollTo({ top: 0, behavior: calm ? 'auto' : 'smooth' }); toast(`${y}: India measured ${signed(D.measured[i])}`); drawString(); }

/* ------------------------------------------------ pearls: every roll of the weather */
const px = p => pc.w / 2 + clamp(p, -42, 42) / 42 * (pc.w / 2 - 24);
function drawString() {
  if (!pc.w) return; const y = pc.h / 2 + 2; pc.clearRect(0, 0, pc.w, pc.h);
  pc.strokeStyle = '#e3b657'; pc.lineWidth = 1.6; pc.beginPath(); pc.moveTo(10, y); pc.lineTo(pc.w - 10, y); pc.stroke();
  pc.font = '700 13px Laila,serif'; pc.fillStyle = '#fdf7e8'; pc.textAlign = 'center';
  for (const t of pc.w < 560 ? [-30, -15, 0, 15, 30] : [-30, -20, -10, 0, 10, 20, 30]) { pc.fillRect(px(t) - .7, y - 5, 1.4, 10); pc.fillText(t ? signed(t) : 'normal', px(t), y + 19); }
  if (chosenYear) { const o = D.measured[D.years.indexOf(chosenYear)]; pc.fillStyle = o > 0 ? '#6aa84a' : '#dda15b'; pc.fillRect(px(o) - 5, y - 13, 10, 26); }
  pc.fillStyle = '#e3b657'; const e = px(shown.v); pc.beginPath(); pc.moveTo(e, y - 7); pc.lineTo(e - 8, y - 19); pc.lineTo(e + 8, y - 19); pc.fill();
  for (const p of pearls) { const Y = y - p.z; pc.beginPath(); pc.arc(px(p.v), Y, 7, 0, 7); pc.fillStyle = '#fdf7e8'; pc.fill(); pc.lineWidth = 1.5; pc.strokeStyle = '#6d1228'; pc.stroke(); }
}

/* ------------------------------------------------ wind */
let motes = [];
const sampleW = (f, o, lo, la) => { const x = ((lo / 3.75) % 96 + 96) % 96, y = clamp((la + 87.16) / 3.709, 0, 46.99), i = x | 0, j = y | 0, a = x - i, b = y - j, i2 = (i + 1) % 96, g = (q, p) => f[o + q * W + p]; return (g(j, i) * (1 - a) + g(j, i2) * a) * (1 - b) + (g(j + 1, i) * (1 - a) + g(j + 1, i2) * a) * b; };
function drawWind(dt, A, B, m) {
  fx.globalCompositeOperation = 'destination-out'; fx.fillStyle = `rgba(0,0,0,${1 - Math.pow(.045, dt)})`; fx.fillRect(0, 0, fx.w, fx.h); fx.globalCompositeOperation = 'source-over';
  const want = Math.round(clamp(fx.w * fx.h / 1700, 90, 420)); while (motes.length < want) motes.push({ x: Math.random() * fx.w, y: Math.random() * fx.h, l: Math.random() * 3 });
  fx.strokeStyle = '#f0cc74'; fx.lineCap = 'round';
  for (const bin of [1, 2]) { fx.lineWidth = bin * .95; fx.globalAlpha = .42 + bin * .2; fx.beginPath();
    for (const p of motes) { if ((p.b = p.b || 1 + (Math.random() < .3)) !== bin) continue; const [lo, la] = near.geo(p.x, p.y), u = sampleW(A, N, lo, la) * (1 - m) + sampleW(B, N, lo, la) * m, v = sampleW(A, 2 * N, lo, la) * (1 - m) + sampleW(B, 2 * N, lo, la) * m, s = 7.5 * dt;
      const nx = p.x + u * s, ny = p.y - v * s; fx.moveTo(p.x, p.y); fx.lineTo(nx, ny); p.x = nx; p.y = ny; p.l -= dt; if (p.l < 0 || nx < 0 || ny < 0 || nx > fx.w || ny > fx.h) { p.x = Math.random() * fx.w; p.y = Math.random() * fx.h; p.l = 1.4 + Math.random() * 2.6; } } fx.stroke(); }
  fx.globalAlpha = 1;
}
function drawSeaFx(t) {
  sfx.clearRect(0, 0, sfx.w, sfx.h);
  const ring = (x, y, r, a) => { sfx.beginPath(); sfx.arc(x, y, r, 0, 7); sfx.strokeStyle = `rgba(253,247,232,${a})`; sfx.lineWidth = 2.5; sfx.stroke(); };
  if (hover) ring(hover.x, hover.y, 9 / 64 * sfx.h, .9);
  else if (!$('#title').classList.contains('gone')) { const k = (t % 3.4) / 3.4, [x, y] = wide.at(205 + 45 * Math.sin(k * 6.283), 0); ring(x, y, 8 + 5 * Math.sin(t * 5), .9); }
  if (pacificLocked) { const [x] = wide.at(135, 0); sfx.fillStyle = '#17245a70'; sfx.fillRect(x, 0, sfx.w, sfx.h); sfx.fillStyle = '#fdf7e8'; sfx.font = '400 24px Rozha,serif'; sfx.textAlign = 'center'; sfx.fillText('El Niño, locked', (x + sfx.w) / 2, sfx.h / 2 + 8); }
}

/* ------------------------------------------------ the clock */
let last = performance.now(), slow = 0, visible = true, seaVisible = true, T = 0;
new IntersectionObserver(e => visible = e[0].isIntersecting).observe($('#picture'));
new IntersectionObserver(e => seaVisible = e[0].isIntersecting).observe($('#ocean'));
function step(now) {
  const dt = Math.min(.1, (now - last) / 1000); last = now; T += dt * (calm ? .15 : 1);
  if (dt > .036 && dpr > .75 && T > 3) { if (++slow > 25) { slow = 0; dpr = Math.max(.75, dpr * .8); fit(); } } else slow = Math.max(0, slow - 1);
  shown.vel += (90 * (shown.to - shown.v) - 13 * shown.vel) * dt; shown.v += shown.vel * dt; $('#pct').textContent = signed(shown.v);
  const end = 244;
  if (frames.length > 2 && !done) {
    const rate = frames.length >= end ? 17 : Math.min(17, (frames.length - play) * 3.5);   // glide at whatever pace this device can simulate
    play = Math.min(play + dt * rate, frames.length - .001, end);
    if (frames.length >= end && play >= end - .1) { play = end; done = true; doneAt = T; const r = rolled(end); pearls.push({ v: allIndia(r), z: 26, vz: 0 }); if (pearls.length > 40) pearls.shift(); }
    const h = Math.floor(play);
    if (h !== lastH) { lastH = h; if (visible) near.wet(wetNow()); $('#date').textContent = monthDay(Math.min(121, h / 2)); }
  }
  near.storm += ((done ? .22 : frames.length > 2 ? 1 : .0) - near.storm) * Math.min(1, dt * 1.6);
  const a = clamp(Math.floor(play), 0, Math.max(0, frames.length - 1)), b = Math.min(a + 1, Math.max(0, frames.length - 1)), A = frames[a]?.frame ?? zero, B = frames[b]?.frame ?? zero;
  if (visible) { if (A !== near.A) near.sky('now', near.A = A); if (B !== near.B) near.sky('next', near.B = B); near.mix = done ? 0 : play - Math.floor(play); near.draw(T); if (A !== zero) drawWind(calm ? dt * .3 : dt, A, B, near.mix); }
  if (seaVisible) { wide.draw(T); drawSeaFx(T); }
  let moving = Math.abs(shown.vel) > .02; for (const p of pearls) if (p.z > 0 || Math.abs(p.vz) > .5) { p.vz -= 420 * dt; p.z += p.vz * dt; if (p.z < 0) { p.z = 0; p.vz = p.vz < -50 ? -p.vz * .45 : 0; } moving = true; }
  if (moving) drawString();
  requestAnimationFrame(step);
}

/* ------------------------------------------------ sharing */
function code() { let s = ''; for (let j = 14; j < 33; j += 2) for (let i = 8; i < 78; i += 2) s += String.fromCharCode(128 + Math.round(clamp(ocean[j * W + i], -4, 4) * 30)); return btoa(s).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, ''); }
function decode(t) { const s = atob(t.replace(/-/g, '+').replace(/_/g, '/')), a = new Float32Array(N), g = (j, i) => (s.charCodeAt(clamp(j, 0, 9) * 35 + clamp(i, 0, 34)) - 128) / 30 || 0; if (s.length !== 350) return null; for (let j = 12; j < 35; j++) for (let i = 8; i < 78; i++) { const y = (j - 14) / 2, x = (i - 8) / 2, y0 = Math.floor(y), x0 = Math.floor(x), b = y - y0, c = x - x0; if (isSea[j * W + i]) a[j * W + i] = (g(y0, x0) * (1 - c) + g(y0, x0 + 1) * c) * (1 - b) + (g(y0 + 1, x0) * (1 - c) + g(y0 + 1, x0 + 1) * c) * b; } return a; }
const clearUrl = () => { if (location.hash) history.replaceState(null, '', location.pathname + location.search); };
function toast(t) { const e = $('#toast'); e.textContent = t; e.classList.add('on'); clearTimeout(e.t); e.t = setTimeout(() => e.classList.remove('on'), 3200); }
function picture() {
  const c = document.createElement('canvas'), x = c.getContext('2d'), w = c.width = 1600, m = 44, iw = w - 2 * m, ph = Math.round(iw * near.h / near.w), sh = Math.round(iw * wide.h / wide.w), h = c.height = ph + sh + 3 * m + 96;
  x.fillStyle = '#8a1c33'; x.fillRect(0, 0, w, h); x.fillStyle = '#e3b657'; for (const [y, k] of [[m, ph], [2 * m + ph, sh]]) x.fillRect(m - 5, y - 5, iw + 10, k + 10);
  near.wet(base.map((b, q) => clamp(b + 1.25 * (expect[q] - 1), 0, 1) + .03)); near.draw(T); x.drawImage(near.canvas, m, m, iw, ph); near.wet(wetNow()); x.drawImage($('#wind'), m, m, iw, ph); wide.draw(T); x.drawImage(wide.canvas, m, 2 * m + ph, iw, sh);
  x.fillStyle = '#fdf7e8'; x.font = `400 ${ph * .24}px Rozha,serif`; x.fillText(signed(expectAll), m + 40, m + ph - 74); x.font = '700 34px Laila,serif'; x.fillText((chosenYear ? chosenYear + ': ' : 'My ocean: ') + words(expectAll), m + 46, m + ph - 30);
  x.font = '700 27px Laila,serif'; x.fillText('Monsoon machine. Built by Amogh Sai Krishnan', m, h - 48); x.textAlign = 'right'; x.fillText('amogh-code.github.io/monsoon-machine', w - m, h - 48);
  return new Promise(ok => c.toBlob(ok, 'image/jpeg', .92));
}
$('#share').onclick = async () => {
  const url = location.origin + location.pathname + '#' + (chosenYear || 'p=' + code()), blob = await picture(), file = new File([blob], 'my-monsoon.jpg', { type: 'image/jpeg' });
  try { if (matchMedia('(pointer:coarse)').matches && navigator.canShare?.({ files: [file] })) { await navigator.share({ files: [file], text: 'I moved India’s monsoon. ' + url }); return; } } catch (e) { if (e.name === 'AbortError') return; }
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'my-monsoon.jpg'; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 9e3);
  try { await navigator.clipboard.writeText(url); toast('Picture saved, link copied'); } catch { history.replaceState(null, '', url); toast('Picture saved. The link is in the address bar'); }
};

/* ------------------------------------------------ go */
const para = (id, list) => list.forEach(t => { const p = document.createElement('p'); if (typeof t === 'string') p.textContent = t; else { const a = document.createElement('a'); a.href = t.url; a.textContent = t.source; a.rel = 'noopener'; p.append(a, '. ' + t.text); } $(id).append(p); });
fetch('project.json').then(r => r.json()).then(p => { para('#how', p.built); para('#limits', p.limits); para('#sources', p.research); }).catch(() => {});
await Promise.race([document.fonts.ready, new Promise(r => setTimeout(r, 1500))]);
fit(); wide.frame(1088, 288, 1, seaView); fingerprints(); dareArt(); fit(); near.wet(wetNow()); near.sky('now', zero); near.sky('next', zero); near.A = near.B = zero; yearsChart();
painting($('#picture'), near, 6.5); painting($('#ocean'), wide, 9);
let rs; addEventListener('resize', () => { clearTimeout(rs); rs = setTimeout(() => { const a = $('#picture').getBoundingClientRect(); if (Math.abs(a.width - near.w) > 1 || Math.abs(a.height - near.h) > 1) fit(); }, 150); });
$('#wait').classList.add('gone'); requestAnimationFrame(step);
const tag = location.hash.slice(1);
if (/^\d{4}$/.test(tag)) goYear(+tag); else if (tag.startsWith('p=')) { try { const o = decode(tag.slice(2)); if (o) setOcean(o); } catch {} }
window.machine = { get state() { return { expectAll, pearls: pearls.map(p => p.v), frames: frames.length, play, done, dpr, chosenYear, dare }; }, setOcean, yearOcean, answer, allIndia };
