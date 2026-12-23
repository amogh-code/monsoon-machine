// The atmosphere, off the main thread. Runs one June-to-September at a time.
import { unpack } from './unpack.js';
let e, data, run = 0;
const HALF_DAY = 24, N = 96 * 48;
const F = (p, n) => new Float32Array(e.memory.buffer, p, n);

async function boot() {
  const [wasm, d] = await Promise.all([
    fetch('monsoon.wasm').then(r => { if (!r.ok) throw new Error(r.status); return r.arrayBuffer(); }), unpack()]);
  data = d;
  e = (await WebAssembly.instantiate(wasm, {})).instance.exports;
  e._initialize?.();
  const bc = F(e.mm_boundary(), 62 * N), month = m => Math.min(5, Math.max(0, m - 4)); // May to October are stored
  bc.set(data.orography, 0); bc.set(data.land, N);
  ['albedo_land', 'albedo_sea', 'sst', 'soil_t', 'soil_w'].forEach((k, v) => {
    for (let m = 0; m < 12; m++) bc.set(data[k].subarray(month(m) * N, (month(m) + 1) * N), (2 + v * 12 + m) * N);
  });
  const S = 527 * 2 * 8, fix = F(e.mm_fix(), 48 * S);
  for (let m = 0; m < 12; m++) for (let v = 0; v < 3; v++) {
    const o = (month(m) * 3 + v) * S;
    fix.set(data.fix.subarray(o, o + S), (m * 4 + v) * S);
  }
  e.mm_init();
  postMessage({ ready: true });
}

function start(anomaly, seed) {
  const S = 527 * 2 * 8, k = seed % data.starts;
  for (let v = 0; v < 4; v++) F(e.mm_state(v), S).set(data.state.subarray((k * 4 + v) * S, (k * 4 + v + 1) * S));
  F(e.mm_state(4), 1054).set(data.state_ps.subarray(k * 1054, (k + 1) * 1054));
  F(e.mm_soil(), N).set(data.state_soil.subarray(k * N, (k + 1) * N));
  F(e.mm_anomaly(), N).set(anomaly);
  e.mm_begin(151, seed);                        // 1 June
}

async function season({ anomaly, seed, id }) {
  const me = ++run;
  start(anomaly, seed);
  for (let h = 1; h <= 244; h++) {              // 122 days in half-day frames
    if (!e.mm_run(HALF_DAY)) return postMessage({ id, broke: true });
    const frame = F(e.mm_frame(), 4 * N).slice(), season = F(e.mm_season(), N).slice();
    const s = 1 / e.mm_season_steps(); for (let i = 0; i < N; i++) season[i] *= s;
    postMessage({ id, h, frame, season }, [frame.buffer, season.buffer]);
    if (h % 2 === 0) await new Promise(r => { const c = new MessageChannel(); c.port1.onmessage = () => { c.port1.close(); r(); }; c.port2.postMessage(0); });
    if (me !== run) return;                     // the ocean changed: start over
  }
}
globalThis.onmessage = m => season(m.data);
boot().catch(err => postMessage({ failed: String(err) }));
