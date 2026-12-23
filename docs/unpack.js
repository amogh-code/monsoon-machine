// data.bin holds 16-bit and 8-bit numbers; data.json says how to scale them back.
let once;
export function unpack() { return once ??= load(); }
async function load() {
  const get = async (u, k) => { const r = await fetch(u); if (!r.ok) throw new Error(u + ' ' + r.status); return r[k](); };
  const [meta, bin] = await Promise.all([get('data.json', 'json'), get('data.bin', 'arrayBuffer')]);
  const out = { ...meta.plain };
  for (const { name, bits, at, n, scale, base } of meta.fields) {
    const raw = bits === 16 ? new Int16Array(bin, at, n) : new Int8Array(bin, at, n), f = new Float32Array(n);
    // "scale" has one entry per block, or per level for the eight-level spectral fields
    if (meta.levels.includes(name)) { const S = 527 * 2 * 8; for (let i = 0; i < n; i++) f[i] = raw[i] * scale[(Math.floor(i / S) * 8) + (i & 7)]; }
    else { const b = n / scale.length; for (let i = 0; i < n; i++) { const k = Math.floor(i / b); f[i] = raw[i] * scale[k] + (base ? base[k] : 0); } }
    out[name] = f;
  }
  return out;
}
