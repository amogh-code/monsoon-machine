// Runs the shipped wasm with the shipped data for one season under Node and checks that the result is a believable June to September.
import fs from 'fs'; import path from 'path'; import assert from 'assert';
const docs = path.join(import.meta.dirname, '../../docs/');
globalThis.fetch = async u => ({ ok: true, status: 200, json: async () => JSON.parse(fs.readFileSync(docs + u)), arrayBuffer: async () => { const b = fs.readFileSync(docs + u); return b.buffer.slice(b.byteOffset, b.byteOffset + b.length); } });
const posts = []; globalThis.postMessage = m => posts.push(m);
const { unpack } = await import(docs + 'unpack.js'); await import(docs + 'worker.js');
while (!posts.some(p => p.ready || p.failed)) await new Promise(r => setTimeout(r, 20));
assert(posts[0].ready, JSON.stringify(posts[0])); posts.length = 0;
const D = await unpack(), t = Date.now();
const go = async (seed, a = new Float32Array(4608)) => { posts.length = 0; globalThis.onmessage({ data: { anomaly: a, seed, id: 1 } }); while (posts.length < 244 && !posts.some(p => p.broke)) await new Promise(r => setTimeout(r, 20)); assert.equal(posts.length, 244); return posts[243].season; };
const a = await go(1); console.log('season in', ((Date.now() - t) / 1000).toFixed(1), 's');
const b = await go(1), c = await go(2);
assert.deepEqual(a, b, 'same seed, same season'); assert.notDeepEqual(a, c, 'another seed, other weather');
let s = 0, w = 0; for (let j = 0; j < 48; j++) { const k = Math.cos((-87.16 + 3.709 * j) * Math.PI / 180); for (let i = 0; i < 96; i++) { s += k * a[j * 96 + i]; w += k; } }
console.log('world rain', (s / w).toFixed(2), 'mm a day'); assert(s / w > 2.3 && s / w < 3.6);
assert(a.every(x => Number.isFinite(x) && x >= -.5 && x < 80));
for (const heat of [4, -4]) { const f = new Float32Array(4608); for (let j = 15; j < 33; j++) for (let i = 8; i < 78; i++) if (D.land[j * 96 + i] < .75) f[j * 96 + i] = heat; await go(3, f); console.log('survives every sea at', heat, 'C'); }
console.log('ok'); process.exit(0);
