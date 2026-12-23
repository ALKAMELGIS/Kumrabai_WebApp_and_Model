/* Screening model in the browser. Same steps as model.py: weighted overlay, top-share selection, combined runs, blocks. */
(function (root) {
  'use strict';
  async function unpack(M) {
    const raw = Uint8Array.from(atob(M.gz), c => c.charCodeAt(0));
    const buf = new Uint8Array(await new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
    const n = M.w * M.h, L = {}; M.layers.forEach((k, i) => { L[k] = buf.subarray(i * n, (i + 1) * n); }); return L;
  }
  function rng(seed) { let a = seed >>> 0; return () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  /* value at rank k (0-based) of a Float64Array; reorders the array */
  function nth(a, k) { let l = 0, r = a.length - 1; while (l < r) { const p = a[(l + r) >> 1]; let i = l, j = r; while (i <= j) { while (a[i] < p) i++; while (a[j] > p) j--; if (i <= j) { const t = a[i]; a[i] = a[j]; a[j] = t; i++; j--; } } if (k <= j) r = j; else if (k >= i) l = i; else return a[k]; } return a[k]; }
  class Model {
    constructor(M, L) {
      this.M = M; this.L = L; this.n = M.w * M.h; const c = []; for (let i = 0; i < this.n; i++) if (L.in[i]) c.push(i); this.cells = Int32Array.from(c); this.m = c.length;
      const r = rng(7); this.tie = Float64Array.from(c, () => r() * 1e-6); this.tmp = new Float64Array(this.m); this.pack = {};
    }
    ha(count) { return count * this.M.cell ** 2 / 1e4; }
    score(k, dem, idw) { return this.L[this.M.own.includes(k) ? k + '_' + dem : k === 'lst' && idw ? 'lst_idw' : k]; }
    /* scores of the site cells only, as compact arrays */
    get(k, dem, idw) { const key = (this.M.own.includes(k) ? k + dem : k + (idw && k === 'lst' ? 'i' : '')); if (!this.pack[key]) { const s = this.score(k, dem, idw), ok = this.L.ok; this.pack[key] = Float64Array.from(this.cells, i => s[i] * ok[i]); } return this.pack[key]; }
    index(dem, w, idw, out) {
      out = out || new Float64Array(this.m); let t = 0; for (const k of this.M.order) t += w[k]; out.set(this.tie);
      for (const k of this.M.order) { const v = w[k] / t; if (!v) continue; const s = this.get(k, dem, idw); for (let i = 0; i < this.m; i++) out[i] += v * s[i]; } return out;
    }
    cut(I, share) { this.tmp.set(I); return nth(this.tmp, Math.max(0, Math.min(this.m - 1, Math.round((1 - share) * (this.m - 1))))); }
    /* o: {w, dems, share, spread, runs, seed, idw}; returns a stepper so that the page can draw while it runs */
    start(o) {
      const r = rng(o.seed || 42), F = new Uint16Array(this.m), by = o.dems.map(() => new Uint16Array(this.m)), nd = o.dems.map(() => 0), I = new Float64Array(this.m), self = this; let done = 0;
      return { F, by, nd, get done() { return done; }, step(k) { for (; k > 0 && done < o.runs; k--, done++) {
        const d = Math.min(o.dems.length - 1, Math.floor(r() * o.dems.length)), w = {}; for (const c of self.M.order) w[c] = o.w[c] * (1 - o.spread + 2 * o.spread * r());
        self.index(o.dems[d], w, o.idw, I); const t = self.cut(I, o.share), b = by[d]; nd[d]++; for (let i = 0; i < self.m; i++) if (I[i] >= t) { F[i]++; b[i]++; } } return done >= o.runs; } };
    }
    classes(F, runs) { const c = new Uint8Array(this.m), a = this.M.robust * runs - 1e-9, b = this.M.low * runs - 1e-9; for (let i = 0; i < this.m; i++) c[i] = F[i] >= a ? 3 : F[i] >= b ? 2 : 1; return c; }
    blocks(cls, minHa) {
      const { w, h } = this.M, g = new Uint8Array(this.n); this.cells.forEach((i, k) => { if (cls[k] === 3) g[i] = 1; });
      const X = [0, 1, -1, w, -w], er = new Uint8Array(this.n), op = new Uint8Array(this.n);
      for (let i = w; i < this.n - w; i++) { let v = 1; for (const d of X) if (!g[i + d]) { v = 0; break; } er[i] = v; }
      for (let i = w; i < this.n - w; i++) if (er[i]) for (const d of X) op[i + d] = 1;
      const lab = new Int32Array(this.n), out = []; let id = 0;
      for (let s = 0; s < this.n; s++) if (op[s] && !lab[s]) { id++; const q = [s]; lab[s] = id; for (let p = 0; p < q.length; p++) for (const d of [1, -1, w, -w, w + 1, w - 1, -w + 1, -w - 1]) { const j = q[p] + d; if (op[j] && !lab[j]) { lab[j] = id; q.push(j); } }
        const ha = this.ha(q.length); if (ha >= (minHa ?? this.M.minHa)) { q.sort((a, b) => a - b); const set = new Set(q); let best = -1, at = s;
          for (const i of q) { let R = 1, dm = Infinity; const x = i % w, y = (i / w) | 0; for (; R * R <= dm && R < 60; R++) for (let e = -R; e <= R; e++) for (const [dx, dy] of [[e, -R], [e, R], [-R, e], [R, e]]) if (!set.has((y + dy) * w + x + dx)) { const v = dx * dx + dy * dy; if (v < dm) dm = v; } if (dm > best) { best = dm; at = i; } }
          out.push({ ha, cells: q, at, ll: this.lonlat(at % w + .5, ((at / w) | 0) + .5) }); } }
      out.sort((a, b) => b.ha - a.ha); out.forEach((b, i) => { b.no = i + 1; }); return out;
    }
    lonlat(x, y) { const [a, b, c, d] = this.M.corners, u = x / this.M.w, v = y / this.M.h; return [0, 1].map(k => (a[k] * (1 - u) + b[k] * u) * (1 - v) + (c[k] * (1 - u) + d[k] * u) * v); }
    /* longitude, latitude to grid position (inverse of lonlat) */
    grid(lon, lat) { let x = this.M.w / 2, y = this.M.h / 2; for (let n = 0; n < 4; n++) { const p = this.lonlat(x, y), a = this.lonlat(x + 1, y), b = this.lonlat(x, y + 1), A = a[0] - p[0], B = b[0] - p[0], C = a[1] - p[1], D = b[1] - p[1], e = lon - p[0], f = lat - p[1], d = A * D - B * C; x += (e * D - B * f) / d; y += (A * f - e * C) / d; } return [x, y]; }
  }
  root.Screening = { unpack, Model, rng };
})(typeof window !== 'undefined' ? window : globalThis);
