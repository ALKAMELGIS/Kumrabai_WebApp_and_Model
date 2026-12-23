/* Screening model in the browser. Same steps as model.py: weighted overlay, top-share selection, suitability classes, site selection, combined runs. */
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
      const r = rng(7); this.tie = Float64Array.from(c, () => r() * 1e-6); this.tmp = new Float64Array(this.m); this.pack = {}; this.pos = new Int32Array(this.n).fill(-1); c.forEach((i, k) => { this.pos[i] = k; });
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
    /* land a project can use: no forest, buildings, water or depressions deeper than 2 m */
    usable(dem) { const g = new Float64Array(this.n), L = this.L, d = L['depression_' + dem]; for (const i of this.cells) g[i] = L.ok[i] && L.v_lc[i] !== 10 && d[i] !== 1 ? 1 : 0; return g; }
    /* mean of a full-grid layer in every square of s x s cells; index = top-left cell */
    windows(g, s) { const { w, h } = this.M, W = w + 1, t = new Float64Array(W * (h + 1)), o = new Float64Array(this.n).fill(-1); for (let y = 0; y < h; y++) { let r = 0; for (let x = 0; x < w; x++) { r += g[y * w + x]; t[(y + 1) * W + x + 1] = t[y * W + x + 1] + r; } }
      for (let y = 0; y + s <= h; y++) for (let x = 0; x + s <= w; x++) o[y * w + x] = (t[(y + s) * W + x + s] - t[y * W + x + s] - t[(y + s) * W + x] + t[y * W + x]) / (s * s); return o; }
    grid2(I, u) { const g = new Float64Array(this.n); this.cells.forEach((i, k) => { g[i] = u ? I[k] * u[i] : I[k]; }); return g; }
    /* best squares that do not overlap */
    sites(I, u, s, count) { const { w } = this.M, ins = this.windows(this.grid2(new Float64Array(this.m).fill(1)), s), sc = this.windows(this.grid2(I, u), s), ok = new Uint8Array(this.n), out = []; for (let i = 0; i < this.n; i++) ok[i] = ins[i] >= this.M.minInside ? 1 : 0; const t = sc.map((x, i) => ok[i] ? x : -1);
      while (out.length < count) { let b = -1, at = -1; for (let i = 0; i < this.n; i++) if (t[i] > b) { b = t[i]; at = i; } if (b <= 0) break; const x = at % w, y = (at / w) | 0; out.push({ x, y, s, score: b, name: 'ABCDEFGHIJ'[out.length], ll: this.lonlat(x + s / 2, y + s / 2) }); for (let q = Math.max(0, y - s + 1); q < y + s; q++) for (let p = Math.max(0, x - s + 1); p < x + s; p++) if (q * w + p < this.n && p < w) t[q * w + p] = -1; } return out; }
    siteScore(I, u, c) { const { w } = this.M; let a = 0; for (let y = c.y; y < c.y + c.s; y++) for (let x = c.x; x < c.x + c.s; x++) { const i = y * w + x, k = this.pos[i]; if (k >= 0 && u[i]) a += I[k]; } return a / (c.s * c.s); }
    /* natural breaks (Fisher-Jenks on a histogram): k classes, k-1 limits */
    breaks(v, k, bins = 400) { let lo = Infinity, hi = -Infinity; for (const x of v) { if (x < lo) lo = x; if (x > hi) hi = x; } const st = (hi - lo) / bins, A = new Float64Array(bins + 1), B = A.slice(), C = A.slice(), h = new Float64Array(bins); for (const x of v) h[Math.min(bins - 1, (x - lo) / st | 0)]++; for (let i = 0; i < bins; i++) { const x = lo + (i + .5) * st; A[i + 1] = A[i] + h[i]; B[i + 1] = B[i] + h[i] * x; C[i + 1] = C[i] + h[i] * x * x; }
      const e = (i, j) => { const n = A[j] - A[i], q = B[j] - B[i]; return C[j] - C[i] - (n > 0 ? q * q / n : 0); }; let c = Float64Array.from(A, (_, j) => e(0, j)); const back = []; for (let q = 1; q < k; q++) { const n = new Float64Array(bins + 1), b = new Int32Array(bins + 1); for (let j = 1; j <= bins; j++) { let m = Infinity; for (let i = 0; i < j; i++) { const x = c[i] + e(i, j); if (x < m) { m = x; b[j] = i; } } n[j] = m; } c = n; back.push(b); } const out = []; let j = bins; for (const b of back.reverse()) { j = b[j]; out.unshift(lo + j * st); } return out; }
    /* pairwise matrix to weights (principal eigenvector) and consistency ratio */
    ahp(A) { const n = A.length; let w = new Array(n).fill(1 / n), l = n; for (let t = 0; t < 200; t++) { const q = A.map(r => r.reduce((a, x, j) => a + x * w[j], 0)); l = q.reduce((a, b) => a + b, 0); w = q.map(x => x / l); } return { w, lambda: l, cr: (l - n) / (n - 1) / 1.41 }; }
    /* o: {w, dems, share, spread, runs, seed, idw, siteHa}; returns a stepper so that the page can draw while it runs */
    start(o) {
      const r = rng(o.seed || 42), F = new Uint16Array(this.m), by = o.dems.map(() => new Uint16Array(this.m)), nd = o.dems.map(() => 0), I = new Float64Array(this.m), self = this; let done = 0;
      const s = Math.round(Math.sqrt(o.siteHa * 1e4) / this.M.cell), u = this.usable(o.dems[0]); this.index(o.dems[0], o.w, o.idw, I); const sites = this.sites(I, u, s, 5), first = sites.map(() => 0), demFirst = o.dems.map(() => sites.map(() => 0));
      return { F, by, nd, sites, first, demFirst, usable: u, get done() { return done; }, step(k) { for (; k > 0 && done < o.runs; k--, done++) {
        const d = Math.min(o.dems.length - 1, Math.floor(r() * o.dems.length)), w = {}; for (const c of self.M.order) w[c] = o.w[c] * (1 - o.spread + 2 * o.spread * r());
        self.index(o.dems[d], w, o.idw, I); const t = self.cut(I, o.share), b = by[d]; nd[d]++; for (let i = 0; i < self.m; i++) if (I[i] >= t) { F[i]++; b[i]++; }
        if (sites.length) { let m = -1, q = 0; sites.forEach((c, i) => { const x = self.siteScore(I, u, c); if (x > m) { m = x; q = i; } }); first[q]++; demFirst[d][q]++; } } return done >= o.runs; } };
    }
    classes(F, runs) { const c = new Uint8Array(this.m), a = this.M.robust * runs - 1e-9, b = this.M.low * runs - 1e-9; for (let i = 0; i < this.m; i++) c[i] = F[i] >= a ? 3 : F[i] >= b ? 2 : 1; return c; }
    lonlat(x, y) { const [a, b, c, d] = this.M.corners, u = x / this.M.w, v = y / this.M.h; return [0, 1].map(k => (a[k] * (1 - u) + b[k] * u) * (1 - v) + (c[k] * (1 - u) + d[k] * u) * v); }
    /* longitude, latitude to grid position (inverse of lonlat) */
    grid(lon, lat) { let x = this.M.w / 2, y = this.M.h / 2; for (let n = 0; n < 4; n++) { const p = this.lonlat(x, y), a = this.lonlat(x + 1, y), b = this.lonlat(x, y + 1), A = a[0] - p[0], B = b[0] - p[0], C = a[1] - p[1], D = b[1] - p[1], e = lon - p[0], f = lat - p[1], d = A * D - B * C; x += (e * D - B * f) / d; y += (A * f - e * C) / d; } return [x, y]; }
  }
  root.Screening = { unpack, Model, rng };
})(typeof window !== 'undefined' ? window : globalThis);
