/*!
 * l2d.js: zero-dependency browser + Node (>=18) client and Hybrid 2D Contact Workbench
 * for LIVIA Atlas L2DP v1 static HTTP Range packfiles.
 *
 * Protocol:
 *   l2d_index.bin   1,056-byte header (32-byte fixed header + 256 x uint32 bucket table)
 *                   + sorted 40-byte entries [+ optional 24-byte fence keys]
 *   l2d_pack.bin    concatenated L23Z blobs (zlib, RFC 1950)
 *
 * Decoding mirrors LIVIA python/lis.py:unpack_l2d2_1aa() bit for bit using float32 rounding.
 */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.L2D = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const HEADER_BYTES = 1056;
  const FENCE_KEY_BYTES = 24;
  const DIRECT_BUCKET_MAX_BYTES = 16384;
  const ENTRY_BYTES = 40;
  const FLAG_STORED_TRANSPOSED = 0x01;
  const f32 = Math.fround;

  // ---------------------------------------------------------------- SHA-256 (Web Crypto + pure-JS fallback)
  const K256 = new Uint32Array([
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
  ]);

  function sha256PureJs(bytes) {
    const len = bytes.length, bitLenHi = Math.floor(len / 0x20000000), bitLenLo = (len << 3) >>> 0;
    const padded = new Uint8Array(((len + 9 + 63) >> 6) << 6);
    padded.set(bytes); padded[len] = 0x80;
    const dv = new DataView(padded.buffer);
    dv.setUint32(padded.length - 8, bitLenHi, false); dv.setUint32(padded.length - 4, bitLenLo, false);
    const H = new Uint32Array([0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19]);
    const W = new Uint32Array(64);
    for (let off = 0; off < padded.length; off += 64) {
      for (let t = 0; t < 16; t++) W[t] = dv.getUint32(off + 4 * t, false);
      for (let t = 16; t < 64; t++) {
        const a = W[t - 15], b = W[t - 2];
        const s0 = ((a >>> 7) | (a << 25)) ^ ((a >>> 18) | (a << 14)) ^ (a >>> 3);
        const s1 = ((b >>> 17) | (b << 15)) ^ ((b >>> 19) | (b << 13)) ^ (b >>> 10);
        W[t] = (W[t - 16] + s0 + W[t - 7] + s1) >>> 0;
      }
      let a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
      for (let t = 0; t < 64; t++) {
        const S1 = ((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7));
        const ch = (e & f) ^ (~e & g);
        const t1 = (h + S1 + ch + K256[t] + W[t]) >>> 0;
        const S0 = ((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10));
        const mj = (a & b) ^ (a & c) ^ (b & c);
        const t2 = (S0 + mj) >>> 0;
        h = g; g = f; f = e; e = (d + t1) >>> 0; d = c; c = b; b = a; a = (t1 + t2) >>> 0;
      }
      H[0] = (H[0] + a) >>> 0; H[1] = (H[1] + b) >>> 0; H[2] = (H[2] + c) >>> 0; H[3] = (H[3] + d) >>> 0;
      H[4] = (H[4] + e) >>> 0; H[5] = (H[5] + f) >>> 0; H[6] = (H[6] + g) >>> 0; H[7] = (H[7] + h) >>> 0;
    }
    const out = new Uint8Array(32), odv = new DataView(out.buffer);
    for (let i = 0; i < 8; i++) odv.setUint32(4 * i, H[i], false);
    return out;
  }

  const toHex = (u8) => Array.from(u8, (b) => b.toString(16).padStart(2, '0')).join('');
  const subtle = (typeof crypto !== 'undefined' && crypto && crypto.subtle) ? crypto.subtle : null;

  async function seqHash(seq, molType = 'protein', opts = {}) {
    const bytes = new TextEncoder().encode(`${molType}:${seq}`);
    let digest;
    if (subtle && !opts.forcePureJs) {
      try { digest = new Uint8Array(await subtle.digest('SHA-256', bytes)); } catch (_e) { digest = null; }
    }
    if (!digest) digest = sha256PureJs(bytes);
    return toHex(digest).slice(0, 24);
  }

  const hexToBytes = (hex) => {
    const u = new Uint8Array(hex.length >> 1);
    for (let i = 0; i < u.length; i++) u[i] = parseInt(hex.substr(2 * i, 2), 16);
    return u;
  };
  function cmpBytes(a, aOff, b, bOff, n) {
    for (let i = 0; i < n; i++) { const d = a[aOff + i] - b[bOff + i]; if (d) return d; }
    return 0;
  }

  // ---------------------------------------------------------------- Persistent IndexedDB LRU cache (cross-browser safe)
  const _L2dIdb = (() => {
    const DB_NAME = 'livia-atlas-l2d-v1', STORE = 'blobs', MAX_ENTRIES = 400, MAX_BYTES = 36 * 1024 * 1024, OPEN_MS = 350, READ_MS = 200;
    let dbP = null, failed = false, writes = 0;
    const open = () => {
      if (failed || typeof indexedDB === 'undefined') return Promise.resolve(null);
      if (dbP) return dbP;
      dbP = new Promise((resolve) => {
        let done = false;
        const fin = (v) => { if (!done) { done = true; resolve(v); } };
        const t = setTimeout(() => { failed = true; fin(null); }, OPEN_MS);
        try {
          const req = indexedDB.open(DB_NAME, 1);
          req.onupgradeneeded = () => { try { req.result.createObjectStore(STORE, { keyPath: 'k' }); } catch (_e) {} };
          req.onsuccess = () => { clearTimeout(t); fin(req.result); };
          req.onerror = () => { clearTimeout(t); failed = true; fin(null); };
          req.onblocked = () => { clearTimeout(t); failed = true; fin(null); };
        } catch (_e) { clearTimeout(t); failed = true; fin(null); }
      });
      return dbP;
    };
    const get = async (key) => {
      try {
        const db = await open(); if (!db) return null;
        return await new Promise((resolve) => {
          let done = false;
          const fin = (v) => { if (!done) { done = true; resolve(v); } };
          const t = setTimeout(() => fin(null), READ_MS);
          try {
            const req = db.transaction(STORE, 'readonly').objectStore(STORE).get(key);
            req.onsuccess = () => { clearTimeout(t); const r = req.result; fin(r && r.v instanceof Uint8Array ? r.v : (r && r.v instanceof ArrayBuffer ? new Uint8Array(r.v) : null)); };
            req.onerror = () => { clearTimeout(t); fin(null); };
          } catch (_e) { clearTimeout(t); fin(null); }
        });
      } catch (_e) { return null; }
    };
    const prune = (db) => {
      try {
        const st = db.transaction(STORE, 'readwrite').objectStore(STORE);
        const rq = st.getAll();
        rq.onsuccess = () => {
          try {
            const all = rq.result || [];
            let bytes = 0; for (const x of all) bytes += (x && x.bytes) || 0;
            if (all.length <= MAX_ENTRIES && bytes <= MAX_BYTES) return;
            all.sort((a, b) => (a.ts || 0) - (b.ts || 0));
            let left = all.length;
            for (const x of all) {
              if (left <= MAX_ENTRIES * 0.8 && bytes <= MAX_BYTES * 0.8) break;
              st.delete(x.k);
              left--; bytes -= (x && x.bytes) || 0;
            }
          } catch (_e) {}
        };
      } catch (_e) {}
    };
    const put = (key, u8) => {
      if (failed || !u8 || !u8.byteLength || u8.byteLength > 4 * 1024 * 1024) return;
      open().then((db) => {
        if (!db) return;
        try {
          const copy = u8.slice();
          db.transaction(STORE, 'readwrite').objectStore(STORE).put({ k: key, ts: Date.now(), bytes: copy.byteLength, v: copy });
          if (++writes % 24 === 0) prune(db);
        } catch (_e) {}
      }).catch(() => {});
    };
    const clear = () => {
      open().then((db) => {
        if (!db) return;
        try { db.transaction(STORE, 'readwrite').objectStore(STORE).clear(); } catch (_e) {}
      }).catch(() => {});
    };
    return { get, put, clear };
  })();

  // ---------------------------------------------------------------- HTTP Range layer
  const stats = { requests: [], bytes: 0, reset() { this.requests.length = 0; this.bytes = 0; } };

  async function rangeRead(url, start, length, opts = {}) {
    const fetchFn = opts.fetch || fetch;
    const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
    const end = start + length - 1;
    const ck = `${url}|${start}-${end}`;
    if (!opts.noCache && !opts.fetch) {
      const hit = await _L2dIdb.get(ck);
      if (hit && hit.length === length) {
        const ms = (typeof performance !== 'undefined' ? performance : Date).now() - t0;
        const rec = { url, start, end, bytes: hit.length, status: 206, cached: true, ms: Math.round(ms * 10) / 10, contentRange: null };
        stats.requests.push(rec);
        if (typeof opts.onRequest === 'function') opts.onRequest(rec);
        return hit;
      }
    }
    const res = await fetchFn(url, { headers: { Range: `bytes=${start}-${end}` }, cache: 'no-store', signal: opts.signal });
    if (res.status !== 206) {
      try { if (res.body && typeof res.body.cancel === 'function') Promise.resolve(res.body.cancel()).catch(() => {}); } catch (_e) {}
      throw Object.assign(new Error(`L2D: expected HTTP 206 for ${url} bytes=${start}-${end}, got ${res.status}`), { status: res.status });
    }
    const buf = new Uint8Array(await res.arrayBuffer());
    if (buf.length !== length) throw new Error(`L2D: short Range read on ${url} (${buf.length} of ${length} bytes)`);
    if (!opts.noCache && !opts.fetch) _L2dIdb.put(ck, buf);
    const ms = (typeof performance !== 'undefined' ? performance : Date).now() - t0;
    const rec = { url, start, end, bytes: buf.length, status: res.status, ms: Math.round(ms * 10) / 10, contentRange: res.headers.get('Content-Range') };
    stats.requests.push(rec); stats.bytes += buf.length;
    if (typeof opts.onRequest === 'function') opts.onRequest(rec);
    return buf;
  }

  const joinUrl = (base, file) => (base.endsWith('/') ? base : base + '/') + file;
  const urlsOf = (base) => (typeof base === 'string'
    ? { key: base, index: joinUrl(base, 'l2d_index.bin'), pack: joinUrl(base, 'l2d_pack.bin') }
    : { key: base.index, index: base.index, pack: base.pack });
  const HEADERS = new Map();
  const BUCKETS = new Map();
  const lru = (key, make) => {
    if (!BUCKETS.has(key)) {
      const p = make();
      p.catch(() => BUCKETS.delete(key));
      BUCKETS.set(key, p);
      if (BUCKETS.size > 1024) BUCKETS.delete(BUCKETS.keys().next().value);
    }
    return BUCKETS.get(key);
  };

  function readHeader(baseUrl, opts = {}) {
    const hk = urlsOf(baseUrl).key;
    if (!HEADERS.has(hk)) {
      const p = rangeRead(urlsOf(baseUrl).index, 0, HEADER_BYTES, opts).then((u8) => {
        const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
        const magic = String.fromCharCode(u8[0], u8[1], u8[2], u8[3]);
        if (magic !== 'L2DI') throw new Error(`L2D: bad index magic ${JSON.stringify(magic)}`);
        const version = dv.getUint16(4, true), entryBytes = dv.getUint16(6, true);
        if (version !== 1 || entryBytes !== ENTRY_BYTES) throw new Error(`L2D: unsupported index v${version} / entry ${entryBytes} B`);
        const nPairs = dv.getUint32(8, true), bucketOff = dv.getUint32(20, true);
        const buckets = new Uint32Array(257);
        for (let b = 0; b < 256; b++) buckets[b] = dv.getUint32(bucketOff + 4 * b, true);
        buckets[256] = nPairs;
        return {
          magic, version, entryBytes, nPairs,
          paeCutoff: dv.getUint16(12, true) / 100, cbCutoff: dv.getUint16(14, true) / 100,
          flags: dv.getUint16(16, true), fenceShift: dv.getUint16(18, true), bucketOffset: bucketOff,
          fenceOffset: HEADER_BYTES + nPairs * ENTRY_BYTES,
          packBytes: Number(dv.getBigUint64(24, true)), buckets,
        };
      });
      p.catch(() => HEADERS.delete(hk));
      HEADERS.set(hk, p);
    }
    return HEADERS.get(hk);
  }

  const idxUrl = (baseUrl) => urlsOf(baseUrl).index;
  const readEntries = (baseUrl, lo, hi, opts) => lru(`${urlsOf(baseUrl).key}|e${lo}-${hi}`, () => (
    hi > lo ? rangeRead(idxUrl(baseUrl), HEADER_BYTES + lo * ENTRY_BYTES, (hi - lo) * ENTRY_BYTES, opts) : Promise.resolve(new Uint8Array(0))
  ));

  async function locatePage(baseUrl, hdr, key, opts) {
    const b = key[0];
    let lo = hdr.buckets[b], hi = hdr.buckets[b + 1];
    if (hi <= lo) return { lo, hi, bytes: new Uint8Array(0), usedFence: false };
    const strategy = opts.strategy || 'auto';
    const useFence = hdr.fenceShift > 0 && (strategy === 'fence' || (strategy === 'auto' && (hi - lo) * ENTRY_BYTES > DIRECT_BUCKET_MAX_BYTES));
    if (useFence) {
      const S = 2 ** hdr.fenceShift, f0 = Math.ceil(lo / S), f1 = Math.ceil(hi / S);
      let pLo = lo, pHi = hi;
      if (f1 > f0) {
        const fence = await lru(`${urlsOf(baseUrl).key}|f${f0}-${f1}`, () => rangeRead(idxUrl(baseUrl), hdr.fenceOffset + f0 * FENCE_KEY_BYTES, (f1 - f0) * FENCE_KEY_BYTES, opts));
        let a = 0, z = f1 - f0 - 1, best = -1;
        while (a <= z) {
          const mid = (a + z) >> 1;
          if (cmpBytes(fence, mid * FENCE_KEY_BYTES, key, 0, FENCE_KEY_BYTES) <= 0) { best = mid; a = mid + 1; }
          else z = mid - 1;
        }
        if (best < 0) { pLo = lo; pHi = Math.min(hi, f0 * S); }
        else { pLo = (f0 + best) * S; pHi = Math.min(hi, (f0 + best + 1) * S); }
      }
      lo = pLo; hi = pHi;
    }
    return { lo, hi, bytes: await readEntries(baseUrl, lo, hi, opts), usedFence: useFence };
  }

  async function findEntry(baseUrl, hashA, hashB, opts = {}) {
    const a = hashA.toLowerCase(), b = hashB.toLowerCase();
    const querySwapped = a > b;
    const h1 = hexToBytes(querySwapped ? b : a), h2 = hexToBytes(querySwapped ? a : b);
    const hdr = await readHeader(baseUrl, opts);
    const key = new Uint8Array(24); key.set(h1, 0); key.set(h2, 12);
    const page = await locatePage(baseUrl, hdr, key, opts), bucket = page.bytes;
    let lo = 0, hi = bucket.length / ENTRY_BYTES - 1;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1, off = mid * ENTRY_BYTES;
      let c = cmpBytes(bucket, off, h1, 0, 12);
      if (!c) c = cmpBytes(bucket, off + 12, h2, 0, 12);
      if (!c) {
        const dv = new DataView(bucket.buffer, bucket.byteOffset + off, ENTRY_BYTES);
        const flags = dv.getUint8(38);
        return {
          header: hdr,
          offset: Number(dv.getBigUint64(24, true)), length: dv.getUint32(32, true),
          nContacts: dv.getUint16(36, true), flags, bestIlis: dv.getUint8(39) / 255,
          storedTransposed: !!(flags & FLAG_STORED_TRANSPOSED), querySwapped, usedFence: page.usedFence, entryIndex: page.lo + mid,
          transpose: !!(flags & FLAG_STORED_TRANSPOSED) !== querySwapped,
        };
      }
      if (c < 0) lo = mid + 1; else hi = mid - 1;
    }
    return null;
  }

  // ---------------------------------------------------------------- Decoding
  async function inflateZlib(u8) {
    if (typeof DecompressionStream !== 'undefined') {
      const ds = new DecompressionStream('deflate');
      const stream = new Blob([u8]).stream().pipeThrough(ds);
      return new Uint8Array(await new Response(stream).arrayBuffer());
    }
    if (typeof require === 'function') return new Uint8Array(require('zlib').inflateSync(u8));
    throw new Error('L2D: no DecompressionStream available to inflate L23Z blobs');
  }

  function emptyDecoded(paeCutoff) {
    const I = () => new Int32Array(0), F = () => new Float32Array(0);
    return { n: 0, paeCutoff, transposed: false, res_i: I(), res_j: I(), rank_mask: I(), n_ranks: I(), clis: F(), clis_ij: F(), clis_ji: F(), pae: F(), pae_ij: F(), pae_ji: F(), plddt_i: F(), plddt_j: F() };
  }

  async function decodeBlob(u8, paeCutoff = 12, transpose = false) {
    if (!(u8 instanceof Uint8Array)) u8 = new Uint8Array(u8);
    if (u8.length < 8) return emptyDecoded(paeCutoff);
    const magic = String.fromCharCode(u8[0], u8[1], u8[2], u8[3]);
    const n = new DataView(u8.buffer, u8.byteOffset + 4, 4).getUint32(0, true);
    if (magic !== 'L23Z' && magic !== 'L22Z') throw new Error(`L2D: unsupported blob magic ${JSON.stringify(magic)} (packs must be L23Z)`);
    const raw = await inflateZlib(u8.subarray(8));
    return decodeRaw(raw, n, magic, paeCutoff, transpose);
  }

  function decodeRaw(raw, n, magic = 'L23Z', paeCutoff = 12, transpose = false) {
    const bidir = magic === 'L23Z' || magic === 'L23S';
    const expected = (bidir ? 9 : 8) * n;
    if (raw.length !== expected) throw new Error(`L2D: payload is ${raw.length} bytes, expected ${expected} for n=${n}`);
    const dv = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
    const res_i = new Int32Array(n), res_j = new Int32Array(n);
    let ci = 0, cj = 0;
    const djOff = 2 * n;
    for (let k = 0; k < n; k++) {
      const di = dv.getUint16(2 * k, true), dj = dv.getInt16(djOff + 2 * k, true);
      ci += di;
      cj = (k === 0 || di !== 0) ? dj : cj + dj;
      res_i[k] = ci; res_j[k] = cj;
    }
    let off = 4 * n;
    const rm = raw.subarray(off, off + n); off += n;
    const cqij = raw.subarray(off, off + n); off += n;
    let cqji = cqij;
    if (bidir) { cqji = raw.subarray(off, off + n); off += n; }
    const pi = raw.subarray(off, off + n); off += n;
    const pj = raw.subarray(off, off + n);

    const rank_mask = new Int32Array(n), n_ranks = new Int32Array(n);
    const clis_ij = new Float32Array(n), clis_ji = new Float32Array(n), clis = new Float32Array(n);
    const pae_ij = new Float32Array(n), pae_ji = new Float32Array(n), pae = new Float32Array(n);
    const plddt_i = new Float32Array(n), plddt_j = new Float32Array(n);
    const pc = f32(paeCutoff), half = f32(0.5), one = f32(1), d255 = f32(255);
    for (let k = 0; k < n; k++) {
      const m = rm[k];
      rank_mask[k] = m;
      n_ranks[k] = (m & 1) + ((m >> 1) & 1) + ((m >> 2) & 1) + ((m >> 3) & 1) + ((m >> 4) & 1);
      const a = f32(cqij[k] / d255), b = f32(cqji[k] / d255);
      clis_ij[k] = a; clis_ji[k] = b;
      clis[k] = f32(half * f32(a + b));
      const pa = f32(pc * f32(one - a)), pb = f32(pc * f32(one - b));
      pae_ij[k] = pa; pae_ji[k] = pb;
      pae[k] = f32(half * f32(pa + pb));
      plddt_i[k] = pi[k]; plddt_j[k] = pj[k];
    }
    const d = { n, paeCutoff, transposed: false, res_i, res_j, rank_mask, n_ranks, clis, clis_ij, clis_ji, pae, pae_ij, pae_ji, plddt_i, plddt_j };
    return transpose ? transposeDecoded(d) : d;
  }

  function transposeDecoded(d) {
    const n = d.n, order = new Int32Array(n);
    for (let k = 0; k < n; k++) order[k] = k;
    const ri = d.res_j, rj = d.res_i;
    order.sort((x, y) => (ri[x] - ri[y]) || (rj[x] - rj[y]));
    const pick = (src, Ctor) => { const out = new Ctor(n); for (let k = 0; k < n; k++) out[k] = src[order[k]]; return out; };
    return {
      n, paeCutoff: d.paeCutoff, transposed: !d.transposed,
      res_i: pick(d.res_j, Int32Array), res_j: pick(d.res_i, Int32Array),
      rank_mask: pick(d.rank_mask, Int32Array), n_ranks: pick(d.n_ranks, Int32Array),
      clis: pick(d.clis, Float32Array), clis_ij: pick(d.clis_ji, Float32Array), clis_ji: pick(d.clis_ij, Float32Array),
      pae: pick(d.pae, Float32Array), pae_ij: pick(d.pae_ji, Float32Array), pae_ji: pick(d.pae_ij, Float32Array),
      plddt_i: pick(d.plddt_j, Float32Array), plddt_j: pick(d.plddt_i, Float32Array),
    };
  }

  async function fetchPairByHash(baseUrl, hashA, hashB, opts = {}) {
    const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
    const nReq0 = stats.requests.length;
    const ent = await findEntry(baseUrl, hashA, hashB, opts);
    if (!ent) return null;
    const blob = await rangeRead(urlsOf(baseUrl).pack, ent.offset, ent.length, opts);
    const paeCutoff = opts.paeCutoff != null ? opts.paeCutoff : ent.header.paeCutoff;
    const dec = await decodeBlob(blob, paeCutoff, ent.transpose);
    if (dec.n !== ent.nContacts && ent.nContacts !== 65535) throw new Error(`L2D: blob has ${dec.n} contacts, index says ${ent.nContacts}`);
    const reqs = stats.requests.slice(nReq0);
    dec.meta = {
      hashA: hashA.toLowerCase(), hashB: hashB.toLowerCase(), bestIlis: ent.bestIlis, nContacts: ent.nContacts,
      storedTransposed: ent.storedTransposed, querySwapped: ent.querySwapped, transposeApplied: ent.transpose,
      blobOffset: ent.offset, blobBytes: ent.length, paeCutoff, cbCutoff: ent.header.cbCutoff,
      nPairsInPack: ent.header.nPairs, usedFence: ent.usedFence, entryIndex: ent.entryIndex,
      requests: reqs, bytesFetched: reqs.reduce((s, r) => s + r.bytes, 0),
      ms: Math.round(((typeof performance !== 'undefined' ? performance : Date).now() - t0) * 10) / 10,
    };
    return dec;
  }

  async function fetchPairByHashWithFallback(primary, fallback, hashA, hashB, opts = {}) {
    try { return await fetchPairByHash(primary, hashA, hashB, opts); }
    catch (e) {
      if (!fallback) throw e;
      const d = await fetchPairByHash(fallback, hashA, hashB, opts);
      if (d) d.meta.servedBy = 'fallback';
      return d;
    }
  }

  async function fetchPair(baseUrl, seqA, seqB, opts = {}) {
    const mt = opts.molType || 'protein';
    const [ha, hb] = await Promise.all([seqHash(seqA, opts.molTypeA || mt), seqHash(seqB, opts.molTypeB || mt)]);
    const d = await fetchPairByHash(baseUrl, ha, hb, opts);
    if (d) { d.meta.lenA = seqA.length; d.meta.lenB = seqB.length; }
    return d;
  }

  async function fetchPairWithFallback(primary, fallback, seqA, seqB, opts = {}) {
    const mt = opts.molType || 'protein';
    const [ha, hb] = await Promise.all([seqHash(seqA, opts.molTypeA || mt), seqHash(seqB, opts.molTypeB || mt)]);
    const d = await fetchPairByHashWithFallback(primary, fallback, ha, hb, opts);
    if (d) { d.meta.lenA = seqA.length; d.meta.lenB = seqB.length; }
    return d;
  }

  // ---------------------------------------------------------------- Analysis helpers
  function filter(d, { minRanks = 1, maxPae = Infinity, rankBit = null, indices = null } = {}) {
    const src = indices || null, out = [];
    const N = src ? src.length : d.n;
    const bitMask = (rankBit != null && rankBit >= 1 && rankBit <= 5) ? (1 << (rankBit - 1)) : 0;
    for (let t = 0; t < N; t++) {
      const k = src ? src[t] : t;
      const rankOk = bitMask ? ((d.rank_mask[k] & bitMask) !== 0) : (d.n_ranks[k] >= minRanks);
      if (rankOk && d.pae[k] <= maxPae) out.push(k);
    }
    return Int32Array.from(out);
  }

  function detectPatches(d, gapTol = 12, opts = {}) {
    const idx = opts.indices ? Array.from(opts.indices) : Array.from({ length: d.n }, (_, k) => k);
    idx.sort((x, y) => (d.res_i[x] - d.res_i[y]) || (d.res_j[x] - d.res_j[y]) || (x - y));
    const m = idx.length, parent = new Int32Array(m);
    for (let t = 0; t < m; t++) parent[t] = t;
    const find = (x) => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
    for (let a = 0; a < m; a++) {
      const ia = d.res_i[idx[a]], ja = d.res_j[idx[a]];
      for (let b = a + 1; b < m; b++) {
        if (d.res_i[idx[b]] - ia > gapTol) break;
        if (Math.abs(d.res_j[idx[b]] - ja) <= gapTol) {
          const ra = find(a), rb = find(b);
          if (ra !== rb) parent[Math.max(ra, rb)] = Math.min(ra, rb);
        }
      }
    }
    const groups = new Map();
    for (let t = 0; t < m; t++) { const r = find(t); if (!groups.has(r)) groups.set(r, []); groups.get(r).push(idx[t]); }
    const minSize = opts.minSize || 1, patches = [], noise = [];
    for (const members of groups.values()) {
      if (members.length < minSize) { noise.push(...members); continue; }
      members.sort((x, y) => x - y);
      let minA = Infinity, maxA = -Infinity, minB = Infinity, maxB = -Infinity;
      let sc = 0, sp = 0, spij = 0, spji = 0, sa = 0, sb = 0, mr = 0, n5 = 0;
      const rankHist = [0, 0, 0, 0, 0, 0];
      const resA = new Set(), resB = new Set();
      for (const k of members) {
        const i = d.res_i[k], j = d.res_j[k];
        if (i < minA) minA = i; if (i > maxA) maxA = i; if (j < minB) minB = j; if (j > maxB) maxB = j;
        sc += d.clis[k]; sp += d.pae[k]; spij += d.pae_ij[k]; spji += d.pae_ji[k]; sa += d.plddt_i[k]; sb += d.plddt_j[k];
        const r = d.n_ranks[k]; rankHist[r]++; if (r > mr) mr = r; if (r === 5) n5++;
        resA.add(i); resB.add(j);
      }
      const c = members.length;
      patches.push({
        id: '', indices: Int32Array.from(members), nContacts: c,
        spanA: [minA, maxA], spanB: [minB, maxB], nResA: resA.size, nResB: resB.size,
        meanClis: sc / c, meanPae: sp / c, meanPaeAB: spij / c, meanPaeBA: spji / c,
        maxRanks: mr, consensusFrac: n5 / c, rankHist,
        meanPlddtA: sa / c, meanPlddtB: sb / c,
      });
    }
    patches.sort((p, q) => (q.nContacts - p.nContacts) || (p.meanPae - q.meanPae) || (p.spanA[0] - q.spanA[0]) || (p.spanB[0] - q.spanB[0]));
    patches.forEach((p, t) => { p.id = `P${t + 1}`; });
    if (opts.withNoise) patches.noise = Int32Array.from(noise.sort((x, y) => x - y));
    return patches;
  }

  function domainAt(domains, res) {
    if (!domains) return null;
    for (const dm of domains) if (res >= dm.start && res <= dm.end) return dm;
    return null;
  }

  function rankIndices(mask) {
    const out = [];
    for (let b = 0; b < 5; b++) if (mask & (1 << b)) out.push(b + 1);
    return out;
  }

  const AA3 = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', U: 'Sec', O: 'Pyl', X: 'Xaa' };
  const csvCell = (v) => { const s = String(v == null ? '' : v); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  const r3 = (x) => (Math.round(x * 1000) / 1000).toFixed(3);
  const r2 = (x) => (Math.round(x * 100) / 100).toFixed(2);

  function exportCsv(d, meta = {}, opts = {}) {
    const idx = opts.indices ? Array.from(opts.indices) : Array.from({ length: d.n }, (_, k) => k);
    const patchOf = new Map();
    if (opts.patches) for (const p of opts.patches) for (const k of p.indices) patchOf.set(k, p.id);
    const gA = meta.geneA || 'A', gB = meta.geneB || 'B';
    const head = ['protein_a', 'res_a', 'aa_a', 'domain_a', 'protein_b', 'res_b', 'aa_b', 'domain_b',
      'models', 'rank_mask', 'clis', 'clis_a_to_b', 'clis_b_to_a', 'pae', 'pae_a_to_b', 'pae_b_to_a', 'plddt_a', 'plddt_b'];
    if (opts.patches) head.push('patch');
    const lines = [];
    if (opts.comment !== false) {
      lines.push(`# LIVIA L2D3 residue-pair contacts: ${gA}${meta.accA ? ` (${meta.accA})` : ''} x ${gB}${meta.accB ? ` (${meta.accB})` : ''}`);
      lines.push(`# PAE cutoff ${d.paeCutoff} A; models = count of 5 ranked models with this contact; pae_a_to_b = PAE of B residue in A frame`);
    }
    lines.push(head.join(','));
    for (const k of idx) {
      const i = d.res_i[k], j = d.res_j[k];
      const aaA = meta.seqA ? meta.seqA[i - 1] || '' : '', aaB = meta.seqB ? meta.seqB[j - 1] || '' : '';
      const dA = domainAt(meta.domainsA, i), dB = domainAt(meta.domainsB, j);
      const row = [gA, i, aaA, dA ? dA.name : '', gB, j, aaB, dB ? dB.name : '',
        `${d.n_ranks[k]}/5`, d.rank_mask[k], r3(d.clis[k]), r3(d.clis_ij[k]), r3(d.clis_ji[k]),
        r2(d.pae[k]), r2(d.pae_ij[k]), r2(d.pae_ji[k]), d.plddt_i[k], d.plddt_j[k]];
      if (opts.patches) row.push(patchOf.get(k) || '');
      lines.push(row.map(csvCell).join(','));
    }
    return lines.join('\n') + '\n';
  }

  /**
   * ChimeraX pseudobond file (.pb). Comments MUST start with ';' (ChimeraX readpbonds.py treats '#' as an atom spec).
   * Avoid '=' in free-text ';' comments so _global_options() cleanly skips them.
   */
  function exportChimeraXPb(d, meta = {}, opts = {}) {
    const chainA = opts.chainA || 'A', chainB = opts.chainB || 'B', model = opts.model || '#1', atom = opts.atom || 'CA';
    const idx = opts.indices ? Array.from(opts.indices) : Array.from({ length: d.n }, (_, k) => k);
    const colorBy = opts.colorBy || 'pae';
    const patchColor = new Map();
    const PAL = ['#00897B', '#E64A19', '#2471A3', '#7E3F8F', '#B87A14', '#2F7D4A', '#5E548E', '#8C564B'];
    if (opts.patches) opts.patches.forEach((p, t) => { for (const k of p.indices) patchColor.set(k, PAL[t % PAL.length]); });
    const hex = (r, g, b) => '#' + [r, g, b].map((v) => Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, '0')).join('');
    const paeHex = (p) => { const t = Math.max(0, Math.min(1, p / (d.paeCutoff || 12))); return hex(0 + t * 223, 119 + t * (163 - 119), 107 + t * (117 - 107)); };
    const consHex = (r) => ['#cbd5e1', '#cbd5e1', '#d69e2e', '#4b9db8', '#1d7a74', '#005f56'][r] || '#cbd5e1';
    const lines = [
      `; LIVIA L2D3 contacts ${meta.geneA || 'A'} (chain ${chainA}) x ${meta.geneB || 'B'} (chain ${chainB}); ${idx.length} pseudobonds; color by ${colorBy}`,
      `; halfbond = false`,
      `; radius = ${opts.radius != null ? opts.radius : 0.15}`,
      `; dashes = ${opts.dashes != null ? opts.dashes : 6}`,
    ];
    for (const k of idx) {
      const col = colorBy === 'patch' ? (patchColor.get(k) || '#999999')
        : colorBy === 'consensus' ? consHex(d.n_ranks[k])
        : colorBy === 'plddt' ? plddtColor(contactMinPlddt(d, k))
        : paeHex(d.pae[k]);
      lines.push(`${model}/${chainA}:${d.res_i[k]}@${atom} ${model}/${chainB}:${d.res_j[k]}@${atom} ${col}`);
    }
    return lines.join('\n') + '\n';
  }

  function clearCache() { HEADERS.clear(); BUCKETS.clear(); _L2dIdb.clear(); }

  // =========================================================================
  // Hybrid C + B + A Interactive 2D Contact Workbench (window.L2D.mountPairCard)
  // =========================================================================
  const PATCH_PAL = ['#154E7A', '#0F766E', '#C2410C', '#5B4B8A', '#2A7FB0', '#2E7D5B', '#8C4A32', '#4B5563'];
  const CONS_STOPS = [
    [0.00, [203, 213, 225]], // #CBD5E1
    [0.35, [142, 181, 212]], // #8EB5D4
    [0.68, [48, 122, 174]],  // #307AAE
    [1.00, [11, 37, 69]],    // #0B2545
  ];
  const PATCH_CAP = 5;

  function interpStops(stops, t) {
    const uClamped = Math.max(0, Math.min(1, t));
    let i = 0;
    while (i < stops.length - 2 && uClamped > stops[i + 1][0]) i++;
    const [t0, c0] = stops[i], [t1, c1] = stops[i + 1];
    const u = (uClamped - t0) / (t1 - t0 || 1);
    return [
      Math.round(c0[0] + (c1[0] - c0[0]) * u),
      Math.round(c0[1] + (c1[1] - c0[1]) * u),
      Math.round(c0[2] + (c1[2] - c0[2]) * u),
    ];
  }

  function consColor(r, maxModels = 5) {
    const M = Math.max(1, maxModels || 5);
    const frac = M <= 1 ? 1 : (Math.max(1, r) - 1) / (M - 1);
    const [R, G, B] = interpStops(CONS_STOPS, frac);
    return `rgb(${R},${G},${B})`;
  }

  const escHtml = (s) => String(s == null ? '' : s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  function shortDomain(name) {
    if (!name) return '';
    const map = [
      [/^VHL beta domain$/i, 'VHL beta'],
      [/^VHL box domain$/i, 'VHL box'],
      [/^Methyl-CpG binding domain$/i, 'MBD'],
      [/p55-binding region.*MBD/i, 'MBD p55-bd'],
      [/C-terminal domain of methyl-CpG/i, 'MBD C-term'],
      [/^SWIB\/MDM2 domain$/i, 'SWIB'],
      [/Zn-finger in Ran binding/i, 'ZnF-RanBP'],
      [/RING finger|zf-RING/i, 'RING'],
      [/^YEATS family$/i, 'YEATS'],
      [/ANC1 homology domain/i, 'AHD'],
      [/^BTB\/POZ domain$/i, 'BTB/POZ'],
      [/BTB And C-terminal Kelch/i, 'BACK'],
      [/^Kelch motif$/i, 'Kelch'],
      [/Zinc finger, C2H2/i, 'C2H2'],
      [/Ankyrin repeat/i, 'ANK'],
      [/BRCA1 C Terminus \(BRCT\)/i, 'BRCT'],
      [/Protein kinase domain/i, 'Kinase'],
      [/^P53 DNA-binding domain$/i, 'p53 DBD'],
      [/^P53 tetramerisation/i, 'p53 TET'],
      [/transactivation/i, 'TAD'],
      [/Cyclin-dependent kinase inhibitor/i, 'CDKN2A/ARF'],
      [/^NAC domain$/i, 'NAC'],
      [/UBA domain$/i, 'UBA'],
    ];
    for (const [re, out] of map) if (re.test(name)) return out;
    const paren = /\(([A-Z0-9-]{2,8})\)/.exec(name);
    if (paren) return paren[1];
    return name.length > 11 ? name.slice(0, 10).trim() + '…' : name;
  }

  function contactMinPlddt(d, k) {
    const a = d.plddt_i[k], b = d.plddt_j[k];
    if (a > 0 && b > 0) return Math.min(a, b);
    return Math.max(a || 0, b || 0);
  }

  function plddtColor(v) {
    if (v >= 90) return '#2B6CB0';
    if (v >= 70) return '#63AEE0';
    if (v >= 50) return '#D4A017';
    return '#D97742';
  }

  const BRIDGE_PAE_STOPS = [
    [0.00, [37, 92, 138]],   // #255C8A refined steel blue (tightest PAE)
    [0.35, [76, 130, 176]],  // #4C82B0 soft slate blue
    [0.70, [143, 179, 206]], // #8FB3CE airy mist blue
    [1.00, [214, 182, 118]], // #D6B676 warm muted sand (near 12 Å)
  ];

  function bridgeLineColor(d, k, lens, maxModels = 5) {
    if (lens === 'pae') {
      const t = Math.max(0, Math.min(1, d.pae[k] / (d.paeCutoff || 12)));
      const [r, g, b] = interpStops(BRIDGE_PAE_STOPS, t);
      return `rgb(${r},${g},${b})`;
    }
    return contactColor(d, k, lens, maxModels);
  }

  const PAE_STOPS = [
    [0.00, [11, 37, 69]],    // #0B2545 deep midnight navy (tightest PAE)
    [0.24, [21, 78, 122]],   // #154E7A rich ocean navy
    [0.50, [42, 127, 176]],  // #2A7FB0 crisp cerulean
    [0.76, [102, 169, 209]], // #66A9D1 soft sky blue
    [1.00, [176, 211, 232]], // #B0D3E8 pale glacier blue
  ];

  function paeColor(pae, cutoff = 12) {
    const t = Math.max(0, Math.min(1, pae / (cutoff || 12)));
    const [r, g, b] = interpStops(PAE_STOPS, t);
    return `rgb(${r},${g},${b})`;
  }

  function asymColor(paeAB, paeBA) {
    const diff = paeAB - paeBA;
    const t = Math.max(-1, Math.min(1, diff / 4.5));
    const mid = [194, 204, 216];
    if (Math.abs(diff) < 0.45) return 'rgb(194,204,216)';
    const target = t < 0 ? [15, 118, 110] : [194, 65, 12];
    const a = Math.min(1, Math.pow(Math.abs(t), 0.72));
    const r = Math.round(mid[0] + (target[0] - mid[0]) * a);
    const g = Math.round(mid[1] + (target[1] - mid[1]) * a);
    const b = Math.round(mid[2] + (target[2] - mid[2]) * a);
    return `rgb(${r},${g},${b})`;
  }

  function rgbWithAlpha(rgbStr, alpha) {
    const m = /rgb\((\d+),\s*(\d+),\s*(\d+)\)/.exec(rgbStr);
    if (!m) return rgbStr;
    return `rgba(${m[1]},${m[2]},${m[3]},${alpha})`;
  }

  function contactColor(d, k, lens, maxModels = 5) {
    if (lens === 'plddt') return plddtColor(contactMinPlddt(d, k));
    if (lens === 'consensus') return consColor(d.n_ranks[k], maxModels);
    if (lens === 'asymmetry') return asymColor(d.pae_ij[k], d.pae_ji[k]);
    return paeColor(d.pae[k], d.paeCutoff || 12);
  }

  function patchLensColor(p, lens, cutoff, maxModels = 5) {
    if (lens === 'plddt') return plddtColor(Math.min(p.meanPlddtA || 0, p.meanPlddtB || 0));
    if (lens === 'consensus') return consColor(p.maxRanks, maxModels);
    if (lens === 'asymmetry') return asymColor(p.meanPaeAB, p.meanPaeBA);
    return paeColor(p.meanPae, cutoff || 12);
  }

  function compressRanges(arr, sep = ',') {
    if (!arr.length) return '';
    const sorted = Array.from(new Set(arr)).sort((a, b) => a - b);
    const out = [];
    let s = sorted[0], e = sorted[0];
    for (let i = 1; i < sorted.length; i++) {
      if (sorted[i] === e + 1) e = sorted[i];
      else { out.push(s === e ? `${s}` : `${s}-${e}`); s = e = sorted[i]; }
    }
    out.push(s === e ? `${s}` : `${s}-${e}`);
    return out.join(sep);
  }

  function patchDomainTag(domains, resArr, indices, seqLen) {
    const counts = new Map();
    let minR = Infinity, maxR = -Infinity;
    for (let i = 0; i < indices.length; i++) {
      const r = resArr[indices[i]];
      if (r < minR) minR = r;
      if (r > maxR) maxR = r;
      const dm = domainAt(domains, r);
      if (dm) counts.set(dm.name, (counts.get(dm.name) || 0) + 1);
    }
    if (counts.size) {
      const top = [...counts.entries()].sort((a, b) => b[1] - a[1])[0][0];
      return shortDomain(top);
    }
    if (seqLen && maxR >= seqLen - 16) return 'C-term';
    if (minR <= 22) return 'N-term';
    return 'linker';
  }

  function groupDomainBlocks(domains) {
    if (!domains || !domains.length) return [];
    const sorted = [...domains].sort((a, b) => a.start - b.start);
    const groups = [];
    for (const dm of sorted) {
      const sname = shortDomain(dm.name);
      const prev = groups[groups.length - 1];
      if (prev && prev.short === sname && dm.start - prev.end <= 16) {
        prev.end = Math.max(prev.end, dm.end);
        prev.count += 1;
        prev.items.push(dm);
      } else {
        groups.push({ short: sname, name: dm.name, pfam: dm.pfam || dm.acc || '', start: dm.start, end: dm.end, count: 1, items: [dm] });
      }
    }
    return groups;
  }

  // Broken-axis ('compressed') & contiguous ('auto' / 'full' / zoomed) coordinate mapper
  function buildAxisMap(len, activeRes, mode, zoomSpan, pixelSpan) {
    let segments = [];
    let isBroken = false;
    if (zoomSpan) {
      segments = [{ start: zoomSpan[0], end: zoomSpan[1] }];
    } else if (mode === 'full' || !activeRes.length) {
      segments = [{ start: 1, end: Math.max(1, len) }];
    } else if (mode === 'auto') {
      let lo0 = Infinity, hi0 = -Infinity;
      for (let i = 0; i < activeRes.length; i++) {
        if (activeRes[i] < lo0) lo0 = activeRes[i];
        if (activeRes[i] > hi0) hi0 = activeRes[i];
      }
      const raw = hi0 - lo0 + 1;
      const pad = Math.min(24, Math.max(4, Math.round(raw * 0.08)));
      let s = Math.max(1, lo0 - pad), e = Math.min(len, hi0 + pad);
      if (e - s + 1 < 24 && len >= 24) {
        const mid = Math.round((lo0 + hi0) / 2);
        s = Math.max(1, mid - 12);
        e = Math.min(len, s + 23);
        s = Math.max(1, e - 23);
      }
      segments = [{ start: s, end: e }];
    } else {
      // 'compressed' broken-axis mode: collapse large empty gaps between distant patches
      const sorted = Array.from(new Set(activeRes)).sort((a, b) => a - b);
      let gapMerge = 18;
      const cluster = (g) => {
        const ivs = [];
        let a = sorted[0], b = sorted[0];
        for (let i = 1; i < sorted.length; i++) {
          if (sorted[i] - b <= g) b = sorted[i];
          else { ivs.push([a, b]); a = sorted[i]; b = sorted[i]; }
        }
        ivs.push([a, b]);
        const padded = ivs.map(([u, v]) => [Math.max(1, u - 4), Math.min(len, v + 4)]);
        const merged = [padded[0]];
        for (let i = 1; i < padded.length; i++) {
          const prev = merged[merged.length - 1];
          if (padded[i][0] <= prev[1] + 8) prev[1] = Math.max(prev[1], padded[i][1]);
          else merged.push(padded[i]);
        }
        return merged;
      };
      let merged = cluster(gapMerge);
      while (merged.length > 6 && gapMerge < 75) {
        gapMerge = Math.round(gapMerge * 1.45);
        merged = cluster(gapMerge);
      }
      segments = merged.map(([start, end]) => ({ start, end }));
      isBroken = segments.length > 1;
    }

    const gutter = isBroken ? 10 : 0;
    const totalGutter = Math.max(0, segments.length - 1) * gutter;
    const usable = Math.max(40, pixelSpan - totalGutter);
    const spans = segments.map((s) => Math.max(1, s.end - s.start + 1));
    const totalRes = spans.reduce((acc, v) => acc + v, 0);
    const minPx = isBroken ? Math.min(34, (usable / segments.length) * 0.48) : usable;
    const rawPx = spans.map((sp) => (sp / totalRes) * usable);

    if (isBroken) {
      let deficit = 0, surplus = 0;
      for (let i = 0; i < rawPx.length; i++) {
        if (rawPx[i] < minPx) { deficit += (minPx - rawPx[i]); rawPx[i] = minPx; }
        else surplus += (rawPx[i] - minPx);
      }
      if (deficit > 0 && surplus > 0) {
        for (let i = 0; i < rawPx.length; i++) {
          if (rawPx[i] > minPx) rawPx[i] -= deficit * ((rawPx[i] - minPx) / surplus);
        }
      }
    }

    let cursor = 0;
    const gutters = [];
    for (let i = 0; i < segments.length; i++) {
      const seg = segments[i], w = rawPx[i];
      seg.span = Math.max(1, seg.end - seg.start + 1);
      seg.pxLen = w;
      seg.pxPerRes = w / seg.span;
      seg.px0 = cursor;
      seg.px1 = cursor + w;
      if (i < segments.length - 1) {
        gutters.push({ px0: cursor + w, px1: cursor + w + gutter, from: seg.end, to: segments[i + 1].start });
      }
      cursor += w + gutter;
    }

    const resToPx = (r) => {
      for (const seg of segments) {
        if (r >= seg.start && r <= seg.end) return seg.px0 + ((r - seg.start + 0.5) / seg.span) * seg.pxLen;
      }
      return null;
    };
    const resEdgeToPx = (r, isEnd = false) => {
      for (const seg of segments) {
        if (r >= seg.start && r <= seg.end) return seg.px0 + ((r - seg.start + (isEnd ? 1 : 0)) / seg.span) * seg.pxLen;
      }
      if (r < segments[0].start) return segments[0].px0;
      return segments[segments.length - 1].px1;
    };
    const pxToRes = (px) => {
      for (const seg of segments) {
        if (px >= seg.px0 && px <= seg.px1) {
          return Math.max(seg.start, Math.min(seg.end, Math.floor(seg.start + ((px - seg.px0) / seg.pxLen) * seg.span)));
        }
      }
      return null;
    };
    const avgPxPerRes = usable / Math.max(1, totalRes);

    return { len, mode, isBroken, segments, gutters, pixelSpan, resToPx, resEdgeToPx, pxToRes, avgPxPerRes };
  }

  function ticksForSegment(seg, minStepPx) {
    const maxT = Math.max(1, Math.floor(seg.pxLen / minStepPx));
    if (maxT <= 1) return [Math.round((seg.start + seg.end) / 2)];
    const rawStep = seg.span / maxT;
    const nice = [1, 2, 5, 10, 20, 25, 50, 100, 150, 200, 250];
    const step = nice.find((s) => s >= rawStep) || 250;
    const first = Math.ceil(seg.start / step) * step;
    const out = [];
    for (let r = first; r <= seg.end; r += step) out.push(r);
    if (!out.length) out.push(seg.start, seg.end);
    return out;
  }

  function roundRect(ctx, x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rr, y);
    ctx.arcTo(x + w, y, x + w, y + h, rr);
    ctx.arcTo(x + w, y + h, x, y + h, rr);
    ctx.arcTo(x, y + h, x, y, rr);
    ctx.arcTo(x, y, x + w, y, rr);
    ctx.closePath();
  }

  /**
   * Mount the production Hybrid C + B + A 2D Contact Workbench into an Atlas card element.
   */
  function mountPairCard(cardEl, opts = {}) {
    const d = opts.data;
    const observedMaxRank = d.n_ranks && d.n_ranks.length ? Math.max(...Array.from(d.n_ranks)) : 1;
    const maxModels = Math.max(observedMaxRank, Math.min(5, Math.max(1, (opts.meta && opts.meta.maxModels) || 5)));
    const meta = {
      geneA: (opts.meta && opts.meta.geneA) || 'Protein A',
      geneB: (opts.meta && opts.meta.geneB) || 'Protein B',
      accA: (opts.meta && opts.meta.accA) || '',
      accB: (opts.meta && opts.meta.accB) || '',
      lenA: (opts.meta && opts.meta.lenA) || Math.max(1, ...Array.from(d.res_i)),
      lenB: (opts.meta && opts.meta.lenB) || Math.max(1, ...Array.from(d.res_j)),
      seqA: (opts.meta && opts.meta.seqA) || '',
      seqB: (opts.meta && opts.meta.seqB) || '',
      domainsA: (opts.meta && opts.meta.domainsA) || [],
      domainsB: (opts.meta && opts.meta.domainsB) || [],
      bestIlis: (opts.meta && opts.meta.bestIlis) != null ? opts.meta.bestIlis : (d.meta ? d.meta.bestIlis : null),
      packBestIlis: d.meta && Number.isFinite(d.meta.bestIlis) ? d.meta.bestIlis : null,
      sourceLabel: (opts.meta && opts.meta.sourceLabel) || '',
      modelInfo: (opts.meta && Array.isArray(opts.meta.modelInfo)) ? opts.meta.modelInfo : [],
      maxModels,
    };
    const sources = Array.isArray(opts.sources) ? opts.sources : [];
    const activeSourceId = opts.activeSourceId || (sources[0] && sources[0].id) || '';
    const infoByRank = new Map();
    for (const mi of meta.modelInfo) if (mi && Number.isFinite(mi.rank)) infoByRank.set(mi.rank, mi);
    const fmtModelLabel = (r) => {
      const mi = infoByRank.get(r);
      if (!mi) return `Rank ${r}`;
      const bits = [`Rank ${r}`];
      if (Number.isFinite(mi.model)) bits.push(`model ${mi.model}`);
      if (Number.isFinite(mi.ilis)) bits.push(`iLIS ${mi.ilis.toFixed(3)}`);
      return bits.join(' · ');
    };

    const tipFn = typeof opts.showTip === 'function' ? opts.showTip : null;
    const hideTipFn = typeof opts.hideTip === 'function' ? opts.hideTip : null;
    let localTip = null;
    const showTip = (html, x, y) => {
      if (tipFn) { tipFn(html, x, y); return; }
      if (!localTip) {
        localTip = document.createElement('div');
        localTip.className = 'gtip';
        localTip.hidden = true;
        document.body.appendChild(localTip);
      }
      localTip.innerHTML = html;
      localTip.hidden = false;
      const r = localTip.getBoundingClientRect(), pad = 10;
      let lx = x + 14, ly = y + 14;
      if (lx + r.width + pad > window.innerWidth) lx = Math.max(pad, x - r.width - 14);
      if (ly + r.height + pad > window.innerHeight) ly = Math.max(pad, y - r.height - 14);
      localTip.style.transform = `translate3d(${Math.round(lx)}px, ${Math.round(ly)}px, 0)`;
    };
    const hideTip = () => {
      if (hideTipFn) hideTipFn();
      if (localTip) localTip.hidden = true;
    };

    const helpText = meta.maxModels > 1
      ? `Residue-to-residue contacts (Cβ ≤ 8 Å, PAE ≤ 12 Å) aggregated across ${meta.maxModels} AlphaFold-Multimer models. Switch screens in the header, inspect All models or any individual model rank (#1–#${meta.maxModels}), or filter by model agreement. Note: per-contact PAE is the mean across models sharing that contact. Click any contact or domain ribbon to highlight it on the 3D structures above; drag on the map to zoom, or Shift+drag to select a region onto 3D.`
      : `Residue-to-residue contacts (Cβ ≤ 8 Å, PAE ≤ 12 Å) from a single AlphaFold-Multimer model. Click any contact or domain ribbon to highlight it on the 3D structures above; drag on the map to zoom, or Shift+drag to select a region onto 3D.`;
    const qiHtml = typeof opts.tipQ === 'function'
      ? opts.tipQ(helpText)
      : `<button type="button" class="qi" aria-label="${escHtml(helpText)}" data-tip="${escHtml(helpText)}">?</button>`;

    const q = (sel) => cardEl.querySelector(sel);
    const qAll = (sel) => cardEl.querySelectorAll(sel);

    const initRank = (opts.initialRank != null && opts.initialRank >= 1 && opts.initialRank <= meta.maxModels) ? +opts.initialRank : null;

    let srcCtrlHtml = '';
    if (sources.length >= 2 && sources.length <= 3) {
      srcCtrlHtml = ` <div class="seg l2d-src-seg" data-l2d="src-seg" role="group" aria-label="Source prediction screen">${sources.map((s) => {
        const on = s.id === activeSourceId;
        const ilisTxt = Number.isFinite(s.bestIlis) ? ` · ${s.bestIlis.toFixed(3)}` : '';
        const tip = `${s.label}${Number.isFinite(s.bestIlis) ? ` (best iLIS ${s.bestIlis.toFixed(3)})` : ''} · ${s.models || 5} models · ${s.nContacts} contacts`;
        return `<button type="button" data-src="${escHtml(s.id)}" class="${on ? 'on' : ''}" title="${escHtml(tip)}">${escHtml(s.label)}<span class="l2d-src-sc">${ilisTxt}</span></button>`;
      }).join('')}</div>`;
    } else if (sources.length >= 4) {
      srcCtrlHtml = ` <select class="l2d-src-sel" data-l2d="src-sel" aria-label="Source prediction screen">${sources.map((s) => {
        const sel = s.id === activeSourceId ? ' selected' : '';
        const ilisTxt = Number.isFinite(s.bestIlis) ? ` · iLIS ${s.bestIlis.toFixed(3)}` : '';
        return `<option value="${escHtml(s.id)}"${sel}>${escHtml(s.label)}${ilisTxt} (${s.nContacts})</option>`;
      }).join('')}</select>`;
    } else if (meta.sourceLabel) {
      srcCtrlHtml = ` <span class="l2d-src-tag" title="Source screen">${escHtml(meta.sourceLabel)}</span>`;
    }

    const multiModel = meta.maxModels > 1;
    const modelBtnsHtml = [
      `<button type="button" data-rank="0"${initRank == null ? ' class="on"' : ''} title="All ${meta.maxModels} models combined">All</button>`,
      ...Array.from({ length: meta.maxModels }, (_, idx) => {
        const r = idx + 1;
        return `<button type="button" data-rank="${r}"${initRank === r ? ' class="on"' : ''} title="${escHtml(fmtModelLabel(r))}">#${r}</button>`;
      }),
    ].join('');
    const agreeOptsHtml = Array.from({ length: meta.maxModels }, (_, idx) => {
      const r = idx + 1;
      const lbl = r === 1 ? `Any (≥1/${meta.maxModels})` : r === meta.maxModels ? `${r}/${meta.maxModels}` : `≥${r}/${meta.maxModels}`;
      return `<option value="${r}">${lbl}</option>`;
    }).join('');

    if (!document.getElementById('l2d-lines-css')) {
      const styleEl = document.createElement('style');
      styleEl.id = 'l2d-lines-css';
      styleEl.textContent = `
        .l2d-bridge-stage.is-lines { height: 200px; }
        .l2d-cline { cursor: pointer; transition: stroke-opacity .1s ease; }
        .l2d-cline:hover { stroke-opacity: 1 !important; }
        .l2d-aplddt { font-family: var(--mono); font-size: 10.5px; font-weight: 600; padding: 1px 5px; border-radius: 4px; white-space: nowrap; text-align: right; min-width: 44px; }
      `;
      document.head.appendChild(styleEl);
    }

    const autoShared = Math.max(meta.lenA, meta.lenB) / Math.max(1, Math.min(meta.lenA, meta.lenB)) <= 1.8;

    cardEl.innerHTML = `
      <div class="card-head l2d-head">
        <div class="l2d-head-l">
          <h2>2D contacts${qiHtml} <span class="l2d-pair-pill"><span class="l2d-pa">${escHtml(meta.geneA)}</span> <span class="muted">×</span> <span class="l2d-pb">${escHtml(meta.geneB)}</span></span>${srcCtrlHtml}</h2>
          <div class="l2d-sub" data-l2d="sub"></div>
        </div>
        <div class="l2d-head-r" data-l2d="sel-badge" hidden></div>
      </div>

      <div class="l2d-bar" role="toolbar" aria-label="2D contact filters and color options">
        ${multiModel ? `
        <div class="l2d-grp">
          <span class="l2d-lbl">Model</span>
          <div class="seg l2d-seg" data-l2d="mrank" role="group" aria-label="Select all models or a specific model rank">${modelBtnsHtml}</div>
        </div>
        <div class="l2d-grp">
          <label class="l2d-agree-ctl" title="Minimum number of models agreeing on each contact (active when Model = All)">
            <span class="l2d-lbl">Agree</span>
            <select class="l2d-agree-sel" data-l2d="cons-sel" aria-label="Minimum model agreement">${agreeOptsHtml}</select>
          </label>
        </div>` : ''}

        <div class="l2d-grp">
          <label class="l2d-pae-ctl">
            <span class="l2d-lbl">PAE ≤</span>
            <input type="range" data-l2d="pae" min="2" max="12" step="0.5" value="${d.paeCutoff || 12}" aria-label="Maximum mean PAE in Angstroms">
            <span class="l2d-pae-val num" data-l2d="pae-val">${(d.paeCutoff || 12).toFixed(1)} Å</span>
          </label>
        </div>

        <div class="l2d-grp l2d-lens-row">
          <span class="l2d-lbl">Color</span>
          <div class="seg l2d-seg" data-l2d="lens" role="group" aria-label="Color contacts by">
            <button type="button" data-lens="pae" class="on">PAE</button>
            <button type="button" data-lens="plddt">pLDDT</button>
            ${multiModel ? '<button type="button" data-lens="consensus">Models</button>' : ''}
            <button type="button" data-lens="asymmetry">Asymmetry</button>
          </div>
          <details class="dmenu l2d-exp" data-l2d="exp-menu">
            <summary class="btn l2d-exp-btn" data-l2d="exp-btn">↓ Export ▾</summary>
            <div class="dm-pop dm-compact" role="menu">
              <button type="button" class="dm-item" data-exp="csv" role="menuitem"><span>CSV contacts</span><small data-l2d="exp-n">.csv</small></button>
              <button type="button" class="dm-item" data-exp="pb" role="menuitem"><span>ChimeraX pseudobonds</span><small>.pb</small></button>
              <div class="dm-sep"></div>
              <button type="button" class="dm-item" data-exp="svg" role="menuitem"><span>Publication figure</span><small>.svg</small></button>
              <button type="button" class="dm-item" data-exp="png" role="menuitem"><span>Publication figure 3×</span><small>.png</small></button>
              <div class="dm-sep"></div>
              <button type="button" class="dm-item" data-exp="cx-sel" role="menuitem"><span>Copy ChimeraX select</span><small>cmd</small></button>
              <button type="button" class="dm-item" data-exp="md" role="menuitem"><span>Copy Markdown summary</span><small>.md</small></button>
            </div>
          </details>
        </div>
      </div>

      <div class="l2d-wb">
        <div class="l2d-panel l2d-matrix-panel">
          <div class="l2d-phead">
            <span class="l2d-ptitle">
              <span>2D Contact Map</span>
              <span class="num l2d-scope" data-l2d="mx-scope"></span>
            </span>
            <div class="l2d-pacts">
              <button type="button" class="btn sm l2d-subbtn" data-l2d="reset-zoom" hidden>Reset zoom</button>
              <button type="button" class="btn sm l2d-subbtn on" data-l2d="labels-btn" aria-pressed="true" title="Toggle top-anchor residue labels on the contact map">Labels</button>
              <button type="button" class="btn sm l2d-subbtn" data-l2d="brush-btn" aria-pressed="false" title="Drag on the map to highlight a region on the 3D structures (or Shift+drag)">Select 3D</button>
              <div class="l2d-miniseg" data-l2d="mode" role="group" aria-label="Map axis range">
                <button type="button" data-mode="full" class="on">Full</button>
                <button type="button" data-mode="auto">Auto-crop</button>
                <button type="button" data-mode="compressed" title="Collapse empty sequence gaps between contact regions">Compact</button>
              </div>
            </div>
          </div>
          <div class="l2d-mx-stage" data-l2d="mx-stage">
            <canvas data-l2d="mx-canvas" aria-label="Interactive 2D residue contact map"></canvas>
            <div class="l2d-empty" data-l2d="mx-empty" hidden>
              <b>No contacts match current filters</b>
              <span>Relax the model count or PAE cutoff to inspect lower-confidence contacts.</span>
              <button type="button" class="btn primary sm" data-l2d="reset-filters">Reset filters (All, ≤12 Å)</button>
            </div>
          </div>
          <div class="l2d-mx-foot">
            <div class="l2d-legend" data-l2d="legend"></div>
            <span class="l2d-hint" data-l2d="hint">Click contact for 3D · Drag to zoom</span>
          </div>
        </div>

        <div class="l2d-panel l2d-bridge-panel">
          <div class="l2d-phead">
            <span class="l2d-ptitle">Domain Contact Map</span>
            <div class="l2d-pacts">
              <div class="l2d-miniseg" data-l2d="bstyle" role="group" aria-label="Domain contact map style">
                <button type="button" data-bstyle="lines" class="on">Lines</button>
                <button type="button" data-bstyle="ribbons">Ribbons</button>
              </div>
              <div class="l2d-miniseg" data-l2d="bscale" role="group" aria-label="Sequence length scale">
                <button type="button" data-bscale="fit"${!autoShared ? ' class="on"' : ''}>Fit</button>
                <button type="button" data-bscale="shared"${autoShared ? ' class="on"' : ''} title="Shared 1:1 residue coordinate scale">1:1</button>
              </div>
            </div>
          </div>
          <div class="l2d-bridge-stage is-lines" data-l2d="bridge-stage">
            <svg data-l2d="bridge-svg" role="img" aria-label="Domain contact map linking Protein A and Protein B"></svg>
          </div>
        </div>

        <div class="l2d-panel l2d-anchors-panel">
          <div class="l2d-phead">
            <span class="l2d-ptitle">
              <span>Top Contacts</span>
              <span class="num l2d-scope" data-l2d="anc-cnt"></span>
            </span>
            <div class="l2d-pacts">
              <div class="l2d-miniseg" data-l2d="asort" role="group" aria-label="Sort contacts">
                <button type="button" data-asort="pae" class="on">Best PAE</button>
                <button type="button" data-asort="plddt">pLDDT</button>
                <button type="button" data-asort="models">Models</button>
                <button type="button" data-asort="asym">ΔPAE</button>
              </div>
            </div>
          </div>
          <div class="l2d-anchors" data-l2d="anchors"></div>
          <div class="l2d-anc-foot">
            <button type="button" class="more" data-l2d="toggle-tbl" aria-expanded="false">▸ View all 0 contacts</button>
            <span class="num l2d-anc-note" data-l2d="anc-note"></span>
          </div>
        </div>
      </div>

      <div class="l2d-tbl-drawer" data-l2d="tbl-drawer" hidden>
        <div class="l2d-tbl-bar">
          <span data-l2d="tbl-sum"></span>
          <input type="search" data-l2d="tbl-q" placeholder="Filter residue, AA, domain…" aria-label="Filter 2D contact pairs table">
        </div>
        <div class="tbl-wrap l2d-tbl-wrap">
          <table class="pt l2d-pt" data-l2d="tbl">
            <thead>
              <tr>
                <th data-col="resA">${escHtml(meta.geneA)}</th>
                <th data-col="domA">Domain A</th>
                <th data-col="resB">${escHtml(meta.geneB)}</th>
                <th data-col="domB">Domain B</th>
                <th data-col="ranks" class="n">Models</th>
                <th data-col="pae" class="n sorted asc">PAE (Å)</th>
                <th data-col="paeAB" class="n">A→B</th>
                <th data-col="paeBA" class="n">B→A</th>
                <th data-col="asym" class="n">|ΔPAE|</th>
                <th data-col="clis" class="n">cLIS</th>
                <th data-col="plddt" class="n">pLDDT A/B</th>
              </tr>
            </thead>
            <tbody data-l2d="tbl-body"></tbody>
          </table>
        </div>
      </div>
    `;

    const st = {
      selectedRank: initRank, // null (all models) | 1..maxModels
      minRanks: 1,
      maxPae: d.paeCutoff || 12,
      lens: 'pae',          // 'pae' | 'plddt' | 'consensus' | 'asymmetry'
      bridgeStyle: 'lines', // 'lines' | 'ribbons'
      bridgeScale: autoShared ? 'shared' : 'fit', // 'shared' | 'fit'
      mode: 'full',         // 'full' | 'auto' | 'compressed'
      showLabels: true,
      brushMode: false,
      anchorSort: 'pae',    // 'pae' | 'plddt' | 'models' | 'asym'
      showAllPatches: false,
      showFullTable: false,
      tblSearch: '',
      tblSortCol: 'pae',
      tblSortAsc: true,
      filtered: new Int32Array(0),
      patches: [],
      patchByContact: new Map(),
      patchColorById: new Map(),
      selectedPatchId: null,
      brushedIndices: null,
      pinnedContact: null,
      hoveredContact: null,
      hoveredAxis: null,    // { rA, rB }
      hoveredPatchId: null,
      zoomBox: null,        // { x0, x1, y0, y1 }
      drag: null,           // { x0, y0, x1, y1, kind: 'zoom' | 'brush', moved: false, count: 0 }
      layout: null,
      destroyed: false,
    };

    function activeIndices() {
      if (st.brushedIndices) return st.brushedIndices;
      if (st.selectedPatchId) {
        const p = st.patches.find((x) => x.id === st.selectedPatchId);
        if (p) return p.indices;
      }
      return st.filtered;
    }

    function activeResidues() {
      if (st.pinnedContact != null) {
        return { resA: [d.res_i[st.pinnedContact]], resB: [d.res_j[st.pinnedContact]] };
      }
      const act = activeIndices();
      const sA = new Set(), sB = new Set();
      for (let i = 0; i < act.length; i++) { sA.add(d.res_i[act[i]]); sB.add(d.res_j[act[i]]); }
      return { resA: [...sA].sort((a, b) => a - b), resB: [...sB].sort((a, b) => a - b) };
    }

    function chimeraxSelectCmd() {
      const { resA, resB } = activeResidues();
      const sA = compressRanges(resA, ','), sB = compressRanges(resB, ',');
      const parts = [];
      if (sA) parts.push(`/A:${sA}`);
      if (sB) parts.push(`/B:${sB}`);
      return parts.length ? `select ${parts.join(' ')}` : '';
    }

    function activeSelectionLabel() {
      if (st.pinnedContact != null) {
        const k = st.pinnedContact, rA = d.res_i[k], rB = d.res_j[k];
        return `${meta.geneA} ${meta.seqA[rA - 1] || ''}${rA} ↔ ${meta.geneB} ${meta.seqB[rB - 1] || ''}${rB}`;
      }
      if (st.brushedIndices) return `Brushed region (${st.brushedIndices.length} pairs)`;
      if (st.selectedPatchId) {
        const p = st.patches.find((x) => x.id === st.selectedPatchId);
        return p ? `${meta.geneA} ${p.spanA[0]}–${p.spanA[1]} ↔ ${meta.geneB} ${p.spanB[0]}–${p.spanB[1]} (${p.nContacts} contacts)` : 'Selected region';
      }
      return `Filtered (${st.filtered.length} pairs)`;
    }

    function hasExplicitSelection() {
      return st.pinnedContact != null || st.brushedIndices != null || st.selectedPatchId != null;
    }

    function emitSelectionTo3D(forceEmit = false) {
      if (typeof opts.onSelect3D !== 'function') return;
      if (!forceEmit && !hasExplicitSelection()) return;
      const { resA, resB } = activeResidues();
      opts.onSelect3D({
        residuesA: resA,
        residuesB: resB,
        spansA: compressRanges(resA, ', '),
        spansB: compressRanges(resB, ', '),
        label: activeSelectionLabel(),
        patchId: st.selectedPatchId,
        pinnedContact: st.pinnedContact,
        brushed: !!st.brushedIndices,
      });
    }

    function clearSelectionState(notify = true) {
      st.selectedPatchId = null;
      st.brushedIndices = null;
      st.pinnedContact = null;
      st.zoomBox = null;
      renderAll();
      if (notify && typeof opts.onClear3D === 'function') opts.onClear3D();
    }

    function recompute() {
      st.filtered = filter(d, { minRanks: st.minRanks, maxPae: st.maxPae, rankBit: st.selectedRank });
      st.patches = detectPatches(d, 12, { indices: st.filtered });
      st.patchByContact.clear();
      st.patchColorById.clear();
      st.patches.forEach((p, i) => {
        st.patchColorById.set(p.id, PATCH_PAL[i % PATCH_PAL.length]);
        for (let t = 0; t < p.indices.length; t++) st.patchByContact.set(p.indices[t], p);
      });
      if (st.selectedPatchId && !st.patches.some((p) => p.id === st.selectedPatchId)) {
        st.selectedPatchId = null;
        st.zoomBox = null;
      }
      st.brushedIndices = null;
      if (st.pinnedContact != null) {
        const act = activeIndices();
        let ok = false;
        for (let i = 0; i < act.length; i++) if (act[i] === st.pinnedContact) { ok = true; break; }
        if (!ok) st.pinnedContact = null;
      }
      renderAll();
      if (typeof opts.onStateChange === 'function') opts.onStateChange(getSummary());
    }

    function renderAll() {
      renderSummary();
      renderLegend();
      renderMatrix();
      renderBridge();
      renderAnchors();
      if (st.showFullTable) renderFullTable();
    }

    function renderSummary() {
      const nFilt = st.filtered.length;
      const M = meta.maxModels;

      const sub = q('[data-l2d="sub"]');
      if (nFilt === 0) {
        const scopeTxt = st.selectedRank != null
          ? `${fmtModelLabel(st.selectedRank)}, PAE ≤ ${st.maxPae.toFixed(1)} Å`
          : `≥${st.minRanks}/${M} models, PAE ≤ ${st.maxPae.toFixed(1)} Å`;
        sub.innerHTML = `<b>0 / ${d.n}</b> contacts pass current filters (${escHtml(scopeTxt)})`;
      } else {
        const uA = new Set(), uB = new Set();
        let nAtMax = 0, maxR = 0;
        for (let i = 0; i < nFilt; i++) {
          const k = st.filtered[i];
          uA.add(d.res_i[k]); uB.add(d.res_j[k]);
          const r = d.n_ranks[k];
          if (r > maxR) maxR = r;
          if (r >= M) nAtMax++;
        }
        const tailTxt = st.selectedRank != null
          ? escHtml(fmtModelLabel(st.selectedRank))
          : M <= 1
            ? '1 model'
            : nAtMax > 0
              ? `<b>${nAtMax}</b> at ${M}/${M} models`
              : `up to <b>${maxR}/${M}</b> models`;
        sub.innerHTML = `<b>${nFilt}</b>${nFilt < d.n ? ` / ${d.n}` : ''} residue contacts · <b>${uA.size}</b> ${escHtml(meta.geneA)} × <b>${uB.size}</b> ${escHtml(meta.geneB)} residues (${tailTxt})`;
      }

      const emptyB = q('[data-l2d="mx-empty"] b');
      const emptySp = q('[data-l2d="mx-empty"] span');
      if (emptyB && emptySp) {
        if (st.selectedRank != null) {
          emptyB.textContent = `No contacts in ${fmtModelLabel(st.selectedRank)}`;
          emptySp.textContent = 'This model has no residue contacts passing the current PAE cutoff.';
        } else {
          emptyB.textContent = 'No contacts match current filters';
          emptySp.textContent = 'Relax the model agreement or PAE cutoff to inspect lower-confidence contacts.';
        }
      }

      const selBadge = q('[data-l2d="sel-badge"]');
      if (hasExplicitSelection()) {
        selBadge.hidden = false;
        selBadge.innerHTML = `<span class="l2d-sel-pill"><b>Selected:</b> ${escHtml(activeSelectionLabel())} <button type="button" class="l2d-sel-x" data-l2d="clear-sel" title="Clear 2D/3D selection">×</button></span>`;
        const xBtn = selBadge.querySelector('[data-l2d="clear-sel"]');
        if (xBtn) xBtn.onclick = () => clearSelectionState(true);
      } else {
        selBadge.hidden = true;
      }

      q('[data-l2d="exp-n"]').textContent = `${activeIndices().length} rows`;

      if (M > 1) {
        const allCnt = filter(d, { minRanks: 1, maxPae: st.maxPae }).length;
        const perRank = {};
        for (let r = 1; r <= M; r++) perRank[r] = filter(d, { rankBit: r, maxPae: st.maxPae }).length;
        qAll('[data-l2d="mrank"] button').forEach((b) => {
          const r = +b.dataset.rank;
          const cnt = r === 0 ? allCnt : (perRank[r] || 0);
          b.innerHTML = `${r === 0 ? 'All' : `#${r}`} <span class="l2d-cnt">${cnt}</span>`;
          b.classList.toggle('on', r === 0 ? st.selectedRank == null : st.selectedRank === r);
          b.classList.toggle('zero', r > 0 && cnt === 0);
          b.title = r === 0
            ? `All ${M} models (${allCnt} contacts at PAE ≤ ${st.maxPae.toFixed(1)} Å)`
            : `${fmtModelLabel(r)} · ${cnt} contacts at PAE ≤ ${st.maxPae.toFixed(1)} Å`;
        });
        const sel = q('[data-l2d="cons-sel"]');
        if (sel) {
          sel.disabled = st.selectedRank != null;
          sel.value = String(st.minRanks);
          Array.from(sel.options).forEach((opt) => {
            const r = +opt.value;
            const c = filter(d, { minRanks: r, maxPae: st.maxPae }).length;
            const lbl = r === 1 ? `Any (≥1/${M})` : r === M ? `${r}/${M}` : `≥${r}/${M}`;
            opt.textContent = `${lbl} · ${c}`;
          });
        }
      }
    }

    function computePaddedBox(x0, x1, y0, y1, frac = 0.22, minSpan = 18) {
      const sx = Math.max(minSpan, x1 - x0 + 1), sy = Math.max(minSpan, y1 - y0 + 1);
      const px = Math.max(3, Math.round(sx * frac)), py = Math.max(3, Math.round(sy * frac));
      const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
      return {
        x0: Math.max(1, Math.floor(Math.min(x0 - px, cx - minSpan / 2))),
        x1: Math.min(meta.lenA, Math.ceil(Math.max(x1 + px, cx + minSpan / 2))),
        y0: Math.max(1, Math.floor(Math.min(y0 - py, cy - minSpan / 2))),
        y1: Math.min(meta.lenB, Math.ceil(Math.max(y1 + py, cy + minSpan / 2))),
      };
    }

    function selectPatch(pid) {
      st.brushedIndices = null;
      st.pinnedContact = null;
      if (!pid || st.selectedPatchId === pid) {
        st.selectedPatchId = null;
        st.zoomBox = null;
        renderAll();
        if (typeof opts.onClear3D === 'function') opts.onClear3D();
        return;
      }
      st.selectedPatchId = pid;
      const p = st.patches.find((x) => x.id === pid);
      if (p) st.zoomBox = computePaddedBox(p.spanA[0], p.spanA[1], p.spanB[0], p.spanB[1]);
      renderAll();
      emitSelectionTo3D(true);
    }

    function renderLegend() {
      const el = q('[data-l2d="legend"]');
      const M = meta.maxModels;
      const sizeLeg = M > 1 ? `
        <span class="l2d-leg-sep">·</span>
        <span class="l2d-leg-k">Size</span>
        <span class="l2d-szleg" title="Circle size reflects how many of the ${M} models agree on the contact">
          <i class="s1"></i><span class="num">1/${M}</span>
          <i class="s2"></i><span class="num">${M}/${M}</span>
        </span>
      ` : '';
      if (st.lens === 'pae') {
        el.innerHTML = `
          <span class="l2d-leg-k">PAE</span>
          <span class="num">0 Å</span>
          <span class="l2d-ramp" style="background:linear-gradient(90deg,#0B2545 0%,#154E7A 24%,#2A7FB0 50%,#66A9D1 76%,#B0D3E8 100%)"></span>
          <span class="num">${st.maxPae.toFixed(0)} Å</span>
          ${sizeLeg}
        `;
      } else if (st.lens === 'plddt') {
        el.innerHTML = `
          <span class="l2d-leg-k" title="Minimum complex pLDDT of the two contacting residues">min pLDDT</span>
          <span class="l2d-swatches">
            <span class="l2d-sw"><i style="background:#2B6CB0"></i>≥90</span>
            <span class="l2d-sw"><i style="background:#63AEE0"></i>70–90</span>
            <span class="l2d-sw"><i style="background:#D4A017"></i>50–70</span>
            <span class="l2d-sw"><i style="background:#D97742"></i>&lt;50</span>
          </span>
          ${sizeLeg}
        `;
      } else if (st.lens === 'consensus') {
        const hist = [0, 0, 0, 0, 0, 0];
        for (let i = 0; i < st.filtered.length; i++) hist[d.n_ranks[st.filtered[i]]]++;
        const tiers = Array.from({ length: M }, (_, i) => M - i);
        el.innerHTML = `<span class="l2d-leg-k">Models</span><span class="l2d-swatches">${tiers.map((r) => {
          const sz = Math.round(5 + 5 * (r / Math.max(1, M)));
          return `<span class="l2d-sw"><i style="background:${consColor(r, M)};width:${sz}px;height:${sz}px;border-radius:50%"></i>${r}/${M} (${hist[r]})</span>`;
        }).join('')}</span>`;
      } else {
        el.innerHTML = `
          <span class="l2d-leg-k" title="PAE(A→B) minus PAE(B→A)">ΔPAE</span>
          <span class="l2d-pa">${escHtml(meta.geneA)} tighter</span>
          <span class="l2d-ramp" style="width:76px;background:linear-gradient(90deg,#0F766E 0%,#C2CCD8 50%,#C2410C 100%)"></span>
          <span class="l2d-pb">${escHtml(meta.geneB)} tighter</span>
          ${sizeLeg}
        `;
      }
      const bSub = q('[data-l2d="bridge-sub"]');
      if (bSub) {
        bSub.textContent = st.lens === 'pae' ? 'PAE-colored ribbons · click ribbon'
          : st.lens === 'consensus' ? 'Model-consensus ribbons · click ribbon'
          : 'Directionality ΔPAE · click ribbon';
      }
    }

    function drawBreakMarkX(ctx, cx, y) {
      ctx.save();
      ctx.strokeStyle = '#64748B';
      ctx.lineWidth = 1.15;
      ctx.beginPath();
      ctx.moveTo(cx - 3.5, y + 3.5); ctx.lineTo(cx, y - 3.5);
      ctx.moveTo(cx, y + 3.5); ctx.lineTo(cx + 3.5, y - 3.5);
      ctx.stroke();
      ctx.restore();
    }

    function drawBreakMarkY(ctx, x, cy) {
      ctx.save();
      ctx.strokeStyle = '#64748B';
      ctx.lineWidth = 1.15;
      ctx.beginPath();
      ctx.moveTo(x - 3.5, cy + 3.5); ctx.lineTo(x + 3.5, cy);
      ctx.moveTo(x - 3.5, cy); ctx.lineTo(x + 3.5, cy - 3.5);
      ctx.stroke();
      ctx.restore();
    }

    // Shared publication-grade JointGrid geometry (used by both live Canvas and vector SVG export)
    function computeMatrixScene(W, H) {
      const compact = W < 420;
      const padL = compact ? 52 : 60;
      const padT = compact ? 42 : 48;
      const padR = compact ? 42 : 48;
      const padB = compact ? 38 : 42;
      const plotW = Math.max(80, W - padL - padR);
      const plotH = Math.max(80, H - padT - padB);
      const M = Math.max(1, meta.maxModels);

      const nFilt = st.filtered.length;
      const basis = nFilt ? st.filtered : Array.from({ length: d.n }, (_, k) => k);
      const actA = [], actB = [];
      for (let i = 0; i < basis.length; i++) { actA.push(d.res_i[basis[i]]); actB.push(d.res_j[basis[i]]); }

      const mapX = buildAxisMap(meta.lenA, actA, st.mode, st.zoomBox ? [st.zoomBox.x0, st.zoomBox.x1] : null, plotW);
      const mapY = buildAxisMap(meta.lenB, actB, st.mode, st.zoomBox ? [st.zoomBox.y0, st.zoomBox.y1] : null, plotH);
      const xOf = (r) => { const p = mapX.resToPx(r); return p == null ? null : padL + p; };
      const yOf = (r) => { const p = mapY.resToPx(r); return p == null ? null : padT + p; };

      // Collision-filtered axis ticks
      const ticksX = [], ticksY = [];
      for (const seg of mapX.segments) {
        for (const r of ticksForSegment(seg, compact ? 46 : 56)) {
          const x = padL + mapX.resToPx(r);
          if (!ticksX.length || Math.abs(x - ticksX[ticksX.length - 1].x) >= (compact ? 34 : 40)) ticksX.push({ r, x });
        }
      }
      for (const seg of mapY.segments) {
        for (const r of ticksForSegment(seg, compact ? 30 : 36)) {
          const y = padT + mapY.resToPx(r);
          if (!ticksY.length || Math.abs(y - ticksY[ticksY.length - 1].y) >= (compact ? 22 : 26)) ticksY.push({ r, y });
        }
      }

      // Per-residue marginal contact-hotspot counts (top = Protein A, right = Protein B)
      const degA = new Map(), degB = new Map();
      const degActA = new Map(), degActB = new Map();
      const activePid = st.selectedPatchId || st.hoveredPatchId;
      const brushSet = st.brushedIndices ? new Set(st.brushedIndices) : null;
      const hasSubset = !!(brushSet || activePid);
      let maxDegA = 1, maxDegB = 1;
      for (let i = 0; i < st.filtered.length; i++) {
        const k = st.filtered[i], rA = d.res_i[k], rB = d.res_j[k];
        const ca = (degA.get(rA) || 0) + 1; degA.set(rA, ca); if (ca > maxDegA) maxDegA = ca;
        const cb = (degB.get(rB) || 0) + 1; degB.set(rB, cb); if (cb > maxDegB) maxDegB = cb;
        if (hasSubset) {
          const p = st.patchByContact.get(k);
          const inSub = brushSet ? brushSet.has(k) : (p && p.id === activePid);
          if (inSub) {
            degActA.set(rA, (degActA.get(rA) || 0) + 1);
            degActB.set(rB, (degActB.get(rB) || 0) + 1);
          }
        }
      }

      // Precision circular disc sizing (encodes model reproducibility cleanly across densities)
      const pxStep = Math.sqrt(Math.max(0.2, mapX.avgPxPerRes) * Math.max(0.2, mapY.avgPxPerRes));
      const maxR = Math.max(4.0, Math.min(6.8, 2.7 + pxStep * 0.58));
      const radiusOf = (k) => maxR * (0.48 + 0.52 * (d.n_ranks[k] / M));

      // Draw order: weaker/smaller first, strongest M/M & lowest-PAE core discs on top
      const drawOrder = Array.from(st.filtered);
      drawOrder.sort((k1, k2) => (
        st.lens === 'asymmetry'
          ? Math.abs(d.pae_ij[k1] - d.pae_ji[k1]) - Math.abs(d.pae_ij[k2] - d.pae_ji[k2])
          : st.lens === 'plddt'
            ? (d.n_ranks[k1] - d.n_ranks[k2]) || (contactMinPlddt(d, k1) - contactMinPlddt(d, k2))
            : (d.n_ranks[k1] - d.n_ranks[k2]) || (d.pae[k2] - d.pae[k1])
      ));

      const pts = [];
      const ptByK = new Map();
      for (let i = 0; i < drawOrder.length; i++) {
        const k = drawOrder[i];
        const cx = xOf(d.res_i[k]), cy = yOf(d.res_j[k]);
        if (cx == null || cy == null) continue;
        const p = st.patchByContact.get(k);
        const dimmed = brushSet ? !brushSet.has(k) : (activePid && (!p || p.id !== activePid));
        const r = radiusOf(k);
        const col = contactColor(d, k, st.lens, M);
        const mp = st.lens === 'plddt' ? contactMinPlddt(d, k) : 0;
        const lightOutline = (st.lens === 'pae' && d.pae[k] > 8.2) || (st.lens === 'consensus' && d.n_ranks[k] === 1) || (st.lens === 'plddt' && mp >= 50 && mp < 90);
        const pt = { k, cx, cy, r, col, dimmed, lightOutline };
        pts.push(pt);
        ptByK.set(k, pt);
      }

      // No artificial sequence-gap patch boxes or P1/P2/P3 pills on the 2D Contact Map
      const envelopes = [];

      // Smart non-overlapping color-coded top-anchor callouts (when Labels toggle is active)
      const callouts = [];
      if (st.showLabels && pts.length) {
        const pool = Array.from(activeIndices()).filter((k) => ptByK.has(k));
        if (st.anchorSort === 'models') {
          pool.sort((x, y) => (d.n_ranks[y] - d.n_ranks[x]) || (d.pae[x] - d.pae[y]));
        } else if (st.anchorSort === 'plddt') {
          pool.sort((x, y) => (contactMinPlddt(d, y) - contactMinPlddt(d, x)) || (d.pae[x] - d.pae[y]));
        } else if (st.anchorSort === 'asym') {
          pool.sort((x, y) => (Math.abs(d.pae_ij[y] - d.pae_ji[y]) - Math.abs(d.pae_ij[x] - d.pae_ji[x])) || (d.pae[x] - d.pae[y]));
        } else {
          pool.sort((x, y) => (d.pae[x] - d.pae[y]) || (d.n_ranks[y] - d.n_ranks[x]));
        }
        const maxCallouts = compact ? 3 : 4;
        const picked = [];
        const minSepPx = st.selectedPatchId ? 32 : 48;
        for (const k of pool) {
          if (picked.length >= maxCallouts) break;
          const pt = ptByK.get(k);
          if (picked.some((o) => Math.hypot(o.cx - pt.cx, o.cy - pt.cy) < minSepPx)) continue;
          picked.push(pt);
        }
        const activePts = pts.filter((pt) => !pt.dimmed);
        const placedBoxes = [];
        for (const pt of picked) {
          const rA = d.res_i[pt.k], rB = d.res_j[pt.k];
          const aaA = meta.seqA ? meta.seqA[rA - 1] || '' : '';
          const aaB = meta.seqB ? meta.seqB[rB - 1] || '' : '';
          const lblA = `${aaA}${rA}`, lblB = `${aaB}${rB}`;
          const tw = Math.round((lblA.length + lblB.length + 1) * 6.35 + 12);
          const th = 16;
          const offsets = [
            [16, -22], [18, -8], [16, 10],
            [-tw - 16, -22], [-tw - 18, -8], [-tw - 16, 10],
            [-tw / 2, -28], [-tw / 2, 14],
            [24, -28], [-tw - 24, -28], [24, 18], [-tw - 24, 18],
          ];
          let best = null;
          for (const [dx, dy] of offsets) {
            const x = Math.round(pt.cx + dx), y = Math.round(pt.cy + dy);
            if (x < padL + 5 || x + tw > padL + plotW - 5 || y < padT + 5 || y + th > padT + plotH - 5) continue;
            if (placedBoxes.some((b) => !(x + tw + 4 < b.x || x > b.x + b.w + 4 || y + th + 4 < b.y || y > b.y + b.h + 4))) continue;
            let dotHits = 0;
            for (let i = 0; i < activePts.length; i++) {
              const o = activePts[i];
              if (o.cx + o.r + 4.5 > x && o.cx - o.r - 4.5 < x + tw && o.cy + o.r + 4.5 > y && o.cy - o.r - 4.5 < y + th) {
                dotHits++;
                if (dotHits > 0) break;
              }
            }
            if (dotHits === 0) { best = { x, y }; break; }
          }
          if (!best) continue;
          placedBoxes.push({ x: best.x, y: best.y, w: tw, h: th });
          // Leader line endpoints from disc perimeter to nearest pill edge
          const nearX = Math.max(best.x, Math.min(best.x + tw, pt.cx));
          const nearY = Math.max(best.y, Math.min(best.y + th, pt.cy));
          const vx = nearX - pt.cx, vy = nearY - pt.cy, dist = Math.hypot(vx, vy) || 1;
          const sx = pt.cx + (vx / dist) * (pt.r + 1.8);
          const sy = pt.cy + (vy / dist) * (pt.r + 1.8);
          callouts.push({ k: pt.k, cx: pt.cx, cy: pt.cy, r: pt.r, x: best.x, y: best.y, w: tw, h: th, sx, sy, ex: nearX, ey: nearY, lblA, lblB });
        }
      }

      // Marginal track geometry (exact Top/Right symmetry)
      const domAY = compact ? 5 : 6;
      const domAH = compact ? 12 : 14;
      const histAY0 = padT - 3;
      const histAMaxH = Math.max(12, histAY0 - (domAY + domAH + 4));

      const histBX0 = padL + plotW + 3;
      const domBW = compact ? 12 : 14;
      const domBX = padL + plotW + padR - domBW - (compact ? 5 : 6);
      const histBMaxW = Math.max(12, (domBX - 4) - histBX0);

      return {
        W, H, compact, padL, padT, padR, padB, plotW, plotH, M,
        mapX, mapY, xOf, yOf, ticksX, ticksY,
        degA, degB, degActA, degActB, hasSubset, maxDegA, maxDegB,
        maxR, pts, ptByK, envelopes, callouts,
        domAY, domAH, histAY0, histAMaxH, histBX0, histBMaxW, domBX, domBW,
      };
    }

    function renderMatrix() {
      const stage = q('[data-l2d="mx-stage"]');
      const canvas = q('[data-l2d="mx-canvas"]');
      const emptyEl = q('[data-l2d="mx-empty"]');
      if (!stage || !canvas) return;

      const nFilt = st.filtered.length;
      emptyEl.hidden = nFilt > 0;
      q('[data-l2d="reset-zoom"]').hidden = !st.zoomBox;

      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const W = Math.max(260, Math.floor(stage.clientWidth));
      const H = Math.max(260, Math.floor(stage.clientHeight));
      if (canvas.width !== W * dpr || canvas.height !== H * dpr) {
        canvas.width = W * dpr;
        canvas.height = H * dpr;
      }
      const ctx = canvas.getContext('2d');
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);

      const S = computeMatrixScene(W, H);
      const { padL, padT, padR, padB, plotW, plotH, mapX, mapY, xOf, yOf, compact } = S;

      const scopeEl = q('[data-l2d="mx-scope"]');
      if (st.zoomBox) {
        scopeEl.textContent = `${meta.geneA}:${st.zoomBox.x0}–${st.zoomBox.x1} × ${meta.geneB}:${st.zoomBox.y0}–${st.zoomBox.y1}`;
      } else if (st.mode === 'compressed' && (mapX.isBroken || mapY.isBroken)) {
        scopeEl.textContent = `Compact · ${mapX.segments.length}×${mapY.segments.length} blocks`;
      } else {
        const sx0 = mapX.segments[0].start, sx1 = mapX.segments[mapX.segments.length - 1].end;
        const sy0 = mapY.segments[0].start, sy1 = mapY.segments[mapY.segments.length - 1].end;
        scopeEl.textContent = `${sx0}–${sx1} × ${sy0}–${sy1} aa`;
      }

      st.layout = { W, H, padL, padT, padR, padB, plotW, plotH, mapX, mapY, xOf, yOf, domHitsA: [], domHitsB: [] };

      // Crisp pure white plot canvas
      ctx.fillStyle = '#FFFFFF';
      ctx.fillRect(padL, padT, plotW, plotH);

      // Broken-axis gutters
      ctx.fillStyle = '#F3F6FA';
      for (const g of mapX.gutters) ctx.fillRect(padL + g.px0, padT, g.px1 - g.px0, plotH);
      for (const g of mapY.gutters) ctx.fillRect(padL, padT + g.px0, plotW, g.px1 - g.px0);

      // Whisper-soft gridlines aligned to major ticks
      ctx.strokeStyle = '#F1F5F9';
      ctx.lineWidth = 0.85;
      ctx.beginPath();
      for (const tk of S.ticksX) { ctx.moveTo(Math.round(tk.x) + 0.5, padT); ctx.lineTo(Math.round(tk.x) + 0.5, padT + plotH); }
      for (const tk of S.ticksY) { ctx.moveTo(padL, Math.round(tk.y) + 0.5); ctx.lineTo(padL + plotW, Math.round(tk.y) + 0.5); }
      ctx.stroke();

      // TOP MARGIN: Protein A Pfam domain track (Teal) + Marginal contact-hotspot histogram
      for (const seg of mapX.segments) {
        roundRect(ctx, padL + seg.px0, S.domAY, seg.pxLen, S.domAH, 3.5);
        ctx.fillStyle = '#F1F5F9';
        ctx.fill();
        ctx.strokeStyle = '#E2E8F0';
        ctx.lineWidth = 0.7;
        ctx.stroke();
        for (const dm of meta.domainsA) {
          const lo = Math.max(dm.start, seg.start), hi = Math.min(dm.end, seg.end);
          if (lo > hi) continue;
          const sx = padL + mapX.resEdgeToPx(lo, false), ex = padL + mapX.resEdgeToPx(hi, true);
          const bw = Math.max(3, ex - sx);
          roundRect(ctx, sx, S.domAY, bw, S.domAH, 3);
          ctx.fillStyle = '#D6F0EC';
          ctx.fill();
          ctx.strokeStyle = '#0F766E';
          ctx.lineWidth = 0.8;
          ctx.stroke();
          st.layout.domHitsA.push({ x: sx, y: S.domAY, w: bw, h: S.domAH, dm });
        }
      }
      ctx.font = '600 9.5px "IBM Plex Sans", system-ui, sans-serif';
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'center';
      for (const seg of mapX.segments) {
        for (const g of groupDomainBlocks(meta.domainsA)) {
          const lo = Math.max(g.start, seg.start), hi = Math.min(g.end, seg.end);
          if (lo > hi) continue;
          const sx = padL + mapX.resEdgeToPx(lo, false), ex = padL + mapX.resEdgeToPx(hi, true);
          const bw = ex - sx;
          const lbl = g.count > 1 && lo === g.start && hi === g.end ? `${g.short} ×${g.count}` : g.short;
          const tw = ctx.measureText(lbl).width;
          if (bw >= tw + 8) {
            const cx = (sx + ex) / 2;
            if (g.count > 1) {
              ctx.fillStyle = '#E6F7F5';
              roundRect(ctx, cx - tw / 2 - 3, S.domAY + 1.5, tw + 6, S.domAH - 3, 2);
              ctx.fill();
            }
            ctx.fillStyle = '#0A4D46';
            ctx.fillText(lbl, cx, S.domAY + S.domAH / 2 + 0.5);
          }
        }
      }

      // Top marginal contact-hotspot bars (Teal, growing upward from plot top spine)
      ctx.strokeStyle = '#E2E8F0';
      ctx.lineWidth = 0.75;
      ctx.beginPath();
      for (const seg of mapX.segments) { ctx.moveTo(padL + seg.px0, S.histAY0 + 0.5); ctx.lineTo(padL + seg.px1, S.histAY0 + 0.5); }
      ctx.stroke();
      const barWA = Math.max(2.2, Math.min(7.5, mapX.avgPxPerRes * 0.76));
      for (const [r, cnt] of S.degA) {
        const px = xOf(r);
        if (px == null) continue;
        const bh = Math.max(2.5, (cnt / S.maxDegA) * S.histAMaxH);
        const inSub = !S.hasSubset || S.degActA.has(r);
        ctx.fillStyle = inSub ? 'rgba(15, 118, 110, 0.74)' : 'rgba(15, 118, 110, 0.16)';
        roundRect(ctx, px - barWA / 2, S.histAY0 - bh, barWA, bh, Math.min(1.5, barWA / 2));
        ctx.fill();
      }

      // RIGHT MARGIN: Marginal contact-hotspot histogram (Coral) + Protein B Pfam domain track
      ctx.strokeStyle = '#E2E8F0';
      ctx.lineWidth = 0.75;
      ctx.beginPath();
      for (const seg of mapY.segments) { ctx.moveTo(S.histBX0 - 0.5, padT + seg.px0); ctx.lineTo(S.histBX0 - 0.5, padT + seg.px1); }
      ctx.stroke();
      const barHB = Math.max(2.2, Math.min(7.5, mapY.avgPxPerRes * 0.76));
      for (const [r, cnt] of S.degB) {
        const py = yOf(r);
        if (py == null) continue;
        const bw = Math.max(2.5, (cnt / S.maxDegB) * S.histBMaxW);
        const inSub = !S.hasSubset || S.degActB.has(r);
        ctx.fillStyle = inSub ? 'rgba(194, 65, 12, 0.72)' : 'rgba(194, 65, 12, 0.16)';
        roundRect(ctx, S.histBX0, py - barHB / 2, bw, barHB, Math.min(1.5, barHB / 2));
        ctx.fill();
      }

      for (const seg of mapY.segments) {
        roundRect(ctx, S.domBX, padT + seg.px0, S.domBW, seg.pxLen, 3.5);
        ctx.fillStyle = '#F1F5F9';
        ctx.fill();
        ctx.strokeStyle = '#E2E8F0';
        ctx.lineWidth = 0.7;
        ctx.stroke();
        for (const dm of meta.domainsB) {
          const lo = Math.max(dm.start, seg.start), hi = Math.min(dm.end, seg.end);
          if (lo > hi) continue;
          const sy = padT + mapY.resEdgeToPx(lo, false), ey = padT + mapY.resEdgeToPx(hi, true);
          const bh = Math.max(3, ey - sy);
          roundRect(ctx, S.domBX, sy, S.domBW, bh, 3);
          ctx.fillStyle = '#FBE3DA';
          ctx.fill();
          ctx.strokeStyle = '#C2410C';
          ctx.lineWidth = 0.8;
          ctx.stroke();
          st.layout.domHitsB.push({ x: S.domBX, y: sy, w: S.domBW, h: bh, dm });
        }
      }
      ctx.font = '600 9.5px "IBM Plex Sans", system-ui, sans-serif';
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'center';
      for (const seg of mapY.segments) {
        for (const g of groupDomainBlocks(meta.domainsB)) {
          const lo = Math.max(g.start, seg.start), hi = Math.min(g.end, seg.end);
          if (lo > hi) continue;
          const sy = padT + mapY.resEdgeToPx(lo, false), ey = padT + mapY.resEdgeToPx(hi, true);
          const bh = ey - sy;
          const lbl = g.count > 1 && lo === g.start && hi === g.end ? `${g.short} ×${g.count}` : g.short;
          const tw = ctx.measureText(lbl).width;
          if (bh >= tw + 8) {
            const cy = (sy + ey) / 2;
            ctx.save();
            ctx.translate(S.domBX + S.domBW / 2 + 0.5, cy);
            ctx.rotate(Math.PI / 2);
            if (g.count > 1) {
              ctx.fillStyle = '#FEF2EE';
              roundRect(ctx, -tw / 2 - 3, -(S.domBW - 3) / 2, tw + 6, S.domBW - 3, 2);
              ctx.fill();
            }
            ctx.fillStyle = '#8C2D11';
            ctx.fillText(lbl, 0, 0);
            ctx.restore();
          }
        }
      }

      // Clip interior for soft patch envelopes, precision discs, callouts, crosshairs, brush
      ctx.save();
      ctx.beginPath();
      ctx.rect(padL, padT, plotW, plotH);
      ctx.clip();

      // 1. Soft organic patch envelopes (under discs — clean translucent wash + hairline solid contour)
      for (const env of S.envelopes) {
        ctx.save();
        roundRect(ctx, env.bx0, env.by0, env.bw, env.bh, 10);
        ctx.fillStyle = rgbWithAlpha(env.col, env.isEmph ? 0.11 : 0.05);
        ctx.fill();
        ctx.strokeStyle = rgbWithAlpha(env.col, env.isEmph ? 0.72 : 0.22);
        ctx.lineWidth = env.isEmph ? 1.35 : 0.9;
        ctx.stroke();
        ctx.restore();
      }

      // 2. Precision circular contact discs (PAE color × Model reproducibility radius)
      for (let i = 0; i < S.pts.length; i++) {
        const pt = S.pts[i];
        ctx.globalAlpha = pt.dimmed ? 0.14 : 0.96;
        ctx.beginPath();
        ctx.arc(pt.cx, pt.cy, pt.r, 0, Math.PI * 2);
        ctx.fillStyle = pt.col;
        ctx.fill();
        if (!pt.dimmed) {
          ctx.strokeStyle = 'rgba(255,255,255,0.88)';
          ctx.lineWidth = pt.r >= 4.4 ? 1.0 : 0.75;
          ctx.stroke();
          if (pt.lightOutline) {
            ctx.beginPath();
            ctx.arc(pt.cx, pt.cy, pt.r, 0, Math.PI * 2);
            ctx.strokeStyle = 'rgba(11,37,69,0.22)';
            ctx.lineWidth = 0.55;
            ctx.stroke();
          }
        }
      }
      ctx.globalAlpha = 1;

      // 3. Sleek rounded patch pill tags (P1..P4)
      for (const env of S.envelopes) {
        if (!env.tag) continue;
        const { tag, tagW, tagH, isEmph, col, p } = env;
        roundRect(ctx, tag.x, tag.y, tagW, tagH, 7);
        ctx.fillStyle = isEmph ? col : 'rgba(255,255,255,0.92)';
        ctx.fill();
        ctx.strokeStyle = isEmph ? col : 'rgba(148,163,184,0.52)';
        ctx.lineWidth = 0.8;
        ctx.stroke();
        ctx.font = '700 8.8px "IBM Plex Sans", system-ui, sans-serif';
        ctx.fillStyle = isEmph ? '#fff' : '#334155';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(p.id, tag.x + tagW / 2, tag.y + tagH / 2 + 0.5);
      }

      // 4. Non-overlapping color-coded top-anchor residue callouts (Labels toggle)
      for (const c of S.callouts) {
        if (st.hoveredContact === c.k) continue;
        ctx.save();
        ctx.strokeStyle = 'rgba(100,116,139,0.68)';
        ctx.lineWidth = 0.85;
        ctx.beginPath();
        ctx.moveTo(c.sx, c.sy);
        ctx.lineTo(c.ex, c.ey);
        ctx.stroke();

        roundRect(ctx, c.x, c.y, c.w, c.h, 4);
        ctx.fillStyle = 'rgba(255,255,255,0.94)';
        ctx.fill();
        ctx.strokeStyle = 'rgba(148,163,184,0.52)';
        ctx.lineWidth = 0.75;
        ctx.stroke();

        ctx.font = '600 9.5px "IBM Plex Sans", system-ui, sans-serif';
        ctx.textBaseline = 'middle';
        ctx.textAlign = 'left';
        const wA = ctx.measureText(c.lblA).width;
        const wDash = ctx.measureText('–').width;
        const wB = ctx.measureText(c.lblB).width;
        const tx = c.x + (c.w - (wA + wDash + wB)) / 2;
        const ty = c.y + c.h / 2 + 0.5;
        ctx.fillStyle = '#0F766E';
        ctx.fillText(c.lblA, tx, ty);
        ctx.fillStyle = '#94A3B8';
        ctx.fillText('–', tx + wA, ty);
        ctx.fillStyle = '#C2410C';
        ctx.fillText(c.lblB, tx + wA + wDash, ty);
        ctx.restore();
      }

      // 5. Hover / Pinned crosshairs & crisp selection ring
      let hairX = null, hairY = null, hairRA = null, hairRB = null;
      const focusK = st.hoveredContact != null ? st.hoveredContact : st.pinnedContact;
      if (focusK != null) {
        hairX = xOf(d.res_i[focusK]); hairY = yOf(d.res_j[focusK]);
        hairRA = d.res_i[focusK]; hairRB = d.res_j[focusK];
      } else if (st.hoveredAxis) {
        hairX = xOf(st.hoveredAxis.rA); hairY = yOf(st.hoveredAxis.rB);
        hairRA = st.hoveredAxis.rA; hairRB = st.hoveredAxis.rB;
      }

      if (hairX != null && hairY != null) {
        ctx.save();
        ctx.strokeStyle = 'rgba(15, 23, 42, 0.28)';
        ctx.lineWidth = 0.9;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(Math.round(hairX) + 0.5, padT); ctx.lineTo(Math.round(hairX) + 0.5, padT + plotH);
        ctx.moveTo(padL, Math.round(hairY) + 0.5); ctx.lineTo(padL + plotW, Math.round(hairY) + 0.5);
        ctx.stroke();
        ctx.setLineDash([]);
        if (focusK != null) {
          const fpt = S.ptByK.get(focusK);
          const rr = (fpt ? fpt.r : S.maxR) + 3.0;
          ctx.beginPath();
          ctx.arc(hairX, hairY, rr + 1.2, 0, Math.PI * 2);
          ctx.strokeStyle = 'rgba(255,255,255,0.92)';
          ctx.lineWidth = 2.6;
          ctx.stroke();
          ctx.beginPath();
          ctx.arc(hairX, hairY, rr, 0, Math.PI * 2);
          ctx.strokeStyle = '#0B2545';
          ctx.lineWidth = 1.9;
          ctx.stroke();
        }
        ctx.restore();
      }
      if (st.pinnedContact != null && st.pinnedContact !== st.hoveredContact) {
        const px = xOf(d.res_i[st.pinnedContact]), py = yOf(d.res_j[st.pinnedContact]);
        if (px != null && py != null) {
          const ppt = S.ptByK.get(st.pinnedContact);
          const rr = (ppt ? ppt.r : S.maxR) + 3.2;
          ctx.save();
          ctx.strokeStyle = '#154E7A';
          ctx.lineWidth = 2.0;
          ctx.beginPath();
          ctx.arc(px, py, rr, 0, Math.PI * 2);
          ctx.stroke();
          ctx.restore();
        }
      }

      // Active drag marquee (zoom or 3D brush select)
      if (st.drag && st.drag.moved) {
        const rx = Math.min(st.drag.x0, st.drag.x1), ry = Math.min(st.drag.y0, st.drag.y1);
        const rw = Math.abs(st.drag.x1 - st.drag.x0), rh = Math.abs(st.drag.y1 - st.drag.y0);
        const isBrush = st.drag.kind === 'brush';
        ctx.fillStyle = isBrush ? 'rgba(15, 118, 110, 0.14)' : 'rgba(21, 78, 122, 0.11)';
        ctx.fillRect(rx, ry, rw, rh);
        ctx.strokeStyle = isBrush ? '#0F766E' : '#154E7A';
        ctx.lineWidth = 1.4;
        ctx.setLineDash(isBrush ? [] : [4, 2]);
        ctx.strokeRect(rx, ry, rw, rh);
        ctx.setLineDash([]);
        if (isBrush && rw > 12 && rh > 12) {
          const tag = `${st.drag.count} contacts → 3D`;
          ctx.font = '600 10px "IBM Plex Mono", monospace';
          const tw = ctx.measureText(tag).width + 10;
          const tx = Math.min(padL + plotW - tw - 4, rx + 4);
          const ty = Math.max(padT + 4, ry - 20);
          ctx.fillStyle = '#0F766E';
          roundRect(ctx, tx, ty, tw, 17, 4);
          ctx.fill();
          ctx.fillStyle = '#fff';
          ctx.textAlign = 'left';
          ctx.textBaseline = 'middle';
          ctx.fillText(tag, tx + 5, ty + 8.5);
        }
      }
      ctx.restore();

      // Publication Spines: delicate top/right hairlines + crisp dark-slate Left & Bottom L-axis
      ctx.strokeStyle = '#E2E8F0';
      ctx.lineWidth = 0.85;
      ctx.beginPath();
      ctx.moveTo(padL, padT + 0.5); ctx.lineTo(padL + plotW, padT + 0.5);
      ctx.moveTo(padL + plotW - 0.5, padT); ctx.lineTo(padL + plotW - 0.5, padT + plotH);
      ctx.stroke();

      ctx.strokeStyle = '#334155';
      ctx.lineWidth = 1.15;
      ctx.beginPath();
      ctx.moveTo(padL + 0.5, padT);
      ctx.lineTo(padL + 0.5, padT + plotH - 0.5);
      ctx.lineTo(padL + plotW, padT + plotH - 0.5);
      ctx.stroke();

      // Broken-axis '//' marks on X and Y spines
      for (const g of mapX.gutters) drawBreakMarkX(ctx, padL + (g.px0 + g.px1) / 2, padT + plotH);
      for (const g of mapY.gutters) drawBreakMarkY(ctx, padL, padT + (g.px0 + g.px1) / 2);

      // Outward numeric axis ticks flush against Bottom & Left spines
      ctx.font = compact ? '500 9.5px "IBM Plex Mono", monospace' : '500 10px "IBM Plex Mono", monospace';
      ctx.fillStyle = '#475569';
      ctx.strokeStyle = '#475569';
      ctx.lineWidth = 1;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'top';
      for (const tk of S.ticksX) {
        const tx = Math.round(tk.x) + 0.5;
        ctx.beginPath(); ctx.moveTo(tx, padT + plotH); ctx.lineTo(tx, padT + plotH + 4); ctx.stroke();
        ctx.fillText(String(tk.r), tx, padT + plotH + 6);
      }

      ctx.textAlign = 'right';
      ctx.textBaseline = 'middle';
      for (const tk of S.ticksY) {
        const ty = Math.round(tk.y) + 0.5;
        ctx.beginPath(); ctx.moveTo(padL, ty); ctx.lineTo(padL - 4, ty); ctx.stroke();
        ctx.fillText(String(tk.r), padL - 7, ty);
      }

      // Axis-pinned coordinate badges on Bottom & Left spines during hover/pin
      if (hairX != null && hairRA != null && hairX >= padL && hairX <= padL + plotW) {
        const lbl = String(hairRA);
        ctx.font = '600 9.5px "IBM Plex Mono", monospace';
        const bw = Math.max(22, ctx.measureText(lbl).width + 8), bh = 15;
        const bx = Math.max(padL, Math.min(padL + plotW - bw, hairX - bw / 2));
        ctx.fillStyle = '#0B2545';
        roundRect(ctx, bx, padT + plotH + 3, bw, bh, 3.5);
        ctx.fill();
        ctx.fillStyle = '#fff';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(lbl, bx + bw / 2, padT + plotH + 3 + bh / 2 + 0.5);
      }
      if (hairY != null && hairRB != null && hairY >= padT && hairY <= padT + plotH) {
        const lbl = String(hairRB);
        ctx.font = '600 9.5px "IBM Plex Mono", monospace';
        const bw = Math.max(22, ctx.measureText(lbl).width + 8), bh = 15;
        const bx = Math.max(18, padL - bw - 5);
        const by = Math.max(padT, Math.min(padT + plotH - bh, hairY - bh / 2));
        ctx.fillStyle = '#0B2545';
        roundRect(ctx, bx, by, bw, bh, 3.5);
        ctx.fill();
        ctx.fillStyle = '#fff';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(lbl, bx + bw / 2, by + bh / 2 + 0.5);
      }

      // Centered publication axis titles (Bottom = Protein A Teal, Left = Protein B Coral)
      const aMain = `${meta.geneA} residue`;
      const aSub = ` (${meta.lenA} aa)`;
      ctx.font = '700 11px "IBM Plex Sans", system-ui, sans-serif';
      const wAM = ctx.measureText(aMain).width;
      ctx.font = '500 10px "IBM Plex Sans", system-ui, sans-serif';
      const wAS = ctx.measureText(aSub).width;
      const aX0 = padL + plotW / 2 - (wAM + wAS) / 2;
      const aY = H - 10;
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'left';
      ctx.font = '700 11px "IBM Plex Sans", system-ui, sans-serif';
      ctx.fillStyle = '#0F766E';
      ctx.fillText(aMain, aX0, aY);
      ctx.font = '500 10px "IBM Plex Sans", system-ui, sans-serif';
      ctx.fillStyle = '#64748B';
      ctx.fillText(aSub, aX0 + wAM, aY);

      const bMain = `${meta.geneB} residue`;
      const bSub = ` (${meta.lenB} aa)`;
      ctx.font = '700 11px "IBM Plex Sans", system-ui, sans-serif';
      const wBM = ctx.measureText(bMain).width;
      ctx.font = '500 10px "IBM Plex Sans", system-ui, sans-serif';
      const wBS = ctx.measureText(bSub).width;
      ctx.save();
      ctx.translate(compact ? 11 : 13, padT + plotH / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'left';
      const bX0 = -(wBM + wBS) / 2;
      ctx.font = '700 11px "IBM Plex Sans", system-ui, sans-serif';
      ctx.fillStyle = '#C2410C';
      ctx.fillText(bMain, bX0, 0);
      ctx.font = '500 10px "IBM Plex Sans", system-ui, sans-serif';
      ctx.fillStyle = '#64748B';
      ctx.fillText(bSub, bX0 + wBM, 0);
      ctx.restore();
    }

    // Active-lens colored Domain Contact Map: straight residue-to-residue lines (default) or smooth patch ribbons
    function renderBridge() {
      const svg = q('[data-l2d="bridge-svg"]');
      const stage = q('[data-l2d="bridge-stage"]');
      if (!svg || !stage) return;

      const isLines = st.bridgeStyle === 'lines';
      const isShared = st.bridgeScale === 'shared';
      stage.classList.toggle('is-lines', isLines);

      const W = Math.max(280, Math.floor(stage.clientWidth) - 10);
      const padL = 10, padR = 10;
      const barW = Math.max(120, W - padL - padR);
      const sharedDen = Math.max(1, Math.max(meta.lenA, meta.lenB) - 1);
      const xA = (r) => padL + ((r - 1) / (isShared ? sharedDen : Math.max(1, meta.lenA - 1))) * barW;
      const xB = (r) => padL + ((r - 1) / (isShared ? sharedDen : Math.max(1, meta.lenB - 1))) * barW;
      const barAW = isShared ? ((meta.lenA - 1) / sharedDen) * barW : barW;
      const barBW = isShared ? ((meta.lenB - 1) / sharedDen) * barW : barW;
      const act = Array.from(activeIndices());
      const M = Math.max(1, meta.maxModels);

      const placeDomainLabels = (doms, xFn, yText, color) => {
        const placed = [];
        const out = [];
        for (const g of groupDomainBlocks(doms)) {
          const sx = xFn(g.start), ex = xFn(g.end);
          const lbl = g.count > 1 ? `${g.short}×${g.count}` : g.short;
          const lw = lbl.length * 5.0 + 4;
          const rawCx = (sx + ex) / 2;
          const cx = Math.max(padL + lw / 2, Math.min(W - padR - lw / 2, rawCx));
          if (placed.some((p) => !(cx + lw / 2 + 4 < p[0] || cx - lw / 2 - 4 > p[1]))) continue;
          placed.push([cx - lw / 2, cx + lw / 2]);
          out.push(`<text x="${cx.toFixed(1)}" y="${yText}" text-anchor="middle" font-family="IBM Plex Sans, sans-serif" font-size="8.6" font-weight="700" fill="${color}" pointer-events="none">${escHtml(lbl)}</text>`);
        }
        return out;
      };

      if (isLines) {
        const H = 196;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        const yA = 34, barH = 12, yB = 134;
        const yLineTop = yA + barH + 0.5; // flush with bottom rim of top bar
        const yLineBot = yB - 0.5;        // flush with top rim of bottom bar
        const yDotTop = yA + barH;        // inner rim for active hover/pin dot
        const yDotBot = yB;               // inner rim for active hover/pin dot
        const yAxis = 164;
        const focusK = st.hoveredContact != null ? st.hoveredContact : st.pinnedContact;
        const els = [];

        // Top header row: Protein A name + sleek Consistency line-width legend (when M > 1)
        els.push(`<text x="${padL}" y="12.5" font-family="IBM Plex Sans, sans-serif" font-size="11" font-weight="700" fill="#0F766E">${escHtml(meta.geneA)} <tspan font-weight="600" fill="#0F172A" font-family="IBM Plex Mono, monospace" font-size="9.5">1–${meta.lenA} aa</tspan></text>`);
        if (M > 1) {
          const tiers = M === 5 ? [1, 3, 5] : [1, M];
          let rx = W - padR;
          for (let i = tiers.length - 1; i >= 0; i--) {
            const tr = tiers[i];
            const tLbl = `${tr}/${M}`;
            const tW = tLbl.length * 5.2;
            const tx = rx - tW;
            const lx1 = tx - 3, lx0 = lx1 - 12;
            const sw = (0.75 + 1.45 * ((tr - 1) / (M - 1))).toFixed(2);
            els.push(`<text x="${rx.toFixed(1)}" y="12" text-anchor="end" font-family="IBM Plex Mono, monospace" font-size="9" font-weight="600" fill="#0F172A">${tLbl}</text>`);
            els.push(`<line x1="${lx0.toFixed(1)}" y1="8.8" x2="${lx1.toFixed(1)}" y2="8.8" stroke="#334155" stroke-width="${sw}" stroke-linecap="round"/>`);
            rx = lx0 - 8;
          }
          els.push(`<text x="${rx.toFixed(1)}" y="12" text-anchor="end" font-family="IBM Plex Sans, sans-serif" font-size="9" font-weight="700" fill="#0F172A">Models</text>`);
        }

        // Compute ruler ticks early so faint architectural gridlines align seamlessly behind bars & lines
        let rulerTicks = [];
        if (isShared) {
          const maxLen = Math.max(meta.lenA, meta.lenB);
          const rawStep = maxLen / 6;
          const niceSteps = [20, 25, 50, 100, 150, 200, 250, 500, 1000, 2000];
          const step = niceSteps.find((s) => s >= rawStep) || Math.ceil(rawStep / 500) * 500;
          rulerTicks.push(1);
          for (let v = step; v < maxLen - step * 0.28; v += step) rulerTicks.push(v);
          rulerTicks.push(maxLen);
          for (const tk of rulerTicks) {
            const tx = padL + ((tk - 1) / sharedDen) * barW;
            els.push(`<line x1="${tx.toFixed(1)}" y1="${yA - 3}" x2="${tx.toFixed(1)}" y2="${yAxis}" stroke="#F1F5F9" stroke-width="0.85" pointer-events="none"/>`);
          }
        }

        // Domain labels cleanly outside the bars (never colliding with residue dots)
        els.push(...placeDomainLabels(meta.domainsA, xA, 28, '#0A4D46'));

        // Density-adaptive transparency & delicate line weights (airy at both 50 and 600+ contacts)
        const nAct = act.length;
        const [wMin, wMax] = nAct > 250 ? [0.45, 1.15] : nAct > 100 ? [0.60, 1.45] : nAct > 40 ? [0.70, 1.85] : [0.85, 2.25];
        const [aMin, aMax] = nAct > 300 ? [0.07, 0.17] : nAct > 120 ? [0.12, 0.27] : nAct > 45 ? [0.22, 0.44] : [0.38, 0.68];
        const dimOp = nAct > 100 ? 0.04 : 0.08;

        const orderedK = [...act].sort((k1, k2) => {
          if (d.n_ranks[k1] !== d.n_ranks[k2]) return d.n_ranks[k1] - d.n_ranks[k2];
          if (st.lens === 'plddt') return contactMinPlddt(d, k1) - contactMinPlddt(d, k2);
          if (st.lens === 'asymmetry') return Math.abs(d.pae_ij[k1] - d.pae_ji[k1]) - Math.abs(d.pae_ij[k2] - d.pae_ji[k2]);
          return d.pae[k2] - d.pae[k1];
        });
        const lineEls = [];
        for (const k of orderedK) {
          const xa = xA(d.res_i[k]), xb = xB(d.res_j[k]);
          const col = bridgeLineColor(d, k, st.lens, M);
          const frac = M > 1 ? (d.n_ranks[k] - 1) / (M - 1) : 1;
          const sw = wMin + (wMax - wMin) * frac;
          const baseOp = aMin + (aMax - aMin) * frac;
          const op = focusK != null ? (k === focusK ? 0.96 : dimOp) : baseOp;
          lineEls.push(`<line class="l2d-cline" data-k="${k}" x1="${xa.toFixed(1)}" y1="${yLineTop.toFixed(1)}" x2="${xb.toFixed(1)}" y2="${yLineBot.toFixed(1)}" stroke="${col}" stroke-width="${sw.toFixed(2)}" stroke-opacity="${op.toFixed(2)}" stroke-linecap="round"/>`);
        }

        // Intact rounded domain bars (zero lines piercing inside the boxes)
        const barEls = [];
        barEls.push(`<rect x="${padL}" y="${yA}" width="${Math.max(6, barAW).toFixed(1)}" height="${barH}" rx="6" fill="#F4F7FA" stroke="#CBD5E1" stroke-width="0.7"/>`);
        for (const dm of meta.domainsA) {
          const sx = xA(dm.start), ex = xA(dm.end);
          barEls.push(`<rect x="${sx.toFixed(1)}" y="${yA}" width="${Math.max(3, ex - sx).toFixed(1)}" height="${barH}" rx="5" fill="#E0F2EF" stroke="#0F766E" stroke-width="0.75"><title>${escHtml(dm.name)} ${dm.start}–${dm.end}</title></rect>`);
        }
        barEls.push(`<rect x="${padL}" y="${yB}" width="${Math.max(6, barBW).toFixed(1)}" height="${barH}" rx="6" fill="#F4F7FA" stroke="#CBD5E1" stroke-width="0.7"/>`);
        for (const dm of meta.domainsB) {
          const sx = xB(dm.start), ex = xB(dm.end);
          barEls.push(`<rect x="${sx.toFixed(1)}" y="${yB}" width="${Math.max(3, ex - sx).toFixed(1)}" height="${barH}" rx="5" fill="#FCEAE3" stroke="#C2410C" stroke-width="0.75"><title>${escHtml(dm.name)} ${dm.start}–${dm.end}</title></rect>`);
        }
        els.push(...barEls, ...lineEls);

        // Live focus highlight line with crisp white halo (no resting dots cluttering bar edges)
        if (focusK != null) {
          const xa = xA(d.res_i[focusK]), xb = xB(d.res_j[focusK]);
          const fCol = bridgeLineColor(d, focusK, st.lens, M);
          els.push(`<line x1="${xa.toFixed(1)}" y1="${yDotTop.toFixed(1)}" x2="${xb.toFixed(1)}" y2="${yDotBot.toFixed(1)}" stroke="#FFFFFF" stroke-width="4.4" stroke-opacity="0.92" stroke-linecap="round" pointer-events="none"/>`);
          els.push(`<line x1="${xa.toFixed(1)}" y1="${yDotTop.toFixed(1)}" x2="${xb.toFixed(1)}" y2="${yDotBot.toFixed(1)}" stroke="${fCol}" stroke-width="2.4" stroke-linecap="round" pointer-events="none"/>`);
          els.push(`<circle cx="${xa.toFixed(1)}" cy="${yDotTop.toFixed(1)}" r="3.4" fill="#0F766E" stroke="#FFFFFF" stroke-width="1.2" pointer-events="none"/>`);
          els.push(`<circle cx="${xb.toFixed(1)}" cy="${yDotBot.toFixed(1)}" r="3.4" fill="#C2410C" stroke="#FFFFFF" stroke-width="1.2" pointer-events="none"/>`);
        }

        // Domain B labels cleanly below bar B
        els.push(...placeDomainLabels(meta.domainsB, xB, 158, '#8C2D11'));

        // Residue ruler (1:1 shared scale) or fit end ticks
        if (isShared) {
          const maxLen = Math.max(meta.lenA, meta.lenB);
          els.push(`<line x1="${padL}" y1="${yAxis}" x2="${padL + barW}" y2="${yAxis}" stroke="#334155" stroke-width="0.9"/>`);
          for (const tk of rulerTicks) {
            const tx = padL + ((tk - 1) / sharedDen) * barW;
            const anchor = tk === 1 ? 'start' : tk === maxLen ? 'end' : 'middle';
            els.push(`<line x1="${tx.toFixed(1)}" y1="${yAxis}" x2="${tx.toFixed(1)}" y2="${yAxis + 3.5}" stroke="#334155" stroke-width="0.9"/>`);
            els.push(`<text x="${tx.toFixed(1)}" y="${yAxis + 12}" text-anchor="${anchor}" font-family="IBM Plex Mono, monospace" font-size="8.5" fill="#0F172A">${tk}</text>`);
          }
        } else {
          els.push(`<line x1="${padL}" y1="${yAxis}" x2="${padL + barW}" y2="${yAxis}" stroke="#94A3B8" stroke-width="0.75"/>`);
          els.push(`<text x="${padL}" y="${yAxis + 11.5}" text-anchor="start" font-family="IBM Plex Mono, monospace" font-size="8.5" fill="#0F172A">1</text>`);
          els.push(`<text x="${padL + barW}" y="${yAxis + 11.5}" text-anchor="end" font-family="IBM Plex Mono, monospace" font-size="8.5" fill="#0F172A">${meta.lenB} aa</text>`);
        }

        // Bottom row: Protein B name + scale label (dedicated row, zero overlap)
        const scaleNote = isShared ? '1:1 residue scale' : 'fit to width';
        els.push(`<text x="${padL}" y="${H - 5.5}" font-family="IBM Plex Sans, sans-serif" font-size="11" font-weight="700" fill="#C2410C">${escHtml(meta.geneB)} <tspan font-weight="600" fill="#0F172A" font-family="IBM Plex Mono, monospace" font-size="9.5">1–${meta.lenB} aa</tspan></text>`);
        els.push(`<text x="${W - padR}" y="${H - 5.5}" text-anchor="end" font-family="IBM Plex Sans, sans-serif" font-size="9" font-weight="600" fill="#0F172A">${scaleNote}</text>`);

        if (!act.length) {
          els.push(`<text x="${W / 2}" y="${(yLineTop + yLineBot) / 2 + 3}" text-anchor="middle" font-family="IBM Plex Sans, sans-serif" font-size="11.5" fill="#0F172A">No contacts pass filter</text>`);
        }

        svg.innerHTML = els.join('');

        svg.querySelectorAll('.l2d-cline').forEach((el) => {
          const k = +el.dataset.k;
          el.onclick = () => pinContact(k);
          el.onmouseenter = (ev) => {
            st.hoveredContact = k;
            renderMatrix();
            renderBridge();
            showTip(formatContactTooltip(k), ev.clientX, ev.clientY);
            if (typeof opts.onHover3D === 'function') opts.onHover3D({ resA: d.res_i[k], resB: d.res_j[k] });
          };
          el.onmousemove = (ev) => { showTip(formatContactTooltip(k), ev.clientX, ev.clientY); };
          el.onmouseleave = () => {
            st.hoveredContact = null;
            hideTip();
            renderMatrix();
            renderBridge();
            if (typeof opts.onHover3D === 'function') opts.onHover3D(null);
          };
        });
        return;
      }

      // Smooth patch ribbons mode
      const H = 136;
      svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
      const yA = 23, yB = 100, barH = 13;
      const yRibTop = yA + barH + 4, yRibBot = yB - 4;
      const ym = (yRibTop + yRibBot) / 2;

      const els = [];
      els.push(`<text x="${padL}" y="13" font-family="IBM Plex Sans, sans-serif" font-size="11" font-weight="700" fill="#0F766E">${escHtml(meta.geneA)} <tspan font-weight="600" fill="#0F172A" font-family="IBM Plex Mono, monospace" font-size="9.5">1–${meta.lenA} aa</tspan></text>`);
      els.push(`<text x="${padL}" y="${H - 4}" font-family="IBM Plex Sans, sans-serif" font-size="11" font-weight="700" fill="#C2410C">${escHtml(meta.geneB)} <tspan font-weight="600" fill="#0F172A" font-family="IBM Plex Mono, monospace" font-size="9.5">1–${meta.lenB} aa</tspan></text>`);

      const activePid = st.selectedPatchId || st.hoveredPatchId;
      const ordered = [...st.patches].sort((p, q) => (p.maxRanks - q.maxRanks) || (q.meanPae - p.meanPae));
      for (const p of ordered) {
        let a0 = xA(p.spanA[0]), a1 = xA(p.spanA[1]);
        let b0 = xB(p.spanB[0]), b1 = xB(p.spanB[1]);
        if (a1 - a0 < 5) { const m = (a0 + a1) / 2; a0 = m - 2.5; a1 = m + 2.5; }
        if (b1 - b0 < 5) { const m = (b0 + b1) / 2; b0 = m - 2.5; b1 = m + 2.5; }

        const isEmph = activePid === p.id;
        const isDim = activePid && activePid !== p.id;
        const col = patchLensColor(p, st.lens, d.paeCutoff, meta.maxModels);
        const confFactor = st.lens === 'asymmetry'
          ? Math.min(1, 0.35 + Math.abs(p.meanPaeAB - p.meanPaeBA) / 4.5)
          : st.lens === 'plddt'
            ? Math.max(0.25, Math.min(1, (Math.min(p.meanPlddtA || 0, p.meanPlddtB || 0) - 35) / 60))
            : Math.max(0.15, p.meanClis) * (0.45 + 0.55 * (p.maxRanks / Math.max(1, meta.maxModels)));
        const baseOp = Math.min(0.46, 0.14 + 0.32 * confFactor);
        const op = isEmph ? 0.68 : isDim ? 0.06 : baseOp;
        const sOp = isEmph ? 0.92 : isDim ? 0.12 : Math.min(0.72, 0.24 + 0.44 * confFactor);
        const pathD = `M ${a0.toFixed(1)} ${yRibTop} L ${a1.toFixed(1)} ${yRibTop} C ${a1.toFixed(1)} ${ym.toFixed(1)}, ${b1.toFixed(1)} ${ym.toFixed(1)}, ${b1.toFixed(1)} ${yRibBot} L ${b0.toFixed(1)} ${yRibBot} C ${b0.toFixed(1)} ${ym.toFixed(1)}, ${a0.toFixed(1)} ${ym.toFixed(1)}, ${a0.toFixed(1)} ${yRibTop} Z`;
        els.push(`<path class="l2d-ribbon" data-pid="${escHtml(p.id)}" d="${pathD}" fill="${col}" fill-opacity="${op.toFixed(2)}" stroke="${col}" stroke-opacity="${sOp.toFixed(2)}" stroke-width="${isEmph ? 1.4 : 0.7}"/>`);
      }

      els.push(`<rect x="${padL}" y="${yA}" width="${Math.max(6, barAW).toFixed(1)}" height="${barH}" rx="4" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="0.75"/>`);
      els.push(`<rect x="${padL}" y="${yB}" width="${Math.max(6, barBW).toFixed(1)}" height="${barH}" rx="4" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="0.75"/>`);

      for (const dm of meta.domainsA) {
        const sx = xA(dm.start), ex = xA(dm.end);
        els.push(`<rect x="${sx.toFixed(1)}" y="${yA}" width="${Math.max(2.5, ex - sx).toFixed(1)}" height="${barH}" rx="3" fill="#D6F0EC" stroke="#0F766E" stroke-width="0.75"><title>${escHtml(dm.name)} ${dm.start}–${dm.end}</title></rect>`);
      }
      for (const g of groupDomainBlocks(meta.domainsA)) {
        const sx = xA(g.start), ex = xA(g.end), bw = ex - sx;
        const lbl = g.count > 1 ? `${g.short}×${g.count}` : g.short;
        const pw = lbl.length * 5.2 + 6;
        if (bw >= pw) {
          const cx = (sx + ex) / 2;
          if (g.count > 1) els.push(`<rect x="${(cx - pw / 2).toFixed(1)}" y="${yA + 1.5}" width="${pw.toFixed(1)}" height="${barH - 3}" rx="2" fill="#E6F7F5" pointer-events="none"/>`);
          els.push(`<text x="${cx.toFixed(1)}" y="${yA + 9.4}" text-anchor="middle" font-family="IBM Plex Sans, sans-serif" font-size="8.5" font-weight="600" fill="#0A4D46" pointer-events="none">${escHtml(lbl)}</text>`);
        }
      }

      for (const dm of meta.domainsB) {
        const sx = xB(dm.start), ex = xB(dm.end);
        els.push(`<rect x="${sx.toFixed(1)}" y="${yB}" width="${Math.max(2.5, ex - sx).toFixed(1)}" height="${barH}" rx="3" fill="#FBE3DA" stroke="#C2410C" stroke-width="0.75"><title>${escHtml(dm.name)} ${dm.start}–${dm.end}</title></rect>`);
      }
      for (const g of groupDomainBlocks(meta.domainsB)) {
        const sx = xB(g.start), ex = xB(g.end), bw = ex - sx;
        const lbl = g.count > 1 ? `${g.short}×${g.count}` : g.short;
        const pw = lbl.length * 5.2 + 6;
        if (bw >= pw) {
          const cx = (sx + ex) / 2;
          if (g.count > 1) els.push(`<rect x="${(cx - pw / 2).toFixed(1)}" y="${yB + 1.5}" width="${pw.toFixed(1)}" height="${barH - 3}" rx="2" fill="#FEF2EE" pointer-events="none"/>`);
          els.push(`<text x="${cx.toFixed(1)}" y="${yB + 9.4}" text-anchor="middle" font-family="IBM Plex Sans, sans-serif" font-size="8.5" font-weight="600" fill="#8C2D11" pointer-events="none">${escHtml(lbl)}</text>`);
        }
      }

      const sA = new Set(), sB = new Set();
      for (let i = 0; i < act.length; i++) { sA.add(d.res_i[act[i]]); sB.add(d.res_j[act[i]]); }
      for (const r of sA) els.push(`<line x1="${xA(r).toFixed(1)}" y1="${yA + barH + 1}" x2="${xA(r).toFixed(1)}" y2="${yRibTop}" stroke="#0F766E" stroke-width="1.2" pointer-events="none"/>`);
      for (const r of sB) els.push(`<line x1="${xB(r).toFixed(1)}" y1="${yRibBot}" x2="${xB(r).toFixed(1)}" y2="${yB - 1}" stroke="#C2410C" stroke-width="1.2" pointer-events="none"/>`);

      const focusK = st.hoveredContact != null ? st.hoveredContact : st.pinnedContact;
      if (focusK != null) {
        const xa = xA(d.res_i[focusK]), xb = xB(d.res_j[focusK]);
        els.push(`<path d="M ${xa.toFixed(1)} ${yRibTop} C ${xa.toFixed(1)} ${ym.toFixed(1)}, ${xb.toFixed(1)} ${ym.toFixed(1)}, ${xb.toFixed(1)} ${yRibBot}" fill="none" stroke="#0B2545" stroke-width="2" pointer-events="none"/>`);
        els.push(`<circle cx="${xa.toFixed(1)}" cy="${yRibTop}" r="3.1" fill="#0F766E" stroke="#fff" stroke-width="1.2" pointer-events="none"/>`);
        els.push(`<circle cx="${xb.toFixed(1)}" cy="${yRibBot}" r="3.1" fill="#C2410C" stroke="#fff" stroke-width="1.2" pointer-events="none"/>`);
      }

      if (!st.patches.length) {
        els.push(`<text x="${W / 2}" y="${ym + 3}" text-anchor="middle" font-family="IBM Plex Sans, sans-serif" font-size="11.5" fill="#0F172A">No contacts pass filter</text>`);
      }

      svg.innerHTML = els.join('');

      svg.querySelectorAll('.l2d-ribbon').forEach((el) => {
        const pid = el.dataset.pid;
        const p = st.patches.find((x) => x.id === pid);
        el.onclick = () => selectPatch(pid);
        el.onmouseenter = (ev) => {
          st.hoveredPatchId = pid;
          renderMatrix();
          svg.querySelectorAll('.l2d-ribbon').forEach((r) => {
            const me = r.dataset.pid === pid;
            r.setAttribute('fill-opacity', me ? '0.72' : '0.08');
            r.setAttribute('stroke-width', me ? '1.5' : '0.6');
          });
          if (p) showTip(formatPatchTooltip(p), ev.clientX, ev.clientY);
        };
        el.onmousemove = (ev) => { if (p) showTip(formatPatchTooltip(p), ev.clientX, ev.clientY); };
        el.onmouseleave = () => {
          st.hoveredPatchId = null;
          hideTip();
          renderMatrix();
          renderBridge();
        };
      });
    }

    // Rich clamped tooltip with model indices [1,3] & plain-English directionality (Cand B upgrade)
    function formatContactTooltip(k) {
      const rA = d.res_i[k], rB = d.res_j[k];
      const aaA = meta.seqA ? meta.seqA[rA - 1] || '' : '';
      const aaB = meta.seqB ? meta.seqB[rB - 1] || '' : '';
      const dA = domainAt(meta.domainsA, rA), dB = domainAt(meta.domainsB, rB);
      const p = st.patchByContact.get(k);
      const mIdx = rankIndices(d.rank_mask[k]);
      const M = meta.maxModels;
      const dots = Array.from({ length: M }, (_, i) => i + 1).map((n) => `<i class="${mIdx.includes(n) ? 'on' : ''}"></i>`).join('');
      const diff = d.pae_ij[k] - d.pae_ji[k];
      const dirTxt = Math.abs(diff) < 0.75
        ? `Symmetric frames (Δ ${diff >= 0 ? '+' : ''}${diff.toFixed(1)} Å)`
        : diff < 0
          ? `${escHtml(meta.geneA)} frame tighter (Δ ${diff.toFixed(1)} Å)`
          : `${escHtml(meta.geneB)} frame tighter (Δ +${diff.toFixed(1)} Å)`;
      const pCol = p ? patchLensColor(p, st.lens, d.paeCutoff, meta.maxModels) : '#64748B';
      return `
        <div class="l2d-gt-h">
          <span class="l2d-gt-a">${escHtml(meta.geneA)} ${aaA}${rA}</span>
          <span style="color:#9FB3C8">↔</span>
          <span class="l2d-gt-b">${escHtml(meta.geneB)} ${aaB}${rB}</span>
        </div>
        <div class="l2d-gt-row"><span>Models</span><b>${d.n_ranks[k]}/${M} [${mIdx.join(',')}] <span class="l2d-gt-dots">${dots}</span></b></div>
        <div class="l2d-gt-row"><span>PAE mean / cLIS</span><b>${d.pae[k].toFixed(2)} Å · ${d.clis[k].toFixed(3)}</b></div>
        <div class="l2d-gt-row"><span>PAE A→B vs B→A</span><b>${d.pae_ij[k].toFixed(1)} vs ${d.pae_ji[k].toFixed(1)} Å</b></div>
        <div class="l2d-gt-row"><span>Directionality</span><b style="font-family:var(--sans)">${dirTxt}</b></div>
        <div class="l2d-gt-row"><span>pLDDT (A / B)</span><b>${d.plddt_i[k]} / ${d.plddt_j[k]}</b></div>
        <div class="l2d-gt-sub">${escHtml(dA ? dA.name : 'Outside Pfam')} ↔ ${escHtml(dB ? dB.name : 'Outside Pfam')}</div>
      `;
    }

    function formatPatchTooltip(p) {
      const domA = patchDomainTag(meta.domainsA, d.res_i, p.indices, meta.lenA);
      const domB = patchDomainTag(meta.domainsB, d.res_j, p.indices, meta.lenB);
      const diff = p.meanPaeAB - p.meanPaeBA;
      const dirTxt = Math.abs(diff) < 0.75
        ? 'Symmetric frames'
        : diff < 0 ? `${escHtml(meta.geneA)} frame tighter (Δ ${diff.toFixed(1)} Å)` : `${escHtml(meta.geneB)} frame tighter (Δ +${diff.toFixed(1)} Å)`;
      return `
        <div class="l2d-gt-h">
          <span class="l2d-gt-a">${escHtml(meta.geneA)} ${p.spanA[0]}–${p.spanA[1]}</span>
          <span style="color:#9FB3C8">↔</span>
          <span class="l2d-gt-b">${escHtml(meta.geneB)} ${p.spanB[0]}–${p.spanB[1]}</span>
        </div>
        <div class="l2d-gt-row"><span>Contacts / mean PAE</span><b>${p.nContacts} pairs · ${p.meanPae.toFixed(1)} Å</b></div>
        <div class="l2d-gt-row"><span>Domains</span><b style="font-family:var(--sans)">${escHtml(domA)} ↔ ${escHtml(domB)}</b></div>
        <div class="l2d-gt-row"><span>Models (max)</span><b>${p.maxRanks}/${meta.maxModels}</b></div>
        <div class="l2d-gt-row"><span>PAE A→B vs B→A</span><b>${p.meanPaeAB.toFixed(1)} vs ${p.meanPaeBA.toFixed(1)} Å</b></div>
        <div class="l2d-gt-row"><span>Directionality</span><b style="font-family:var(--sans)">${dirTxt}</b></div>
        <div class="l2d-gt-sub">Click ribbon to zoom &amp; highlight in 3D</div>
      `;
    }

    function renderAnchors() {
      const list = q('[data-l2d="anchors"]');
      const act = Array.from(activeIndices());
      const scope = (st.brushedIndices || st.selectedPatchId) ? `Selected · ${act.length}` : `${act.length}`;
      q('[data-l2d="anc-cnt"]').textContent = scope;
      const tBtn = q('[data-l2d="toggle-tbl"]');
      tBtn.textContent = `${st.showFullTable ? '▾ Hide' : '▸ View'} all ${act.length} contacts`;
      tBtn.setAttribute('aria-expanded', String(st.showFullTable));
      q('[data-l2d="anc-note"]').textContent = st.anchorSort === 'asym' ? 'Sorted by |ΔPAE|' : st.anchorSort === 'plddt' ? 'Sorted by min pLDDT' : 'Click row to inspect in 3D';

      if (!act.length) {
        list.innerHTML = `<div class="l2d-anc-empty">No contacts under current filter.</div>`;
        return;
      }

      if (st.anchorSort === 'asym') {
        act.sort((x, y) => (Math.abs(d.pae_ij[y] - d.pae_ji[y]) - Math.abs(d.pae_ij[x] - d.pae_ji[x])) || (d.pae[x] - d.pae[y]));
      } else if (st.anchorSort === 'plddt') {
        act.sort((x, y) => (contactMinPlddt(d, y) - contactMinPlddt(d, x)) || (d.pae[x] - d.pae[y]));
      } else if (st.anchorSort === 'models') {
        act.sort((x, y) => (d.n_ranks[y] - d.n_ranks[x]) || (d.pae[x] - d.pae[y]));
      } else {
        act.sort((x, y) => (d.pae[x] - d.pae[y]) || (d.n_ranks[y] - d.n_ranks[x]));
      }

      const showAsym = st.lens === 'asymmetry' || st.anchorSort === 'asym';
      const showPlddt = !showAsym && (st.lens === 'plddt' || st.anchorSort === 'plddt');
      const M = meta.maxModels;
      list.innerHTML = act.slice(0, 7).map((k) => {
        const rA = d.res_i[k], rB = d.res_j[k];
        const aaA = meta.seqA ? meta.seqA[rA - 1] || '' : '';
        const aaB = meta.seqB ? meta.seqB[rB - 1] || '' : '';
        const dA = domainAt(meta.domainsA, rA), dB = domainAt(meta.domainsB, rB);
        const dotCol = contactColor(d, k, st.lens, M);
        const r = d.n_ranks[k];
        const cBg = r >= M ? '#DCEAF7' : r >= Math.max(2, M - 1) ? '#EAF2FA' : '#F1F5F9';
        const cFg = r >= M ? '#0B2545' : r >= Math.max(2, M - 1) ? '#154E7A' : '#0F172A';
        const diff = d.pae_ij[k] - d.pae_ji[k];
        const aCls = Math.abs(diff) < 0.75 ? 'sym' : diff < 0 ? 'a-anch' : 'b-anch';
        const aTxt = Math.abs(diff) < 0.75 ? 'sym' : `Δ${diff > 0 ? '+' : ''}${diff.toFixed(1)}`;
        const mp = contactMinPlddt(d, k);
        const pBg = mp >= 90 ? '#DBEAFE' : mp >= 70 ? '#E0F2FE' : mp >= 50 ? '#FEF3C7' : '#FFEDD5';
        const pFg = mp >= 90 ? '#1E4E8C' : mp >= 70 ? '#1D5F8A' : mp >= 50 ? '#855C0B' : '#9A4A20';
        const on = st.pinnedContact === k;
        const domTxt = [dA ? shortDomain(dA.name) : '', dB ? shortDomain(dB.name) : ''].filter(Boolean).join(' ↔ ');
        return `
          <div class="l2d-arow${on ? ' on' : ''}${(showAsym || showPlddt) ? ' has-asym' : ''}" data-k="${k}" tabindex="0" role="button" aria-pressed="${on}">
            <span class="l2d-aptag"><span class="l2d-pdot" style="background:${dotCol}"></span></span>
            <span class="l2d-apair">
              <span class="l2d-sa">${aaA}${rA}</span>
              <span class="muted">↔</span>
              <span class="l2d-sb">${aaB}${rB}</span>
              ${domTxt ? `<span class="l2d-ad">${escHtml(domTxt)}</span>` : ''}
            </span>
            <span class="l2d-acons" style="background:${cBg};color:${cFg}">${r}/${M}</span>
            <span class="l2d-apae">${d.pae[k].toFixed(1)} Å</span>
            ${showAsym ? `<span class="l2d-aasym ${aCls}">${aTxt}</span>` : showPlddt ? `<span class="l2d-aplddt" style="background:${pBg};color:${pFg}" title="min pLDDT (${d.plddt_i[k]} / ${d.plddt_j[k]})">${Math.round(mp)}</span>` : ''}
          </div>
        `;
      }).join('');

      list.querySelectorAll('.l2d-arow').forEach((row) => {
        const k = +row.dataset.k;
        row.onclick = () => pinContact(k);
        row.onkeydown = (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pinContact(k); } };
        row.onmouseenter = (ev) => {
          st.hoveredContact = k;
          renderMatrix();
          renderBridge();
          showTip(formatContactTooltip(k), ev.clientX, ev.clientY);
          if (typeof opts.onHover3D === 'function') opts.onHover3D({ resA: d.res_i[k], resB: d.res_j[k] });
        };
        row.onmouseleave = () => {
          st.hoveredContact = null;
          hideTip();
          renderMatrix();
          renderBridge();
          if (typeof opts.onHover3D === 'function') opts.onHover3D(null);
        };
      });
    }

    function pinContact(k) {
      if (st.pinnedContact === k) {
        st.pinnedContact = null;
        renderAll();
        if (!hasExplicitSelection() && typeof opts.onClear3D === 'function') opts.onClear3D();
        else emitSelectionTo3D(true);
        return;
      }
      st.pinnedContact = k;
      renderAll();
      emitSelectionTo3D(true);
    }

    function renderFullTable() {
      const act = Array.from(activeIndices());
      const qStr = st.tblSearch.trim().toLowerCase();
      const rows = [];
      for (const k of act) {
        const rA = d.res_i[k], rB = d.res_j[k];
        const aaA = meta.seqA ? meta.seqA[rA - 1] || '' : '';
        const aaB = meta.seqB ? meta.seqB[rB - 1] || '' : '';
        const dA = domainAt(meta.domainsA, rA), dB = domainAt(meta.domainsB, rB);
        const p = st.patchByContact.get(k);
        const domA = dA ? shortDomain(dA.name) : '–', domB = dB ? shortDomain(dB.name) : '–';
        const pid = p ? p.id : '–';
        if (qStr) {
          const hay = `${pid} ${aaA}${rA} ${aaB}${rB} ${domA} ${domB} ${dA ? dA.name : ''} ${dB ? dB.name : ''}`.toLowerCase();
          if (!hay.includes(qStr)) continue;
        }
        rows.push({
          k, pid, pNum: p ? +p.id.slice(1) : 999,
          resA: rA, aaA, domA, resB: rB, aaB, domB,
          ranks: d.n_ranks[k], mIdx: rankIndices(d.rank_mask[k]).join(','),
          pae: d.pae[k], paeAB: d.pae_ij[k], paeBA: d.pae_ji[k],
          asym: Math.abs(d.pae_ij[k] - d.pae_ji[k]), clis: d.clis[k],
          plddt: (d.plddt_i[k] + d.plddt_j[k]) / 2, pi: d.plddt_i[k], pj: d.plddt_j[k],
          pCol: p ? patchLensColor(p, st.lens, d.paeCutoff, meta.maxModels) : '#94A3B8',
        });
      }
      const col = st.tblSortCol, dir = st.tblSortAsc ? 1 : -1;
      rows.sort((x, y) => {
        if (col === 'patch') return (x.pNum - y.pNum) * dir || (x.pae - y.pae);
        if (col === 'domA' || col === 'domB') return x[col].localeCompare(y[col]) * dir;
        if (col === 'ranks') return (x.ranks - y.ranks) * dir || (x.pae - y.pae);
        return (x[col] - y[col]) * dir;
      });
      q('[data-l2d="tbl-sum"]').textContent = `Showing ${rows.length} of ${act.length} contacts`;
      const tbody = q('[data-l2d="tbl-body"]');
      tbody.innerHTML = rows.map((r) => `
        <tr data-k="${r.k}" class="${st.pinnedContact === r.k ? 'on' : ''}">
          <td class="num l2d-sa"><span class="l2d-pdot" style="background:${contactColor(d, r.k, st.lens, meta.maxModels)};margin-right:5px;vertical-align:middle"></span>${r.aaA}${r.resA}</td>
          <td>${escHtml(r.domA)}</td>
          <td class="num l2d-sb">${r.aaB}${r.resB}</td>
          <td>${escHtml(r.domB)}</td>
          <td class="n" title="Models [${r.mIdx}]">${r.ranks}/${meta.maxModels}</td>
          <td class="n">${r.pae.toFixed(2)}</td>
          <td class="n">${r.paeAB.toFixed(1)}</td>
          <td class="n">${r.paeBA.toFixed(1)}</td>
          <td class="n">${r.asym.toFixed(1)}</td>
          <td class="n">${r.clis.toFixed(3)}</td>
          <td class="n">${r.pi} / ${r.pj}</td>
        </tr>
      `).join('');
      tbody.querySelectorAll('tr').forEach((tr) => { tr.onclick = () => pinContact(+tr.dataset.k); });
      qAll('[data-l2d="tbl"] th[data-col]').forEach((th) => {
        th.classList.toggle('sorted', th.dataset.col === col);
        th.classList.toggle('asc', th.dataset.col === col && st.tblSortAsc);
      });
    }

    // Hit-test 2D canvas
    function hitTestMatrix(clientX, clientY) {
      const L = st.layout, canvas = q('[data-l2d="mx-canvas"]');
      if (!L || !canvas) return { kind: 'none' };
      const rect = canvas.getBoundingClientRect();
      const px = clientX - rect.left, py = clientY - rect.top;
      for (const h of L.domHitsA) if (px >= h.x && px <= h.x + h.w && py >= h.y && py <= h.y + h.h) return { kind: 'domA', dm: h.dm };
      for (const h of L.domHitsB) if (px >= h.x && px <= h.x + h.w && py >= h.y && py <= h.y + h.h) return { kind: 'domB', dm: h.dm };
      if (px < L.padL || px > L.padL + L.plotW || py < L.padT || py > L.padT + L.plotH) return { kind: 'none' };

      let bestK = null, bestDist = 14;
      for (let i = 0; i < st.filtered.length; i++) {
        const k = st.filtered[i];
        const cx = L.xOf(d.res_i[k]), cy = L.yOf(d.res_j[k]);
        if (cx == null || cy == null) continue;
        const dist = Math.hypot(px - cx, py - cy);
        if (dist < bestDist) { bestDist = dist; bestK = k; }
      }
      if (bestK != null) return { kind: 'contact', k: bestK };
      const rA = L.mapX.pxToRes(px - L.padL), rB = L.mapY.pxToRes(py - L.padT);
      return { kind: 'plot', rA, rB };
    }

    // Exports: CSV, ChimeraX .pb (';' comments), Vector SVG, 2x PNG, ChimeraX select, Markdown
    function triggerDl(filename, content, mime) {
      const blob = content instanceof Blob ? content : new Blob([content], { type: mime });
      const u = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = u; a.download = filename;
      document.body.appendChild(a); a.click(); a.remove();
      setTimeout(() => URL.revokeObjectURL(u), 2000);
    }

    function copyText(txt, btn, okLbl = 'Copied ✓') {
      const prev = btn ? btn.textContent : '';
      const flash = (ok) => {
        if (!btn) return;
        btn.textContent = ok ? okLbl : 'Copy failed';
        setTimeout(() => { if (btn) btn.textContent = prev; }, 1400);
      };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(txt).then(() => flash(true), () => flash(false));
      } else {
        try {
          const ta = document.createElement('textarea');
          ta.value = txt; ta.style.cssText = 'position:fixed;left:-9999px;top:0';
          document.body.appendChild(ta); ta.select();
          const ok = document.execCommand('copy'); ta.remove(); flash(ok);
        } catch (_e) { flash(false); }
      }
    }

    function buildVectorSvg() {
      const mxW = 640, mxH = 440;
      const S = computeMatrixScene(mxW, mxH);
      const bridgeSvg = q('[data-l2d="bridge-svg"]');
      const bInner = bridgeSvg ? bridgeSvg.innerHTML : '';
      const bVb = bridgeSvg ? (bridgeSvg.getAttribute('viewBox') || '0 0 420 196').split(' ').map(Number) : [0, 0, 420, 196];
      const pad = 24, headH = 46, legH = 28;
      const bH = Math.max(148, Math.round(bVb[3] * (mxW / Math.max(1, bVb[2]))));
      const totalW = mxW + pad * 2;
      const totalH = headH + mxH + legH + bH + pad * 2.5;
      const M = meta.maxModels;
      const actArr = Array.from(activeIndices());
      const actN = actArr.length;
      const uA = new Set(), uB = new Set();
      let maxRSeen = 0;
      for (const k of actArr) { uA.add(d.res_i[k]); uB.add(d.res_j[k]); if (d.n_ranks[k] > maxRSeen) maxRSeen = d.n_ranks[k]; }
      const modTxt = st.selectedRank != null
        ? fmtModelLabel(st.selectedRank)
        : M <= 1 ? '1 model' : (st.minRanks > 1 ? `≥${st.minRanks}/${M} models` : `up to ${maxRSeen}/${M} models`);
      const out = [
        `<svg xmlns="http://www.w3.org/2000/svg" width="${totalW}" height="${totalH}" viewBox="0 0 ${totalW} ${totalH}" style="background:#fff;font-family:'IBM Plex Sans',Helvetica,Arial,sans-serif">`,
        `<defs>`,
        `  <clipPath id="l2dPlotClip"><rect x="${S.padL}" y="${S.padT}" width="${S.plotW}" height="${S.plotH}"/></clipPath>`,
        `  <linearGradient id="l2dPaeGrad" x1="0%" y1="0%" x2="100%" y2="0%">`,
        `    <stop offset="0%" stop-color="#0B2545"/><stop offset="24%" stop-color="#154E7A"/><stop offset="50%" stop-color="#2A7FB0"/><stop offset="76%" stop-color="#66A9D1"/><stop offset="100%" stop-color="#B0D3E8"/>`,
        `  </linearGradient>`,
        `  <linearGradient id="l2dAsymGrad" x1="0%" y1="0%" x2="100%" y2="0%">`,
        `    <stop offset="0%" stop-color="#0F766E"/><stop offset="50%" stop-color="#C2CCD8"/><stop offset="100%" stop-color="#C2410C"/>`,
        `  </linearGradient>`,
        `</defs>`,
        `<rect width="100%" height="100%" fill="#FFFFFF"/>`,
        `<text x="${pad}" y="25" font-size="16" font-weight="700" fill="#0F172A"><tspan fill="#0F766E">${escHtml(meta.geneA)}</tspan> <tspan fill="#94A3B8" font-weight="500">×</tspan> <tspan fill="#C2410C">${escHtml(meta.geneB)}</tspan>${meta.sourceLabel ? ` <tspan font-size="11.5" font-weight="500" fill="#64748B"> · ${escHtml(meta.sourceLabel)}</tspan>` : ''}</text>`,
        `<text x="${pad}" y="42" font-size="11" fill="#64748B">${actN} residue contacts · ${uA.size} ${escHtml(meta.geneA)} × ${uB.size} ${escHtml(meta.geneB)} residues · PAE ≤ ${st.maxPae.toFixed(1)} Å · ${modTxt}</text>`,
      ];

      // JointGrid 2D Contact Map vector group
      const ox = pad, oy = headH + 4;
      out.push(`<g transform="translate(${ox},${oy})">`);
      out.push(`<rect x="${S.padL}" y="${S.padT}" width="${S.plotW}" height="${S.plotH}" fill="#FFFFFF"/>`);
      for (const g of S.mapX.gutters) out.push(`<rect x="${(S.padL + g.px0).toFixed(1)}" y="${S.padT}" width="${(g.px1 - g.px0).toFixed(1)}" height="${S.plotH}" fill="#F3F6FA"/>`);
      for (const g of S.mapY.gutters) out.push(`<rect x="${S.padL}" y="${(S.padT + g.px0).toFixed(1)}" width="${S.plotW}" height="${(g.px1 - g.px0).toFixed(1)}" fill="#F3F6FA"/>`);

      // Subtle gridlines
      for (const tk of S.ticksX) out.push(`<line x1="${tk.x.toFixed(1)}" y1="${S.padT}" x2="${tk.x.toFixed(1)}" y2="${S.padT + S.plotH}" stroke="#F1F5F9" stroke-width="0.85"/>`);
      for (const tk of S.ticksY) out.push(`<line x1="${S.padL}" y1="${tk.y.toFixed(1)}" x2="${S.padL + S.plotW}" y2="${tk.y.toFixed(1)}" stroke="#F1F5F9" stroke-width="0.85"/>`);

      // Top Pfam domain track (Protein A, Teal)
      for (const seg of S.mapX.segments) {
        out.push(`<rect x="${(S.padL + seg.px0).toFixed(1)}" y="${S.domAY}" width="${seg.pxLen.toFixed(1)}" height="${S.domAH}" rx="3.5" fill="#F1F5F9" stroke="#E2E8F0" stroke-width="0.7"/>`);
        for (const dm of meta.domainsA) {
          const lo = Math.max(dm.start, seg.start), hi = Math.min(dm.end, seg.end);
          if (lo > hi) continue;
          const sx = S.padL + S.mapX.resEdgeToPx(lo, false), ex = S.padL + S.mapX.resEdgeToPx(hi, true);
          out.push(`<rect x="${sx.toFixed(1)}" y="${S.domAY}" width="${Math.max(3, ex - sx).toFixed(1)}" height="${S.domAH}" rx="3" fill="#D6F0EC" stroke="#0F766E" stroke-width="0.8"/>`);
        }
        for (const g of groupDomainBlocks(meta.domainsA)) {
          const lo = Math.max(g.start, seg.start), hi = Math.min(g.end, seg.end);
          if (lo > hi) continue;
          const sx = S.padL + S.mapX.resEdgeToPx(lo, false), ex = S.padL + S.mapX.resEdgeToPx(hi, true);
          const lbl = g.count > 1 && lo === g.start && hi === g.end ? `${g.short} ×${g.count}` : g.short;
          if (ex - sx >= lbl.length * 5.6 + 8) {
            out.push(`<text x="${((sx + ex) / 2).toFixed(1)}" y="${(S.domAY + S.domAH / 2 + 3.2).toFixed(1)}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#0A4D46">${escHtml(lbl)}</text>`);
          }
        }
        out.push(`<line x1="${(S.padL + seg.px0).toFixed(1)}" y1="${S.histAY0}" x2="${(S.padL + seg.px1).toFixed(1)}" y2="${S.histAY0}" stroke="#E2E8F0" stroke-width="0.75"/>`);
      }
      const barWA = Math.max(2.2, Math.min(7.5, S.mapX.avgPxPerRes * 0.76));
      for (const [r, cnt] of S.degA) {
        const px = S.xOf(r); if (px == null) continue;
        const bh = Math.max(2.5, (cnt / S.maxDegA) * S.histAMaxH);
        const op = (!S.hasSubset || S.degActA.has(r)) ? '0.74' : '0.16';
        out.push(`<rect x="${(px - barWA / 2).toFixed(1)}" y="${(S.histAY0 - bh).toFixed(1)}" width="${barWA.toFixed(1)}" height="${bh.toFixed(1)}" rx="1.2" fill="#0F766E" fill-opacity="${op}"/>`);
      }

      // Right marginal hotspot histogram + Pfam domain track (Protein B, Coral)
      for (const seg of S.mapY.segments) {
        out.push(`<line x1="${S.histBX0}" y1="${(S.padT + seg.px0).toFixed(1)}" x2="${S.histBX0}" y2="${(S.padT + seg.px1).toFixed(1)}" stroke="#E2E8F0" stroke-width="0.75"/>`);
      }
      const barHB = Math.max(2.2, Math.min(7.5, S.mapY.avgPxPerRes * 0.76));
      for (const [r, cnt] of S.degB) {
        const py = S.yOf(r); if (py == null) continue;
        const bw = Math.max(2.5, (cnt / S.maxDegB) * S.histBMaxW);
        const op = (!S.hasSubset || S.degActB.has(r)) ? '0.72' : '0.16';
        out.push(`<rect x="${S.histBX0.toFixed(1)}" y="${(py - barHB / 2).toFixed(1)}" width="${bw.toFixed(1)}" height="${barHB.toFixed(1)}" rx="1.2" fill="#C2410C" fill-opacity="${op}"/>`);
      }
      for (const seg of S.mapY.segments) {
        out.push(`<rect x="${S.domBX}" y="${(S.padT + seg.px0).toFixed(1)}" width="${S.domBW}" height="${seg.pxLen.toFixed(1)}" rx="3.5" fill="#F1F5F9" stroke="#E2E8F0" stroke-width="0.7"/>`);
        for (const dm of meta.domainsB) {
          const lo = Math.max(dm.start, seg.start), hi = Math.min(dm.end, seg.end);
          if (lo > hi) continue;
          const sy = S.padT + S.mapY.resEdgeToPx(lo, false), ey = S.padT + S.mapY.resEdgeToPx(hi, true);
          out.push(`<rect x="${S.domBX}" y="${sy.toFixed(1)}" width="${S.domBW}" height="${Math.max(3, ey - sy).toFixed(1)}" rx="3" fill="#FBE3DA" stroke="#C2410C" stroke-width="0.8"/>`);
        }
        for (const g of groupDomainBlocks(meta.domainsB)) {
          const lo = Math.max(g.start, seg.start), hi = Math.min(g.end, seg.end);
          if (lo > hi) continue;
          const sy = S.padT + S.mapY.resEdgeToPx(lo, false), ey = S.padT + S.mapY.resEdgeToPx(hi, true);
          const lbl = g.count > 1 && lo === g.start && hi === g.end ? `${g.short} ×${g.count}` : g.short;
          if (ey - sy >= lbl.length * 5.6 + 8) {
            out.push(`<text transform="translate(${(S.domBX + S.domBW / 2 - 3.2).toFixed(1)},${((sy + ey) / 2).toFixed(1)}) rotate(90)" text-anchor="middle" font-size="9.5" font-weight="600" fill="#8C2D11">${escHtml(lbl)}</text>`);
          }
        }
      }

      // Clipped plot interior: soft patch envelopes, precision discs, patch pills, anchor callouts
      out.push(`<g clip-path="url(#l2dPlotClip)">`);
      for (const env of S.envelopes) {
        out.push(`<rect x="${env.bx0.toFixed(1)}" y="${env.by0.toFixed(1)}" width="${env.bw.toFixed(1)}" height="${env.bh.toFixed(1)}" rx="10" fill="${env.col}" fill-opacity="${env.isEmph ? '0.11' : '0.05'}" stroke="${env.col}" stroke-opacity="${env.isEmph ? '0.72' : '0.22'}" stroke-width="${env.isEmph ? '1.35' : '0.9'}"/>`);
      }
      for (const pt of S.pts) {
        const op = pt.dimmed ? '0.14' : '0.96';
        const sw = pt.dimmed ? '0' : (pt.r >= 4.4 ? '1.0' : '0.75');
        out.push(`<circle cx="${pt.cx.toFixed(1)}" cy="${pt.cy.toFixed(1)}" r="${pt.r.toFixed(2)}" fill="${pt.col}" fill-opacity="${op}" stroke="#FFFFFF" stroke-opacity="0.88" stroke-width="${sw}"/>`);
        if (!pt.dimmed && pt.lightOutline) {
          out.push(`<circle cx="${pt.cx.toFixed(1)}" cy="${pt.cy.toFixed(1)}" r="${pt.r.toFixed(2)}" fill="none" stroke="#0B2545" stroke-opacity="0.22" stroke-width="0.55"/>`);
        }
      }
      for (const env of S.envelopes) {
        if (!env.tag) continue;
        const { tag, tagW, tagH, isEmph, col, p } = env;
        out.push(`<rect x="${tag.x.toFixed(1)}" y="${tag.y.toFixed(1)}" width="${tagW}" height="${tagH}" rx="7" fill="${isEmph ? col : '#FFFFFF'}" fill-opacity="${isEmph ? '1' : '0.92'}" stroke="${isEmph ? col : '#94A3B8'}" stroke-opacity="${isEmph ? '1' : '0.52'}" stroke-width="0.8"/>`);
        out.push(`<text x="${(tag.x + tagW / 2).toFixed(1)}" y="${(tag.y + tagH / 2 + 3.1).toFixed(1)}" text-anchor="middle" font-size="8.8" font-weight="700" fill="${isEmph ? '#FFFFFF' : '#334155'}">${escHtml(p.id)}</text>`);
      }
      for (const c of S.callouts) {
        out.push(`<line x1="${c.sx.toFixed(1)}" y1="${c.sy.toFixed(1)}" x2="${c.ex.toFixed(1)}" y2="${c.ey.toFixed(1)}" stroke="#64748B" stroke-opacity="0.68" stroke-width="0.85"/>`);
        out.push(`<rect x="${c.x.toFixed(1)}" y="${c.y.toFixed(1)}" width="${c.w}" height="${c.h}" rx="4" fill="#FFFFFF" fill-opacity="0.94" stroke="#94A3B8" stroke-opacity="0.52" stroke-width="0.75"/>`);
        out.push(`<text x="${(c.x + c.w / 2).toFixed(1)}" y="${(c.y + c.h / 2 + 3.2).toFixed(1)}" text-anchor="middle" font-size="9.5" font-weight="600"><tspan fill="#0F766E">${escHtml(c.lblA)}</tspan><tspan fill="#94A3B8">–</tspan><tspan fill="#C2410C">${escHtml(c.lblB)}</tspan></text>`);
      }
      out.push(`</g>`);

      // Publication L-spines + top/right hairlines + outward numeric ticks + axis titles
      out.push(`<line x1="${S.padL}" y1="${S.padT}" x2="${S.padL + S.plotW}" y2="${S.padT}" stroke="#E2E8F0" stroke-width="0.85"/>`);
      out.push(`<line x1="${S.padL + S.plotW}" y1="${S.padT}" x2="${S.padL + S.plotW}" y2="${S.padT + S.plotH}" stroke="#E2E8F0" stroke-width="0.85"/>`);
      out.push(`<polyline points="${S.padL},${S.padT} ${S.padL},${S.padT + S.plotH} ${S.padL + S.plotW},${S.padT + S.plotH}" fill="none" stroke="#334155" stroke-width="1.15"/>`);
      for (const tk of S.ticksX) {
        out.push(`<line x1="${tk.x.toFixed(1)}" y1="${S.padT + S.plotH}" x2="${tk.x.toFixed(1)}" y2="${S.padT + S.plotH + 4}" stroke="#475569" stroke-width="1"/>`);
        out.push(`<text x="${tk.x.toFixed(1)}" y="${S.padT + S.plotH + 15}" text-anchor="middle" font-family="IBM Plex Mono, monospace" font-size="10" fill="#475569">${tk.r}</text>`);
      }
      for (const tk of S.ticksY) {
        out.push(`<line x1="${S.padL}" y1="${tk.y.toFixed(1)}" x2="${S.padL - 4}" y2="${tk.y.toFixed(1)}" stroke="#475569" stroke-width="1"/>`);
        out.push(`<text x="${S.padL - 7}" y="${(tk.y + 3.4).toFixed(1)}" text-anchor="end" font-family="IBM Plex Mono, monospace" font-size="10" fill="#475569">${tk.r}</text>`);
      }
      out.push(`<text x="${(S.padL + S.plotW / 2).toFixed(1)}" y="${mxH - 6}" text-anchor="middle" font-size="11" font-weight="700" fill="#0F766E">${escHtml(meta.geneA)} residue <tspan font-weight="500" font-size="10" fill="#64748B">(${meta.lenA} aa)</tspan></text>`);
      out.push(`<text transform="translate(13,${(S.padT + S.plotH / 2).toFixed(1)}) rotate(-90)" text-anchor="middle" font-size="11" font-weight="700" fill="#C2410C">${escHtml(meta.geneB)} residue <tspan font-weight="500" font-size="10" fill="#64748B">(${meta.lenB} aa)</tspan></text>`);
      out.push(`</g>`);

      // Crisp vector colorbar & model-size legend row
      const ly = headH + mxH + 16;
      const lx = pad + S.padL;
      if (st.lens === 'pae') {
        out.push(`<text x="${lx}" y="${ly}" font-size="10.5" font-weight="700" fill="#0F172A">PAE</text>`);
        out.push(`<text x="${lx + 28}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="10" fill="#0F172A">0 Å</text>`);
        out.push(`<rect x="${lx + 52}" y="${ly - 8}" width="104" height="9" rx="4" fill="url(#l2dPaeGrad)" stroke="#CBD5E1" stroke-width="0.6"/>`);
        out.push(`<text x="${lx + 162}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="10" fill="#0F172A">${st.maxPae.toFixed(0)} Å</text>`);
      } else if (st.lens === 'plddt') {
        out.push(`<text x="${lx}" y="${ly}" font-size="10.5" font-weight="700" fill="#0F172A">min pLDDT</text>`);
        const tiers = [['#2B6CB0', '≥90'], ['#63AEE0', '70–90'], ['#D4A017', '50–70'], ['#D97742', '<50']];
        let tx = lx + 64;
        for (const [tc, tl] of tiers) {
          out.push(`<circle cx="${tx}" cy="${ly - 3.5}" r="4" fill="${tc}"/>`);
          out.push(`<text x="${tx + 7}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="9.5" fill="#0F172A">${escHtml(tl)}</text>`);
          tx += 46;
        }
      } else if (st.lens === 'asymmetry') {
        out.push(`<text x="${lx}" y="${ly}" font-size="10.5" font-weight="700" fill="#0F172A">ΔPAE</text>`);
        out.push(`<text x="${lx + 36}" y="${ly}" font-size="10" fill="#0F766E">${escHtml(meta.geneA)}</text>`);
        out.push(`<rect x="${lx + 76}" y="${ly - 8}" width="84" height="9" rx="4" fill="url(#l2dAsymGrad)" stroke="#CBD5E1" stroke-width="0.6"/>`);
        out.push(`<text x="${lx + 166}" y="${ly}" font-size="10" fill="#C2410C">${escHtml(meta.geneB)}</text>`);
      } else {
        out.push(`<text x="${lx}" y="${ly}" font-size="10.5" font-weight="700" fill="#0F172A">Models</text>`);
        for (let r = 1; r <= M; r++) {
          const cx = lx + 48 + (r - 1) * 34;
          const rad = 2.6 + 2.8 * (r / Math.max(1, M));
          out.push(`<circle cx="${cx}" cy="${ly - 3.5}" r="${rad.toFixed(1)}" fill="${consColor(r, M)}"/>`);
          out.push(`<text x="${cx + rad + 4}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="9.5" fill="#475569">${r}/${M}</text>`);
        }
      }
      if (st.lens !== 'consensus' && M > 1) {
        const sx = st.lens === 'plddt' ? lx + 266 : lx + 220;
        out.push(`<text x="${sx}" y="${ly}" font-size="10.5" font-weight="700" fill="#0F172A">Size</text>`);
        out.push(`<circle cx="${sx + 34}" cy="${ly - 3.5}" r="3.0" fill="#154E7A"/>`);
        out.push(`<text x="${sx + 41}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="9.5" fill="#475569">1/${M}</text>`);
        out.push(`<circle cx="${sx + 74}" cy="${ly - 3.5}" r="5.5" fill="#0B2545"/>`);
        out.push(`<text x="${sx + 84}" y="${ly}" font-family="IBM Plex Mono, monospace" font-size="9.5" fill="#475569">${M}/${M} models</text>`);
      }

      // Domain Contact Map ribbon cleanly stacked below
      const by = headH + mxH + legH + 14;
      out.push(`<line x1="${pad}" y1="${by - 8}" x2="${totalW - pad}" y2="${by - 8}" stroke="#E2E8F0" stroke-width="0.8"/>`);
      out.push(`<svg x="${pad}" y="${by}" width="${mxW}" height="${bH}" viewBox="${bVb.join(' ')}">${bInner}</svg>`);
      out.push(`</svg>`);
      return out.join('\n');
    }

    function exportPng() {
      const svgStr = buildVectorSvg();
      const mW = /width="(\d+(?:\.\d+)?)"/.exec(svgStr);
      const mH = /height="(\d+(?:\.\d+)?)"/.exec(svgStr);
      const w = mW ? Math.ceil(+mW[1]) : 688;
      const h = mH ? Math.ceil(+mH[1]) : 680;
      const scale = 3;
      const svgUrl = URL.createObjectURL(new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' }));
      const img = new Image();
      img.onload = () => {
        const out = document.createElement('canvas');
        out.width = w * scale;
        out.height = h * scale;
        const c = out.getContext('2d');
        c.fillStyle = '#FFFFFF';
        c.fillRect(0, 0, out.width, out.height);
        c.scale(scale, scale);
        c.drawImage(img, 0, 0, w, h);
        URL.revokeObjectURL(svgUrl);
        out.toBlob((blob) => { if (blob) triggerDl(`atlas_${meta.geneA}_${meta.geneB}_2d_300dpi.png`, blob, 'image/png'); }, 'image/png');
      };
      img.src = svgUrl;
    }

    function getSummary() {
      return {
        source: meta.sourceLabel || '',
        totalContacts: d.n,
        filteredContacts: st.filtered.length,
        selectedRank: st.selectedRank,
        minModels: st.minRanks,
        maxPae: st.maxPae,
        lens: st.lens,
        mode: st.mode,
        selectedPatch: st.selectedPatchId,
        nPatches: st.patches.length,
        bytesFetched: d.meta ? d.meta.bytesFetched : null,
        patches: st.patches.slice(0, 12).map((p) => ({
          id: p.id,
          contacts: p.nContacts,
          spanA: `${p.spanA[0]}-${p.spanA[1]}`,
          domainA: patchDomainTag(meta.domainsA, d.res_i, p.indices, meta.lenA),
          spanB: `${p.spanB[0]}-${p.spanB[1]}`,
          domainB: patchDomainTag(meta.domainsB, d.res_j, p.indices, meta.lenB),
          meanPae: +p.meanPae.toFixed(2),
          meanPaeAB: +p.meanPaeAB.toFixed(2),
          meanPaeBA: +p.meanPaeBA.toFixed(2),
          maxModels: p.maxRanks,
          consensus5Frac: +p.consensusFrac.toFixed(3),
        })),
      };
    }

    function getMarkdown() {
      const s = getSummary();
      const act = Array.from(activeIndices()).sort((x, y) => (d.pae[x] - d.pae[y]) || (d.n_ranks[y] - d.n_ranks[x]));
      const uA = new Set(act.map((k) => d.res_i[k])), uB = new Set(act.map((k) => d.res_j[k]));
      const modScope = st.selectedRank != null
        ? fmtModelLabel(st.selectedRank)
        : meta.maxModels <= 1 ? '1 model' : `≥${s.minModels}/${meta.maxModels} models`;
      const lines = [
        `## 2D Residue-Pair Contacts${meta.sourceLabel ? ` (${meta.sourceLabel})` : ''}`,
        `- **Filtered contacts**: ${s.filteredContacts} of ${s.totalContacts} pairs · ${uA.size} ${meta.geneA} × ${uB.size} ${meta.geneB} residues (${modScope}, PAE ≤ ${s.maxPae.toFixed(1)} Å)`,
      ];
      if (act.length) {
        lines.push(`| ${meta.geneA} | ${meta.geneB} | Models | Mean PAE | A→B / B→A | cLIS |`);
        lines.push(`|---|---|---:|---:|---:|---:|`);
        for (const k of act.slice(0, 12)) {
          const rA = d.res_i[k], rB = d.res_j[k];
          const aaA = meta.seqA ? meta.seqA[rA - 1] || '' : '';
          const aaB = meta.seqB ? meta.seqB[rB - 1] || '' : '';
          lines.push(`| ${aaA}${rA} | ${aaB}${rB} | ${d.n_ranks[k]}/${meta.maxModels} | ${d.pae[k].toFixed(1)} Å | ${d.pae_ij[k].toFixed(1)} / ${d.pae_ji[k].toFixed(1)} Å | ${d.clis[k].toFixed(3)} |`);
        }
      }
      return lines.join('\n');
    }

    // Wire interactive listeners
    const srcSeg = q('[data-l2d="src-seg"]');
    if (srcSeg && typeof opts.onSelectSource === 'function') {
      srcSeg.onclick = (e) => {
        const b = e.target.closest('button[data-src]');
        if (!b || b.dataset.src === activeSourceId) return;
        opts.onSelectSource(b.dataset.src);
      };
    }
    const srcSel = q('[data-l2d="src-sel"]');
    if (srcSel && typeof opts.onSelectSource === 'function') {
      srcSel.onchange = (e) => {
        if (e.target.value && e.target.value !== activeSourceId) opts.onSelectSource(e.target.value);
      };
    }
    const mrankEl = q('[data-l2d="mrank"]');
    if (mrankEl) {
      mrankEl.onclick = (e) => {
        const b = e.target.closest('button[data-rank]');
        if (!b) return;
        const r = +b.dataset.rank;
        st.selectedRank = r === 0 ? null : r;
        recompute();
      };
    }
    const consSelEl = q('[data-l2d="cons-sel"]');
    if (consSelEl) {
      consSelEl.onchange = (e) => {
        st.selectedRank = null;
        st.minRanks = Math.max(1, +e.target.value || 1);
        recompute();
      };
    }
    q('[data-l2d="pae"]').oninput = (e) => {
      st.maxPae = parseFloat(e.target.value);
      q('[data-l2d="pae-val"]').textContent = `${st.maxPae.toFixed(1)} Å`;
      recompute();
    };
    q('[data-l2d="lens"]').onclick = (e) => {
      const b = e.target.closest('button[data-lens]');
      if (!b) return;
      st.lens = b.dataset.lens;
      qAll('[data-l2d="lens"] button').forEach((x) => x.classList.toggle('on', x.dataset.lens === st.lens));
      if (st.lens === 'asymmetry') st.anchorSort = 'asym';
      else if (st.lens === 'plddt') st.anchorSort = 'plddt';
      else if (st.lens === 'consensus') st.anchorSort = 'models';
      else st.anchorSort = 'pae';
      qAll('[data-l2d="asort"] button').forEach((x) => x.classList.toggle('on', x.dataset.asort === st.anchorSort));
      renderAll();
    };
    const bStyleEl = q('[data-l2d="bstyle"]');
    if (bStyleEl) {
      bStyleEl.onclick = (e) => {
        const b = e.target.closest('button[data-bstyle]');
        if (!b) return;
        st.bridgeStyle = b.dataset.bstyle;
        qAll('[data-l2d="bstyle"] button').forEach((x) => x.classList.toggle('on', x.dataset.bstyle === st.bridgeStyle));
        renderBridge();
      };
    }
    const bScaleEl = q('[data-l2d="bscale"]');
    if (bScaleEl) {
      bScaleEl.onclick = (e) => {
        const b = e.target.closest('button[data-bscale]');
        if (!b) return;
        st.bridgeScale = b.dataset.bscale;
        qAll('[data-l2d="bscale"] button').forEach((x) => x.classList.toggle('on', x.dataset.bscale === st.bridgeScale));
        renderBridge();
      };
    }
    q('[data-l2d="mode"]').onclick = (e) => {
      const b = e.target.closest('button[data-mode]');
      if (!b) return;
      st.mode = b.dataset.mode;
      st.zoomBox = null;
      if (st.mode === 'full') st.selectedPatchId = null;
      qAll('[data-l2d="mode"] button').forEach((x) => x.classList.toggle('on', x.dataset.mode === st.mode));
      renderAll();
    };
    q('[data-l2d="labels-btn"]').onclick = (e) => {
      st.showLabels = !st.showLabels;
      e.currentTarget.setAttribute('aria-pressed', String(st.showLabels));
      e.currentTarget.classList.toggle('on', st.showLabels);
      renderMatrix();
    };
    q('[data-l2d="brush-btn"]').onclick = (e) => {
      st.brushMode = !st.brushMode;
      e.currentTarget.setAttribute('aria-pressed', String(st.brushMode));
      e.currentTarget.classList.toggle('on', st.brushMode);
      q('[data-l2d="mx-stage"]').style.cursor = st.brushMode ? 'cell' : 'crosshair';
    };
    q('[data-l2d="reset-zoom"]').onclick = () => clearSelectionState(true);
    q('[data-l2d="reset-filters"]').onclick = () => {
      st.selectedRank = null;
      st.minRanks = 1;
      st.maxPae = d.paeCutoff || 12;
      st.selectedPatchId = null;
      st.brushedIndices = null;
      st.zoomBox = null;
      q('[data-l2d="pae"]').value = String(st.maxPae);
      q('[data-l2d="pae-val"]').textContent = `${st.maxPae.toFixed(1)} Å`;
      recompute();
    };
    q('[data-l2d="asort"]').onclick = (e) => {
      const b = e.target.closest('button[data-asort]');
      if (!b) return;
      st.anchorSort = b.dataset.asort;
      qAll('[data-l2d="asort"] button').forEach((x) => x.classList.toggle('on', x.dataset.asort === st.anchorSort));
      renderMatrix();
      renderAnchors();
    };
    const copyCxBtn = q('[data-l2d="copy-cx"]');
    if (copyCxBtn) {
      copyCxBtn.onclick = (e) => {
        const cmd = chimeraxSelectCmd();
        if (cmd) copyText(cmd, e.currentTarget);
      };
    }
    const sync3dBtn = q('[data-l2d="sync-3d"]');
    if (sync3dBtn) {
      sync3dBtn.onclick = (e) => {
        emitSelectionTo3D(true);
        const b = e.currentTarget, prev = b.textContent;
        b.textContent = 'Synced ✓';
        setTimeout(() => { b.textContent = prev; }, 1200);
      };
    }
    q('[data-l2d="toggle-tbl"]').onclick = () => {
      st.showFullTable = !st.showFullTable;
      if (typeof window.atlasTrack === 'function') window.atlasTrack('2d/full-table');
      q('[data-l2d="tbl-drawer"]').hidden = !st.showFullTable;
      renderAnchors();
      if (st.showFullTable) renderFullTable();
    };
    q('[data-l2d="tbl-q"]').oninput = (e) => { st.tblSearch = e.target.value; renderFullTable(); };
    qAll('[data-l2d="tbl"] th[data-col]').forEach((th) => {
      th.onclick = () => {
        const c = th.dataset.col;
        if (st.tblSortCol === c) st.tblSortAsc = !st.tblSortAsc;
        else { st.tblSortCol = c; st.tblSortAsc = (c === 'pae' || c === 'patch' || c === 'resA' || c === 'resB'); }
        renderFullTable();
      };
    });

    qAll('[data-l2d="exp-menu"] [data-exp]').forEach((btn) => {
      btn.onclick = () => {
        const kind = btn.dataset.exp;
        if (typeof window.atlasTrack === 'function') window.atlasTrack('2d/export');
        q('[data-l2d="exp-menu"]').open = false;
        const act = activeIndices();
        const stem = `atlas_${meta.geneA}_${meta.geneB}${st.selectedPatchId ? '_' + st.selectedPatchId : ''}`;
        if (kind === 'csv') triggerDl(`${stem}_contacts.csv`, exportCsv(d, meta, { indices: act, patches: st.patches }), 'text/csv;charset=utf-8');
        else if (kind === 'pb' || kind === 'pb-patch') {
          const cb = kind === 'pb-patch' ? 'patch' : (st.lens === 'consensus' ? 'consensus' : st.lens === 'plddt' ? 'plddt' : 'pae');
          triggerDl(`${stem}_${cb}.pb`, exportChimeraXPb(d, meta, { indices: act, colorBy: cb, patches: st.patches }), 'text/plain;charset=utf-8');
        }
        else if (kind === 'svg') triggerDl(`${stem}_2d.svg`, buildVectorSvg(), 'image/svg+xml;charset=utf-8');
        else if (kind === 'png') exportPng();
        else if (kind === 'cx-sel') copyText(chimeraxSelectCmd(), q('[data-l2d="exp-btn"]'));
        else if (kind === 'md') copyText(getMarkdown(), null);
      };
    });

    const onDocClick = (e) => {
      if (!cardEl.isConnected) { document.removeEventListener('click', onDocClick); return; }
      const em = q('[data-l2d="exp-menu"]');
      if (em && em.open && !em.contains(e.target)) em.open = false;
    };
    document.addEventListener('click', onDocClick);

    // 2D Canvas interactions: hover crosshair + axis pills, click pin, drag zoom, Shift+drag / Brush 3D
    const canvas = q('[data-l2d="mx-canvas"]');
    let suppressClick = false;

    canvas.addEventListener('pointerdown', (e) => {
      const L = st.layout;
      if (!L || e.button !== 0) return;
      const rect = canvas.getBoundingClientRect();
      const px = e.clientX - rect.left, py = e.clientY - rect.top;
      if (px >= L.padL && px <= L.padL + L.plotW && py >= L.padT && py <= L.padT + L.plotH) {
        const useBrush = st.brushMode || e.shiftKey || (st.mode === 'compressed' && (L.mapX.isBroken || L.mapY.isBroken));
        st.drag = { x0: px, y0: py, x1: px, y1: py, kind: useBrush ? 'brush' : 'zoom', moved: false, count: 0 };
        suppressClick = false;
      }
    });

    const onWinMove = (e) => {
      if (!st.drag || !st.layout) return;
      const rect = canvas.getBoundingClientRect(), L = st.layout;
      const px = Math.max(L.padL, Math.min(L.padL + L.plotW, e.clientX - rect.left));
      const py = Math.max(L.padT, Math.min(L.padT + L.plotH, e.clientY - rect.top));
      if (Math.hypot(px - st.drag.x0, py - st.drag.y0) > 7) {
        st.drag.moved = true;
        st.drag.x1 = px; st.drag.y1 = py;
        suppressClick = true;
        if (st.drag.kind === 'brush') {
          const xMin = Math.min(st.drag.x0, px), xMax = Math.max(st.drag.x0, px);
          const yMin = Math.min(st.drag.y0, py), yMax = Math.max(st.drag.y0, py);
          let c = 0;
          for (let i = 0; i < st.filtered.length; i++) {
            const k = st.filtered[i], cx = L.xOf(d.res_i[k]), cy = L.yOf(d.res_j[k]);
            if (cx != null && cy != null && cx >= xMin && cx <= xMax && cy >= yMin && cy <= yMax) c++;
          }
          st.drag.count = c;
        }
        hideTip();
        renderMatrix();
      }
    };

    const onWinUp = () => {
      if (!st.drag) return;
      const dr = st.drag;
      st.drag = null;
      if (dr.moved && st.layout) {
        const L = st.layout;
        const xMin = Math.min(dr.x0, dr.x1), xMax = Math.max(dr.x0, dr.x1);
        const yMin = Math.min(dr.y0, dr.y1), yMax = Math.max(dr.y0, dr.y1);
        if (dr.kind === 'brush') {
          const picked = [];
          for (let i = 0; i < st.filtered.length; i++) {
            const k = st.filtered[i], cx = L.xOf(d.res_i[k]), cy = L.yOf(d.res_j[k]);
            if (cx != null && cy != null && cx >= xMin && cx <= xMax && cy >= yMin && cy <= yMax) picked.push(k);
          }
          if (picked.length) {
            st.brushedIndices = Int32Array.from(picked);
            st.selectedPatchId = null;
            st.pinnedContact = null;
            renderAll();
            emitSelectionTo3D(true);
            return;
          }
        } else {
          const rX0 = L.mapX.pxToRes(xMin - L.padL), rX1 = L.mapX.pxToRes(xMax - L.padL);
          const rY0 = L.mapY.pxToRes(yMin - L.padT), rY1 = L.mapY.pxToRes(yMax - L.padT);
          if (rX0 != null && rX1 != null && rY0 != null && rY1 != null) {
            st.zoomBox = {
              x0: Math.max(1, Math.min(meta.lenA - 4, Math.min(rX0, rX1))),
              x1: Math.min(meta.lenA, Math.max(Math.min(rX0, rX1) + 8, Math.max(rX0, rX1))),
              y0: Math.max(1, Math.min(meta.lenB - 4, Math.min(rY0, rY1))),
              y1: Math.min(meta.lenB, Math.max(Math.min(rY0, rY1) + 8, Math.max(rY0, rY1))),
            };
          }
        }
      }
      renderMatrix();
    };
    window.addEventListener('pointermove', onWinMove);
    window.addEventListener('pointerup', onWinUp);

    canvas.addEventListener('mousemove', (e) => {
      if (st.drag && st.drag.moved) return;
      const hit = hitTestMatrix(e.clientX, e.clientY);
      if (hit.kind === 'contact') {
        st.hoveredAxis = null;
        if (st.hoveredContact !== hit.k) {
          st.hoveredContact = hit.k;
          renderMatrix();
          renderBridge();
          if (typeof opts.onHover3D === 'function') opts.onHover3D({ resA: d.res_i[hit.k], resB: d.res_j[hit.k] });
        }
        showTip(formatContactTooltip(hit.k), e.clientX, e.clientY);
      } else if (hit.kind === 'domA' || hit.kind === 'domB') {
        if (st.hoveredContact != null || st.hoveredAxis) { st.hoveredContact = null; st.hoveredAxis = null; renderMatrix(); renderBridge(); }
        const g = hit.kind === 'domA' ? meta.geneA : meta.geneB;
        const cls = hit.kind === 'domA' ? 'l2d-gt-a' : 'l2d-gt-b';
        showTip(`<div class="l2d-gt-h"><span class="${cls}">${escHtml(g)} · ${escHtml(hit.dm.name)}</span></div><div class="l2d-gt-row"><span>Span</span><b>${hit.dm.start}–${hit.dm.end} aa</b></div>`, e.clientX, e.clientY);
      } else if (hit.kind === 'plot' && hit.rA != null && hit.rB != null) {
        if (st.hoveredContact != null) {
          st.hoveredContact = null;
          renderBridge();
          if (typeof opts.onHover3D === 'function') opts.onHover3D(null);
        }
        st.hoveredAxis = { rA: hit.rA, rB: hit.rB };
        hideTip();
        renderMatrix();
      } else {
        if (st.hoveredContact != null || st.hoveredAxis) {
          st.hoveredContact = null;
          st.hoveredAxis = null;
          renderMatrix();
          renderBridge();
          if (typeof opts.onHover3D === 'function') opts.onHover3D(null);
        }
        hideTip();
      }
    });

    canvas.addEventListener('mouseleave', () => {
      if (st.hoveredContact != null || st.hoveredAxis) {
        st.hoveredContact = null; st.hoveredAxis = null;
        renderMatrix(); renderBridge();
        if (typeof opts.onHover3D === 'function') opts.onHover3D(null);
      }
      hideTip();
    });

    canvas.addEventListener('click', (e) => {
      if (suppressClick) { suppressClick = false; return; }
      const hit = hitTestMatrix(e.clientX, e.clientY);
      if (hit.kind === 'contact') pinContact(hit.k);
    });

    canvas.addEventListener('dblclick', () => { if (st.zoomBox) clearSelectionState(true); });

    canvas.addEventListener('wheel', (e) => {
      const L = st.layout;
      if (!L || (st.mode === 'compressed' && (L.mapX.isBroken || L.mapY.isBroken))) return;
      e.preventDefault();
      const rect = canvas.getBoundingClientRect();
      const fx = Math.max(0, Math.min(1, (e.clientX - rect.left - L.padL) / L.plotW));
      const fy = Math.max(0, Math.min(1, (e.clientY - rect.top - L.padT) / L.plotH));
      const sx = L.mapX.segments[0], sy = L.mapY.segments[0];
      const f = e.deltaY < 0 ? 0.78 : 1.28;
      const nX = Math.max(16, Math.min(meta.lenA, Math.round(sx.span * f)));
      const nY = Math.max(16, Math.min(meta.lenB, Math.round(sy.span * f)));
      if (nX >= meta.lenA && nY >= meta.lenB) { st.zoomBox = null; }
      else {
        const aX = sx.start + fx * sx.span, aY = sy.start + fy * sy.span;
        const x0 = Math.max(1, Math.min(meta.lenA - nX + 1, Math.round(aX - fx * nX)));
        const y0 = Math.max(1, Math.min(meta.lenB - nY + 1, Math.round(aY - fy * nY)));
        st.zoomBox = { x0, x1: Math.min(meta.lenA, x0 + nX - 1), y0, y1: Math.min(meta.lenB, y0 + nY - 1) };
      }
      renderMatrix();
    }, { passive: false });

    let ro = null, rRaf = 0;
    if (typeof ResizeObserver === 'function') {
      ro = new ResizeObserver(() => {
        if (st.destroyed) return;
        cancelAnimationFrame(rRaf);
        rRaf = requestAnimationFrame(() => { if (!st.destroyed && cardEl.isConnected) { renderMatrix(); renderBridge(); } });
      });
      ro.observe(cardEl);
    }

    recompute();

    return {
      setDomains(domsA, domsB) {
        if (st.destroyed) return;
        meta.domainsA = domsA || [];
        meta.domainsB = domsB || [];
        renderMatrix();
        renderBridge();
        renderAnchors();
        if (st.showFullTable) renderFullTable();
      },
      setModel(rankBit) {
        if (st.destroyed) return;
        const next = (rankBit != null && rankBit >= 1 && rankBit <= meta.maxModels) ? +rankBit : null;
        if (st.selectedRank === next) return;
        if (typeof window.atlasTrack === 'function') window.atlasTrack('2d/model');
        st.selectedRank = next;
        recompute();
      },
      clearSelection() {
        if (!st.destroyed) clearSelectionState(false);
      },
      getSummary,
      getMarkdown,
      destroy() {
        st.destroyed = true;
        cancelAnimationFrame(rRaf);
        if (ro) ro.disconnect();
        window.removeEventListener('pointermove', onWinMove);
        window.removeEventListener('pointerup', onWinUp);
        document.removeEventListener('click', onDocClick);
        if (localTip) { localTip.remove(); localTip = null; }
      },
    };
  }

  return {
    VERSION: '1.1.0', HEADER_BYTES, ENTRY_BYTES, FENCE_KEY_BYTES, DIRECT_BUCKET_MAX_BYTES, FLAG_STORED_TRANSPOSED,
    seqHash, sha256PureJs, readHeader, findEntry, fetchPair, fetchPairWithFallback, fetchPairByHash, fetchPairByHashWithFallback,
    decodeBlob, decodeRaw, transpose: transposeDecoded, filter, detectPatches, domainAt, rankIndices,
    exportCsv, exportChimeraXPb, clearCache, stats, AA3, mountPairCard,
  };
});
