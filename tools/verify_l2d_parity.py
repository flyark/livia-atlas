#!/usr/bin/env python3
"""End-to-end check of a served L2DP v1 pack: what a browser reads equals what the screen wrote.

For a sample of pack entries (traced to their exact source rows through l2d_provenance.tsv.gz):
  1. HTTP: look each pair up over real Range requests at --url, both query orders, with the same bucket/fence
     algorithm as l2d.js; every answer must be 206 with a matching Content-Range and no Content-Encoding.
  2. Python parity: the fetched blob, decoded and oriented, equals lis.unpack_l2d2_1aa() of the source row
     (bit for bit; reversed order = the transposed, re-sorted arrays).
  3. JS parity (when --client is given and `node` >= 18 is on PATH): the browser client itself fetches the same
     pairs from --url in both orders and through every lookup path; all twelve decoded fields must equal the
     Python arrays exactly (float32 included).
  4. --sha: download l2d_index.bin and l2d_pack.bin from --url and compare SHA-256 with the manifest.

Nothing here assumes a machine: source DBs are found with --campaigns, then $L2D_CAMPAIGNS, then the directory
recorded in the manifest at build time; LIVIA's decoder with --lis-dir or $LIVIA_PYTHON_DIR (else the packer's
byte-identical built-in decoder, found next to this file).

Usage:
  verify_l2d_parity.py --pack OUT_DIR --url https://host/livia-atlas/versions/<ver>/l2d/<id>/ \\
      [--campaigns DIR] [--lis-dir LIVIA/python] [--sample 400] [--client ../l2d.js] [--sha]
  (--url defaults to serving --pack locally with l2d_range_server.py; python3 -m http.server does not answer Range)
Exit 0 on PASS, 1 on any mismatch, 2 when the check cannot run.
"""
import argparse
import gzip
import hashlib
import json
import os
import random
import shutil
import sqlite3
import struct
import subprocess
import sys
import tempfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ['res_i', 'res_j', 'rank_mask', 'n_ranks', 'clis', 'clis_ij', 'clis_ji',
          'pae', 'pae_ij', 'pae_ji', 'plddt_i', 'plddt_j']
SWAP = {'res_i': 'res_j', 'res_j': 'res_i', 'clis_ij': 'clis_ji', 'clis_ji': 'clis_ij',
        'pae_ij': 'pae_ji', 'pae_ji': 'pae_ij', 'plddt_i': 'plddt_j', 'plddt_j': 'plddt_i'}
HEADER_BYTES, ENTRY_BYTES, FENCE_KEY_BYTES, DIRECT_MAX = 1056, 40, 24, 16384
_DIRECT = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def urlopen(req, timeout):
    # Loopback never goes through a proxy (an HTTP proxy in the environment answers 400 for 127.0.0.1).
    from urllib.parse import urlparse
    url = req.full_url if isinstance(req, urllib.request.Request) else req
    host = (urlparse(url).hostname or '').lower()
    opener = _DIRECT if host in ('127.0.0.1', 'localhost', '::1') else urllib.request.build_opener()
    return opener.open(req, timeout=timeout)

JS_HARNESS = r"""
import { createRequire } from 'node:module';
import { readFileSync } from 'node:fs';
const require = createRequire(import.meta.url);
const [clientPath, base, expPath] = process.argv.slice(2);
let L2D = require(clientPath);
if (!L2D || typeof L2D.fetchPairByHash !== 'function') L2D = globalThis.L2D;
if (!L2D || typeof L2D.fetchPairByHash !== 'function') { console.error('client does not expose L2D.fetchPairByHash'); process.exit(2); }
const exp = JSON.parse(readFileSync(expPath, 'utf8'));
const hdr = await L2D.readHeader(base);
const strategies = hdr.fenceShift ? ['auto', 'bucket', 'fence'] : ['auto'];
let fails = 0, n = 0;
const fail = (m) => { if (++fails <= 20) console.error('FAIL ' + m); };
const cmp = (tag, got, want) => {
  if (!got) return fail(tag + ': not found');
  if (got.n !== want.res_i.length) return fail(`${tag}: n ${got.n} != ${want.res_i.length}`);
  for (const f of Object.keys(want)) for (let k = 0; k < want[f].length; k++)
    if (got[f][k] !== want[f][k]) return fail(`${tag}: ${f}[${k}] js=${got[f][k]} py=${want[f][k]}`);
  n++;
};
for (const s of strategies) {
  L2D.clearCache(); L2D.stats.reset();
  for (const p of exp) {
    cmp(`[${s}] ${p.label} (A,B)`, await L2D.fetchPairByHash(base, p.hashA, p.hashB, { strategy: s }), p.fwd);
    if (p.hashA !== p.hashB) cmp(`[${s}] ${p.label} (B,A)`, await L2D.fetchPairByHash(base, p.hashB, p.hashA, { strategy: s }), p.rev);
  }
  const bad = L2D.stats.requests.filter((r) => r.status !== 206).length;
  if (bad) fail(`[${s}] ${bad} non-206 responses`);
  console.log(`  js [${s}]: ${L2D.stats.requests.length} Range requests, ${L2D.stats.bytes} B`);
}
console.log(`  js: ${n} decodes compared, ${fails} mismatches`);
process.exit(fails ? 1 : 0);
"""


def die(msg, code=2):
    print(f'ERROR: {msg}', file=sys.stderr)
    sys.exit(code)


def load_decoder(lis_dir):
    for d in [lis_dir, os.environ.get('LIVIA_PYTHON_DIR')]:
        if d and os.path.isdir(d) and d not in sys.path:
            sys.path.insert(0, d)
    try:
        import warnings
        warnings.filterwarnings('ignore')
        import lis
        return lis.unpack_l2d2_1aa, 'lis.unpack_l2d2_1aa'
    except Exception:
        pass
    sys.path.insert(0, HERE)
    try:
        import pack_l2d
        return pack_l2d.unpack_l2d_reference, 'pack_l2d.unpack_l2d_reference (built-in)'
    except Exception:
        die('no decoder: pass --lis-dir LIVIA/python or keep pack_l2d.py next to this file')


def as_lists(dec):
    return {f: (dec[f].tolist() if hasattr(dec[f], 'tolist') else list(dec[f])) for f in FIELDS}


def transpose(d):
    order = sorted(range(len(d['res_i'])), key=lambda k: (d['res_j'][k], d['res_i'][k]))
    return {f: [d[SWAP.get(f, f)][k] for k in order] for f in FIELDS}


class RangeClient:
    """Python replica of l2d.js findEntry over HTTP Range (same thresholds and page choice)."""

    def __init__(self, base):
        self.index = base.rstrip('/') + '/l2d_index.bin'
        self.pack = base.rstrip('/') + '/l2d_pack.bin'
        self.requests = 0
        self.bytes = 0
        h = self.get(self.index, 0, HEADER_BYTES)
        magic, ver, esize, n, pae, cb, flags, fshift, boff, psz = struct.unpack_from('<4sHHIHHHHIQ', h, 0)
        if magic != b'L2DI' or ver != 1 or esize != ENTRY_BYTES:
            raise ValueError(f'bad index header at {self.index}')
        self.n, self.pae_cutoff, self.fshift = n, pae / 100.0, fshift
        self.buckets = list(struct.unpack_from('<256I', h, boff)) + [n]

    def get(self, url, start, length):
        req = urllib.request.Request(url, headers={'Range': f'bytes={start}-{start + length - 1}', 'Cache-Control': 'no-cache'})
        with urlopen(req, timeout=60) as r:
            body = r.read()
            if r.status != 206:
                raise ValueError(f'{url}: HTTP {r.status}, expected 206')
            cr = r.headers.get('Content-Range', '')
            if not cr.startswith(f'bytes {start}-{start + length - 1}/'):
                raise ValueError(f'{url}: Content-Range {cr!r} for bytes={start}-{start + length - 1}')
            if r.headers.get('Content-Encoding'):
                raise ValueError(f'{url}: Content-Encoding {r.headers.get("Content-Encoding")} breaks byte ranges')
        if len(body) != length:
            raise ValueError(f'{url}: got {len(body)} of {length} bytes')
        self.requests += 1
        self.bytes += length
        return body

    def lookup(self, ha, hb, strategy='auto'):
        swapped = ha > hb
        key = bytes.fromhex(hb + ha) if swapped else bytes.fromhex(ha + hb)
        lo, hi = self.buckets[key[0]], self.buckets[key[0] + 1]
        if hi <= lo:
            return None
        fence = self.fshift > 0 and (strategy == 'fence' or (strategy == 'auto' and (hi - lo) * ENTRY_BYTES > DIRECT_MAX))
        if fence:
            S = 1 << self.fshift
            f0, f1 = (lo + S - 1) // S, (hi + S - 1) // S
            if f1 > f0:
                fk = self.get(self.index, HEADER_BYTES + self.n * ENTRY_BYTES + f0 * FENCE_KEY_BYTES, (f1 - f0) * FENCE_KEY_BYTES)
                a, z, best = 0, f1 - f0 - 1, -1
                while a <= z:
                    m = (a + z) // 2
                    if fk[m * 24:(m + 1) * 24] <= key:
                        best, a = m, m + 1
                    else:
                        z = m - 1
                lo, hi = (lo, min(hi, f0 * S)) if best < 0 else ((f0 + best) * S, min(hi, (f0 + best + 1) * S))
            if hi <= lo:
                return None
        page = self.get(self.index, HEADER_BYTES + lo * ENTRY_BYTES, (hi - lo) * ENTRY_BYTES)
        a, z = 0, hi - lo - 1
        while a <= z:
            m = (a + z) // 2
            k = page[m * 40:m * 40 + 24]
            if k == key:
                _, _, off, ln, nc, flags, iq = struct.unpack_from('<12s12sQIHBB', page, m * 40)
                return {'entry': lo + m, 'blob': self.get(self.pack, off, ln),
                        'transpose': bool(flags & 1) != swapped, 'used_fence': fence}
            if k < key:
                a = m + 1
            else:
                z = m - 1
        return None


def sha256_url(url):
    h = hashlib.sha256()
    with urlopen(url, timeout=600) as r:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--pack', required=True, help='local pack dir (l2d_manifest.json + l2d_provenance.tsv.gz)')
    ap.add_argument('--url', default=None, help='base URL serving the pack (default: serve --pack locally)')
    ap.add_argument('--campaigns', default=None, help='dir holding the source .l2d.sqlite files')
    ap.add_argument('--lis-dir', default=None, help='LIVIA/python, for lis.unpack_l2d2_1aa')
    ap.add_argument('--sample', type=int, default=400, help='entries to check (0 = all)')
    ap.add_argument('--seed', type=int, default=20261203)
    ap.add_argument('--client', default=None, help='l2d.js / l2d_client.js to run the JS parity with node')
    ap.add_argument('--sha', action='store_true', help='also download both .bin files and check SHA-256')
    args = ap.parse_args()

    man_path = os.path.join(args.pack, 'l2d_manifest.json')
    prov_path = os.path.join(args.pack, 'l2d_provenance.tsv.gz')
    if not os.path.exists(man_path) or not os.path.exists(prov_path):
        die(f'{args.pack} needs l2d_manifest.json and l2d_provenance.tsv.gz')
    man = json.load(open(man_path))
    decode, dec_name = load_decoder(args.lis_dir)

    server = None
    url = args.url
    if not url:
        rs = next((p for p in (os.path.join(HERE, 'l2d_range_server.py'), os.path.join(HERE, 'range_server.py')) if os.path.exists(p)), '')
        if not rs:
            die('no --url given and no l2d_range_server.py next to this file')
        import socket
        s = socket.socket(); s.bind(('127.0.0.1', 0)); port = s.getsockname()[1]; s.close()
        server = subprocess.Popen([sys.executable, rs, '--port', str(port), '--dir', args.pack, '--quiet'],
                                  stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        import time
        time.sleep(0.8)
        url = f'http://127.0.0.1:{port}/'
    try:
        return run(args, man, prov_path, decode, dec_name, url)
    finally:
        if server:
            server.terminate()


def resolve_db(name, man, campaigns):
    cands = [campaigns, os.environ.get('L2D_CAMPAIGNS')]
    cands += [s.get('dir_at_build') for s in man.get('sources', []) if s.get('file') == name]
    for d in cands:
        if d and os.path.exists(os.path.join(d, name)):
            return os.path.join(d, name)
    die(f'source DB {name} not found: pass --campaigns or set L2D_CAMPAIGNS')


def run(args, man, prov_path, decode, dec_name, url):
    with gzip.open(prov_path, 'rt', encoding='utf-8') as pv:
        pv.readline()
        lines = pv.readlines()
    if args.sample and args.sample < len(lines):
        lines = random.Random(args.seed).sample(lines, args.sample)
    print(f'pack {args.pack}: {man["counts"]["n_pairs"]:,} pairs; checking {len(lines):,} at {url}; decoder {dec_name}')

    try:
        rc = RangeClient(url)
    except Exception as e:
        die(f'cannot read the index header over HTTP Range: {e}', 1)
    if rc.n != man['counts']['n_pairs']:
        die(f'served index has {rc.n} pairs, manifest says {man["counts"]["n_pairs"]}', 1)

    conns, exp, fails = {}, [], 0
    sql = ('SELECT c.blob, jc1.seq_hash, jc2.seq_hash FROM contacts_2d c '
           'JOIN job_chains jc1 ON jc1.job_name=c.job_name AND jc1.chain=c.chain_i '
           'JOIN job_chains jc2 ON jc2.job_name=c.job_name AND jc2.chain=c.chain_j '
           'WHERE c.job_name=? AND c.chain_i=? AND c.chain_j=?')
    strategies = ['auto', 'bucket', 'fence'] if rc.fshift else ['auto']
    for line in lines:
        ent, h1, h2, src, jn, ci, cj = line.rstrip('\n').split('\t')[:7]
        if src not in conns:
            conns[src] = sqlite3.connect(f'file:{resolve_db(src, man, args.campaigns)}?mode=ro', uri=True)
        row = conns[src].execute(sql, (jn, ci, cj)).fetchone()
        if row is None:
            print(f'FAIL entry {ent}: source row {src} {jn} {ci}-{cj} missing'); fails += 1; continue
        blob, ha, hb = row
        fwd = as_lists(decode(blob, rc.pae_cutoff))
        rev = transpose(fwd)
        orders = ((ha, hb, fwd, 'A,B'),) if ha == hb else ((ha, hb, fwd, 'A,B'), (hb, ha, rev, 'B,A'))
        for strat in strategies:
            for qa, qb, want, tag in orders:
                try:
                    got = rc.lookup(qa, qb, strat)
                except Exception as e:
                    print(f'FAIL entry {ent} [{strat}] ({tag}): {e}'); fails += 1; continue
                if got is None or got['entry'] != int(ent):
                    print(f'FAIL entry {ent} [{strat}] ({tag}): lookup returned {got and got["entry"]}'); fails += 1; continue
                d = as_lists(decode(got['blob'], rc.pae_cutoff))
                if got['transpose']:
                    d = transpose(d)
                if d != want:
                    print(f'FAIL entry {ent} [{strat}] ({tag}): decoded arrays differ'); fails += 1
        exp.append({'label': f'entry {ent} {jn}', 'hashA': ha, 'hashB': hb, 'fwd': fwd, 'rev': rev})
    for c in conns.values():
        c.close()
    print(f'  python: {len(exp) * 2 * len(strategies):,} HTTP lookups, {rc.requests:,} Range requests (all 206), {rc.bytes:,} B, {fails} mismatches')

    if args.client:
        node = shutil.which('node')
        client = os.path.abspath(args.client)
        if not node:
            print('  js: skipped (node not on PATH)')
        elif not os.path.exists(client):
            die(f'--client {client} not found')
        else:
            with tempfile.TemporaryDirectory() as td:
                ep, hp = os.path.join(td, 'exp.json'), os.path.join(td, 'harness.mjs')
                json.dump(exp, open(ep, 'w'))
                open(hp, 'w').write(JS_HARNESS)
                r = subprocess.run([node, hp, client, url, ep])
                if r.returncode != 0:
                    fails += 1

    if args.sha:
        base = url.rstrip('/') + '/'
        for key, name in (('index', 'l2d_index.bin'), ('pack', 'l2d_pack.bin')):
            got = sha256_url(base + name)
            ok = got == man['files'][key]['sha256']
            print(f'  sha256 {name}: {"OK" if ok else "MISMATCH " + got}')
            fails += 0 if ok else 1

    print('PASS' if not fails else f'FAIL ({fails})')
    return 0 if not fails else 1


if __name__ == '__main__':
    sys.exit(main())
