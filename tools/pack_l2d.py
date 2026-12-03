#!/usr/bin/env python3
"""
pack_l2d.py — Production O2 Packer for LIVIA Atlas Static HTTP Range Packfiles (L2DP v1).

Converts one or more LIVIA L2D2/L2D3 SQLite sidecars (*.l2d.sqlite) into a static,
server-less HTTP Range packfile trio:
  - l2d_index.bin    (1,056-byte fixed header + 256 prefix-bucket offsets + sorted 40-byte entries)
  - l2d_pack.bin     (concatenated raw L23Z zlib-compressed bidirectional contact blobs)
  - l2d_manifest.json (counts, byte sizes, SHA-256 checksums, source & dedup provenance)

Key guarantees:
  1. Canonical symmetric keys: every pair is indexed under (h1, h2) with h1 <= h2 where
     h = sha256(f"{mol_type}:{seq}")[:24] (12 raw bytes). If original seq_hash_i > seq_hash_j,
     entry flags bit 0 (0x01) is set so the client automatically transposes on decode.
  2. Zero-WASM browser decode: any L23S (zstd) or legacy L22S/L22Z blobs are losslessly
     transcoded to L23Z (zlib RFC 1950) so browsers decode natively via
     DecompressionStream('deflate'). Existing L23Z blobs are copied verbatim.
  3. Deterministic deduplication (--dedup-policy best_ilis): when the same canonical (h1, h2)
     appears in multiple jobs or SQLites, keeps the winning row with highest best_ilis
     (tie-break: higher n_contacts, then lexicographically smaller (job_name, chain_i, chain_j)).
     This preserves exact 5-bit per-run model consensus (rank_mask) semantics without conflating
     distinct screens.
  4. Constant blob RAM & sequential SQLite scans: Pass 1 reads lightweight metadata without
     blobs to pick winners; Pass 2 streams blobs sequentially straight to l2d_pack.bin.

Usage:
  pack_l2d.py A.l2d.sqlite [B.l2d.sqlite ...] -o OUT_DIR [--min-ilis X] [--allowlist F] [--fence-shift S]
              [--species ID] [--dataset-version V] [--verify [--verify-sample N] [--lis-dir LIVIA/python]]
Spec: tools/HANDOFF_O2_L2D.md (byte layout, lookup algorithm, staging, datasets.json contract).
"""

import argparse
import datetime as _dt
import gzip
import hashlib
import json
import math
import os
import sqlite3
import statistics
import struct
import sys
import time
import zlib

try:
    import numpy as np
except ImportError:
    np = None

try:
    import zstandard as _zstd
    _ZSTD_D = _zstd.ZstdDecompressor()
except Exception:
    _ZSTD_D = None

INDEX_MAGIC = b'L2DI'
INDEX_VERSION = 1
ENTRY_STRUCT = struct.Struct('<12s12sQIHBB')  # 40 bytes, naturally aligned
HEADER_STRUCT = struct.Struct('<4sHHIHHHHIQ')  # 32 bytes: magic, ver, entry_bytes, n_pairs, pae_x100, cb_x100, flags, fence_shift, bucket_off, pack_bytes
FENCE_KEY_BYTES = 24  # h1 || h2 of every (1 << fence_shift)-th entry, appended after the entries
BUCKET_COUNT = 256
HEADER_TOTAL_BYTES = HEADER_STRUCT.size + BUCKET_COUNT * 4  # 1056 bytes

FLAG_STORED_TRANSPOSED = 0x01
HEADER_FLAG_ALL_L23Z = 0x01

MAGIC_L22S = b'L22S'
MAGIC_L22Z = b'L22Z'
MAGIC_L23S = b'L23S'
MAGIC_L23Z = b'L23Z'

assert ENTRY_STRUCT.size == 40
assert HEADER_STRUCT.size == 32
assert HEADER_TOTAL_BYTES == 1056


def seq_hash_hex(mol_type: str, seq: str) -> str:
    """Exact 24-hex-char (96-bit) content hash matching LIVIA python/lis.py:_l2d2_seq_hash."""
    return hashlib.sha256(f'{mol_type}:{seq}'.encode('utf-8')).hexdigest()[:24]


def transcode_to_l23z(blob: bytes, zlib_level: int = 6):
    """Ensure a blob is L23Z (zlib bidirectional L2D3).

    Returns (l23z_blob, tag) where tag in ('verbatim_l23z', 'zstd_l23s', 'legacy_l22').
    """
    if not blob or len(blob) < 8:
        raise ValueError(f'Corrupt/empty L2D blob (len={len(blob) if blob else 0})')
    magic = blob[:4]
    if magic == MAGIC_L23Z:
        return blob, 'verbatim_l23z'

    n = int.from_bytes(blob[4:8], 'little')
    payload = blob[8:]
    if magic == MAGIC_L23S:
        if _ZSTD_D is None:
            raise RuntimeError('Encountered L23S (zstd) blob, but zstandard is not installed.')
        raw = _ZSTD_D.decompress(payload)
        if len(raw) != 9 * n:
            raise ValueError(f'L23S raw byte length mismatch: expected {9 * n}, got {len(raw)}')
        out = MAGIC_L23Z + blob[4:8] + zlib.compress(raw, level=zlib_level)
        return out, 'zstd_l23s'

    if magic in (MAGIC_L22S, MAGIC_L22Z):
        if magic == MAGIC_L22S:
            if _ZSTD_D is None:
                raise RuntimeError('Encountered L22S (zstd) blob, but zstandard is not installed.')
            raw22 = _ZSTD_D.decompress(payload)
        else:
            raw22 = zlib.decompress(payload)
        if len(raw22) != 8 * n:
            raise ValueError(f'L22 raw byte length mismatch: expected {8 * n}, got {len(raw22)}')
        # L22 layout: di(2n) dj(2n) rm(n) cq(n) pi(n) pj(n)
        # L23 layout: di(2n) dj(2n) rm(n) cq_ij(n) cq_ji(n) pi(n) pj(n)
        prefix = raw22[:5 * n]
        cq = raw22[5 * n:6 * n]
        tail = raw22[6 * n:8 * n]
        raw23 = prefix + cq + cq + tail
        out = MAGIC_L23Z + blob[4:8] + zlib.compress(raw23, level=zlib_level)
        return out, 'legacy_l22'

    raise ValueError(f'Unsupported L2D blob magic: {magic!r}')


_F32 = struct.Struct('<f')


def _f32(x: float) -> float:
    return _F32.unpack(_F32.pack(x))[0]


def unpack_l2d_reference(blob: bytes, pae_cutoff: float = 12.0):
    """Stdlib decoder equal to LIVIA/python/lis.py:unpack_l2d2_1aa() value for value (float32 included)."""
    if not blob or len(blob) < 8:
        return {
            'res_i': [], 'res_j': [], 'rank_mask': [], 'n_ranks': [],
            'clis': [], 'clis_ij': [], 'clis_ji': [],
            'pae': [], 'pae_ij': [], 'pae_ji': [],
            'plddt_i': [], 'plddt_j': [],
        }
    magic = blob[:4]
    n = int.from_bytes(blob[4:8], 'little')
    payload = blob[8:]
    if magic in (MAGIC_L22S, MAGIC_L23S):
        if _ZSTD_D is None:
            raise RuntimeError(f'Blob uses zstd ({magic!r}) but zstandard is not installed.')
        raw = _ZSTD_D.decompress(payload)
    elif magic in (MAGIC_L22Z, MAGIC_L23Z):
        raw = zlib.decompress(payload)
    else:
        raise ValueError(f'Unknown L2D blob magic: {magic!r}')

    is_bidir = magic in (MAGIC_L23S, MAGIC_L23Z)
    off = 0
    di = struct.unpack_from(f'<{n}H', raw, off); off += 2 * n
    dj = struct.unpack_from(f'<{n}h', raw, off); off += 2 * n
    rm = list(raw[off:off + n]); off += n
    if is_bidir:
        cq_ij = list(raw[off:off + n]); off += n
        cq_ji = list(raw[off:off + n]); off += n
    else:
        cq_ij = list(raw[off:off + n]); off += n
        cq_ji = cq_ij
    pi = list(raw[off:off + n]); off += n
    pj = list(raw[off:off + n])

    res_i, res_j = [], []
    cur_i = 0
    cur_j = 0
    for idx in range(n):
        cur_i += di[idx]
        if idx == 0 or di[idx] != 0:
            cur_j = dj[idx]
        else:
            cur_j += dj[idx]
        res_i.append(cur_i)
        res_j.append(cur_j)

    n_ranks = [
        ((m >> 0) & 1) + ((m >> 1) & 1) + ((m >> 2) & 1) + ((m >> 3) & 1) + ((m >> 4) & 1)
        for m in rm
    ]
    # Same float32 arithmetic as numpy in lis.py (and Math.fround in l2d.js): round to single precision after
    # every operation. Double has >= 2*24+2 bits, so rounding a double result to float32 is exact IEEE single.
    f32 = _f32
    pc = f32(float(pae_cutoff))
    clis_ij = [f32(c / 255.0) for c in cq_ij]
    clis_ji = [f32(c / 255.0) for c in cq_ji]
    clis = [f32(0.5 * f32(a + b)) for a, b in zip(clis_ij, clis_ji)]
    pae_ij = [f32(pc * f32(1.0 - a)) for a in clis_ij]
    pae_ji = [f32(pc * f32(1.0 - b)) for b in clis_ji]
    pae = [f32(0.5 * f32(a + b)) for a, b in zip(pae_ij, pae_ji)]
    return {
        'res_i': res_i, 'res_j': res_j, 'rank_mask': rm, 'n_ranks': n_ranks,
        'clis': clis, 'clis_ij': clis_ij, 'clis_ji': clis_ji,
        'pae': pae, 'pae_ij': pae_ij, 'pae_ji': pae_ji,
        'plddt_i': [float(v) for v in pi], 'plddt_j': [float(v) for v in pj],
    }


def _open_ro(sqlite_path: str) -> sqlite3.Connection:
    return sqlite3.connect(f'file:{os.path.abspath(sqlite_path)}?mode=ro', uri=True)


def _read_meta(conn: sqlite3.Connection) -> dict:
    try:
        return dict(conn.execute('SELECT k, v FROM meta').fetchall())
    except sqlite3.OperationalError:
        return {}


def _load_allowlist(path: str):
    """Optional allowlist file (JSON list of [h1, h2] or job_names, or TSV/text lines)."""
    if not path:
        return None, None
    with open(path, 'r', encoding='utf-8') as fh:
        raw = fh.read().strip()
    if path.endswith('.json'):
        obj = json.loads(raw)
        pair_keys = set()
        job_names = set()
        for item in obj:
            if isinstance(item, (list, tuple)) and len(item) == 2:
                a, b = str(item[0]).lower(), str(item[1]).lower()
                if a > b:
                    a, b = b, a
                pair_keys.add((bytes.fromhex(a), bytes.fromhex(b)))
            elif isinstance(item, dict) and 'job_name' in item:
                job_names.add(str(item['job_name']))
            elif isinstance(item, str):
                job_names.add(item)
        return pair_keys or None, job_names or None
    job_names = {line.strip() for line in raw.splitlines() if line.strip() and not line.startswith('#')}
    return None, job_names or None


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def choose_fence_shift(n_pairs: int) -> int:
    """Pick fence stride S = 2**shift so a lookup's two index reads (bucket fence slice, one entry page)
    are balanced: fence slice = (m/S)*24 B, page = S*40 B with m = n/256 entries per bucket, so
    S ~ sqrt(0.6*m). Packs whose mean bucket is <= 16 KB (n <= ~105k) need no fence (shift 0):
    the client reads the whole bucket directly."""
    m = n_pairs / float(BUCKET_COUNT)
    if m * ENTRY_STRUCT.size <= 16384:
        return 0
    target = (0.6 * m) ** 0.5
    shift = max(4, int(round(math.log2(target))))
    return min(shift, 15)


def pack_sqlites(
    sqlite_paths,
    out_dir: str,
    min_ilis: float = 0.0,
    dedup_policy: str = 'best_ilis',
    zlib_level: int = 6,
    allow_pairs=None,
    allow_jobs=None,
    max_pairs: int = 0,
    fence_shift: int = -1,
    species: str = None,
    dataset_version: str = None,
    quiet: bool = False,
):
    if dedup_policy != 'best_ilis':
        raise ValueError(f'Unsupported dedup_policy: {dedup_policy!r} (only "best_ilis" supported)')

    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)

    # Pass 1: Read metadata + select winning (db_idx, job_name, chain_i, chain_j) per canonical (h1, h2)
    # No blobs loaded in Pass 1 -> low RAM even for multi-million pair O2 databases.
    winners = {}  # (h1_bytes, h2_bytes) -> (best_ilis, n_contacts, flags, db_idx, job_name, chain_i, chain_j)
    sources_meta = []
    pae_cutoff = None
    cb_cutoff = None
    total_input_rows = 0
    skipped_missing_hash = 0
    skipped_min_ilis = 0
    skipped_zero_contacts = 0
    duplicates_merged = 0

    for db_idx, db_path in enumerate(sqlite_paths):
        conn = _open_ro(db_path)
        meta = _read_meta(conn)
        db_pae = float(meta.get('pae_cutoff', 12.0))
        db_cb = float(meta.get('cb_cutoff', 8.0))
        if pae_cutoff is None:
            pae_cutoff, cb_cutoff = db_pae, db_cb
        else:
            if abs(db_pae - pae_cutoff) > 1e-6 or abs(db_cb - cb_cutoff) > 1e-6:
                conn.close()
                raise ValueError(
                    f'Cutoff mismatch in {db_path}: pae={db_pae}, cb={db_cb} '
                    f'vs expected pae={pae_cutoff}, cb={cb_cutoff}'
                )

        # Load job_chains mapping for this DB (fast, avoids expensive multi-way join across huge tables)
        # Actually SQLite WITHOUT ROWID PK on job_chains(job_name, chain) makes JOIN very fast & constant-RAM!
        rows_read = 0
        rows_accepted = 0
        query = '''
            SELECT c.job_name, c.chain_i, c.chain_j, c.best_ilis, c.n_contacts,
                   jc1.seq_hash, jc2.seq_hash
            FROM contacts_2d c
            LEFT JOIN job_chains jc1 ON jc1.job_name = c.job_name AND jc1.chain = c.chain_i
            LEFT JOIN job_chains jc2 ON jc2.job_name = c.job_name AND jc2.chain = c.chain_j
        '''
        cur = conn.execute(query)
        for jn, ci, cj, ilis_v, nc, hi, hj in cur:
            rows_read += 1
            total_input_rows += 1
            if not hi or not hj or len(hi) != 24 or len(hj) != 24:
                skipped_missing_hash += 1
                continue
            if nc <= 0:
                skipped_zero_contacts += 1
                continue
            ilis_f = float(ilis_v)
            if ilis_f < min_ilis:
                skipped_min_ilis += 1
                continue
            if allow_jobs is not None and jn not in allow_jobs:
                continue

            hi_b = bytes.fromhex(hi)
            hj_b = bytes.fromhex(hj)
            if hi_b <= hj_b:
                key = (hi_b, hj_b)
                flags = 0
            else:
                key = (hj_b, hi_b)
                flags = FLAG_STORED_TRANSPOSED

            if allow_pairs is not None and key not in allow_pairs:
                continue

            rows_accepted += 1
            prev = winners.get(key)
            cand = (ilis_f, int(nc), flags, db_idx, jn, ci, cj)
            if prev is None:
                if max_pairs and len(winners) >= max_pairs:
                    continue
                winners[key] = cand
            else:
                duplicates_merged += 1
                # Deterministic winner: higher best_ilis -> higher n_contacts -> smaller (job_name, ci, cj)
                if (ilis_f, int(nc)) > (prev[0], prev[1]) or (
                    (ilis_f, int(nc)) == (prev[0], prev[1]) and (jn, ci, cj) < (prev[4], prev[5], prev[6])
                ):
                    winners[key] = cand

        conn.close()
        sources_meta.append({
            'file': os.path.basename(db_path),
            'dir_at_build': os.path.dirname(os.path.abspath(db_path)),
            'pae_cutoff': db_pae,
            'cb_cutoff': db_cb,
            'rows_read': rows_read,
            'rows_eligible': rows_accepted,
        })
        if not quiet:
            print(f'[Pass 1] {os.path.basename(db_path)}: read={rows_read:,}, eligible={rows_accepted:,}, unique_total={len(winners):,}')

    if pae_cutoff is None:
        pae_cutoff, cb_cutoff = 12.0, 8.0

    # Map winning rows per DB for sequential Pass 2 streaming
    by_db = {}  # db_idx -> {(jn, ci, cj): (h1_b, h2_b, best_ilis, n_contacts, flags)}
    for (h1_b, h2_b), (ilis_f, nc, flags, db_idx, jn, ci, cj) in winners.items():
        by_db.setdefault(db_idx, {})[(jn, ci, cj)] = (h1_b, h2_b, ilis_f, nc, flags)

    # Free winners dict before Pass 2
    n_pairs = len(winners)
    winners.clear()

    pack_path = os.path.join(out_dir, 'l2d_pack.bin')
    index_path = os.path.join(out_dir, 'l2d_index.bin')
    manifest_path = os.path.join(out_dir, 'l2d_manifest.json')

    entries = []  # (h1_b, h2_b, offset, length, n_contacts_u16, flags, best_ilis_q, (db_idx, job_name, chain_i, chain_j))
    blob_lengths = []
    stats = {'verbatim_l23z': 0, 'zstd_l23s': 0, 'legacy_l22': 0, 'transposed': 0}
    pack_offset = 0
    pack_sha = hashlib.sha256()

    with open(pack_path, 'wb') as pack_fh:

        def _emit(blob, meta_rec, db_idx, jn, ci, cj):
            nonlocal pack_offset
            blob_out, tag = transcode_to_l23z(blob, zlib_level=zlib_level)
            stats[tag] += 1
            h1_b, h2_b, ilis_f, nc, flags = meta_rec
            if flags & FLAG_STORED_TRANSPOSED:
                stats['transposed'] += 1
            blen = len(blob_out)
            pack_fh.write(blob_out)
            pack_sha.update(blob_out)
            ilis_q = max(0, min(255, int(round(max(0.0, min(1.0, ilis_f)) * 255.0))))
            entries.append((h1_b, h2_b, pack_offset, blen, min(65535, nc), flags, ilis_q, (db_idx, jn, ci, cj)))
            blob_lengths.append(blen)
            pack_offset += blen

        for db_idx, db_path in enumerate(sqlite_paths):
            wanted = by_db.pop(db_idx, None)
            if not wanted:
                sources_meta[db_idx]['rows_kept'] = 0
                continue
            kept_this_db = 0
            conn = _open_ro(db_path)
            total_db_rows = sources_meta[db_idx]['rows_read']
            if len(wanted) * 50 < total_db_rows:
                # Few winners relative to DB size: WITHOUT ROWID primary-key point lookups.
                cur = conn.cursor()
                for (jn, ci, cj), meta_rec in wanted.items():
                    row = cur.execute(
                        'SELECT blob FROM contacts_2d WHERE job_name=? AND chain_i=? AND chain_j=?',
                        (jn, ci, cj),
                    ).fetchone()
                    if row is None:
                        raise RuntimeError(f'Winning row vanished between passes: {db_path} {jn} {ci}-{cj}')
                    _emit(row[0], meta_rec, db_idx, jn, ci, cj)
                    kept_this_db += 1
            else:
                # Most rows win: one sequential scan in PK order (best for NFS / spinning storage).
                for jn, ci, cj, blob in conn.execute('SELECT job_name, chain_i, chain_j, blob FROM contacts_2d'):
                    meta_rec = wanted.pop((jn, ci, cj), None)
                    if meta_rec is None:
                        continue
                    _emit(blob, meta_rec, db_idx, jn, ci, cj)
                    kept_this_db += 1
                    if not wanted:
                        break
                if wanted:
                    raise RuntimeError(f'{len(wanted)} winning rows vanished between passes in {db_path}')
            conn.close()
            sources_meta[db_idx]['rows_kept'] = kept_this_db
            if not quiet:
                print(f'[Pass 2] {os.path.basename(db_path)}: packed={kept_this_db:,} blobs (cumulative {pack_offset:,} B)')

    n_verbatim = stats['verbatim_l23z']
    n_zstd_transcoded = stats['zstd_l23s']
    n_l22_transcoded = stats['legacy_l22']
    n_transposed = stats['transposed']

    # Sort entries ascending by (h1_bytes, h2_bytes)
    entries.sort(key=lambda e: (e[0], e[1]))
    assert len(entries) == n_pairs

    # Build 256-entry prefix bucket table (bucket b = h1_bytes[0])
    bucket_counts = [0] * BUCKET_COUNT
    for e in entries:
        bucket_counts[e[0][0]] += 1
    bucket_offsets = [0] * BUCKET_COUNT
    acc = 0
    for b in range(BUCKET_COUNT):
        bucket_offsets[b] = acc
        acc += bucket_counts[b]
    assert acc == n_pairs

    # Write l2d_index.bin
    if fence_shift is None or fence_shift < 0:
        fence_shift = choose_fence_shift(n_pairs)
    fence_stride = (1 << fence_shift) if fence_shift > 0 else 0
    n_fence = ((n_pairs + fence_stride - 1) // fence_stride) if fence_stride else 0
    header_bytes = HEADER_STRUCT.pack(
        INDEX_MAGIC,
        INDEX_VERSION,
        ENTRY_STRUCT.size,
        n_pairs,
        int(round(pae_cutoff * 100.0)),
        int(round(cb_cutoff * 100.0)),
        HEADER_FLAG_ALL_L23Z,
        fence_shift,
        HEADER_STRUCT.size,
        pack_offset,
    )
    bucket_bytes = struct.pack(f'<{BUCKET_COUNT}I', *bucket_offsets)

    idx_sha = hashlib.sha256()
    with open(index_path, 'wb') as idx_fh:
        idx_fh.write(header_bytes)
        idx_sha.update(header_bytes)
        idx_fh.write(bucket_bytes)
        idx_sha.update(bucket_bytes)
        for e in entries:
            rec = ENTRY_STRUCT.pack(*e[:7])
            idx_fh.write(rec)
            idx_sha.update(rec)
        # Fence region: key (h1 || h2) of entries 0, S, 2S, ... (only when fence_shift > 0)
        for k in range(n_fence):
            e = entries[k * fence_stride]
            fk = e[0] + e[1]
            idx_fh.write(fk)
            idx_sha.update(fk)

    # Provenance sidecar (NOT needed by browsers): entry_index -> exact winning source row, for audits and --verify.
    prov_path = os.path.join(out_dir, 'l2d_provenance.tsv.gz')
    with gzip.open(prov_path, 'wt', encoding='utf-8', compresslevel=6) as pv:
        pv.write('entry\th1\th2\tsource_file\tjob_name\tchain_i\tchain_j\tflags\tn_contacts\tbest_ilis_q\n')
        for i, e in enumerate(entries):
            db_idx, jn, ci, cj = e[7]
            pv.write(f'{i}\t{e[0].hex()}\t{e[1].hex()}\t{os.path.basename(sqlite_paths[db_idx])}\t{jn}\t{ci}\t{cj}\t{e[5]}\t{e[4]}\t{e[6]}\n')

    # Sequences sidecar (NOT needed by browsers): every seq_hash in the pack with its exact sequence, so the
    # Atlas build can map its protein keys to the hashes the screen actually folded (isoforms, trimmed constructs).
    used_hashes = set()
    for e in entries:
        used_hashes.add(e[0].hex())
        used_hashes.add(e[1].hex())
    seq_path = os.path.join(out_dir, 'l2d_sequences.tsv.gz')
    n_seq_written = 0
    with gzip.open(seq_path, 'wt', encoding='utf-8', compresslevel=6) as sq:
        sq.write('seq_hash\tmol_type\tlen\tseq\n')
        for db_path in sqlite_paths:
            if not used_hashes:
                break
            conn = _open_ro(db_path)
            try:
                for sh, mt, ln, seq in conn.execute('SELECT seq_hash, mol_type, len, seq FROM sequences'):
                    if sh in used_hashes:
                        sq.write(f'{sh}\t{mt}\t{ln}\t{seq}\n')
                        used_hashes.discard(sh)
                        n_seq_written += 1
            except sqlite3.OperationalError:
                pass
            conn.close()
    n_seq_missing = len(used_hashes)

    index_size = HEADER_TOTAL_BYTES + n_pairs * ENTRY_STRUCT.size + n_fence * FENCE_KEY_BYTES
    assert os.path.getsize(index_path) == index_size
    assert os.path.getsize(pack_path) == pack_offset

    elapsed = round(time.time() - t0, 3)
    manifest = {
        'format': 'L2DP/1',
        'version': INDEX_VERSION,
        'created_utc': _dt.datetime.now(_dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        'species': species,
        'dataset_version': dataset_version,
        'pae_cutoff': pae_cutoff,
        'cb_cutoff': cb_cutoff,
        'dedup_policy': dedup_policy,
        'dedup_policy_note': (
            'Canonical key (h1, h2) with h1 <= h2 where h = sha256(f"{mol_type}:{seq}")[:24]. '
            'Duplicate pairs across jobs/DBs keep highest best_ilis (tie-break: higher n_contacts, '
            'then lexicographic job_name/chain) to preserve exact per-run 5-bit rank_mask semantics.'
        ),
        'counts': {
            'n_pairs': n_pairs,
            'n_input_rows': total_input_rows,
            'n_duplicates_merged': duplicates_merged,
            'n_skipped_missing_hash': skipped_missing_hash,
            'n_skipped_min_ilis': skipped_min_ilis,
            'n_skipped_zero_contacts': skipped_zero_contacts,
            'n_transposed_entries': n_transposed,
            'n_blobs_verbatim_l23z': n_verbatim,
            'n_blobs_transcoded_zstd': n_zstd_transcoded,
            'n_blobs_transcoded_l22': n_l22_transcoded,
        },
        'files': {
            'index': {
                'path': 'l2d_index.bin',
                'bytes': index_size,
                'sha256': idx_sha.hexdigest(),
                'header_bytes': HEADER_TOTAL_BYTES,
                'entry_bytes': ENTRY_STRUCT.size,
                'bucket_count': BUCKET_COUNT,
                'fence_shift': fence_shift,
                'fence_stride': fence_stride,
                'fence_keys': n_fence,
                'fence_offset': HEADER_TOTAL_BYTES + n_pairs * ENTRY_STRUCT.size,
                'nonempty_buckets': sum(1 for c in bucket_counts if c > 0),
                'max_bucket_entries': max(bucket_counts) if bucket_counts else 0,
                'mean_bucket_entries': round(n_pairs / BUCKET_COUNT, 2),
                'max_bucket_bytes': (max(bucket_counts) if bucket_counts else 0) * ENTRY_STRUCT.size,
            },
            'sequences': {
                'path': 'l2d_sequences.tsv.gz',
                'bytes': os.path.getsize(seq_path),
                'sha256': _sha256_file(seq_path),
                'n_sequences': n_seq_written,
                'n_hashes_without_sequence': n_seq_missing,
                'served_to_browser': False,
            },
            'provenance': {
                'path': 'l2d_provenance.tsv.gz',
                'bytes': os.path.getsize(prov_path),
                'sha256': _sha256_file(prov_path),
                'served_to_browser': False,
            },
            'pack': {
                'path': 'l2d_pack.bin',
                'bytes': pack_offset,
                'sha256': pack_sha.hexdigest(),
                'mean_blob_bytes': round(statistics.mean(blob_lengths), 1) if blob_lengths else 0,
                'median_blob_bytes': round(statistics.median(blob_lengths), 1) if blob_lengths else 0,
                'max_blob_bytes': max(blob_lengths) if blob_lengths else 0,
            },
        },
        'sources': sources_meta,
        'build_seconds': elapsed,
    }
    with open(manifest_path, 'w', encoding='utf-8') as mf:
        json.dump(manifest, mf, indent=2)
        mf.write('\n')

    if not quiet:
        print(
            f'[Done] Packed {n_pairs:,} pairs in {elapsed}s -> '
            f'l2d_index.bin ({index_size:,} B), l2d_pack.bin ({pack_offset:,} B)'
        )
    return manifest


DIRECT_BUCKET_MAX_BYTES = 16384  # client reads a whole bucket when it is at most this large


def lookup_in_pack(out_dir: str, h_a_hex: str, h_b_hex: str, strategy: str = 'auto'):
    """Exact local replica of the browser lookup (l2d_client.js findEntry), byte ranges included.

    strategy: 'auto' (whole bucket if <= 16 KB or no fence, else fence), 'bucket', or 'fence'.
    Fence path: read the bucket's fence keys (24 B each, every S-th entry), pick the page whose first
    key is the greatest fence key <= target, read that page (<= S entries), binary search it.
    """
    ha = bytes.fromhex(h_a_hex)
    hb = bytes.fromhex(h_b_hex)
    query_swapped = ha > hb
    h1, h2 = (hb, ha) if query_swapped else (ha, hb)

    idx_path = os.path.join(out_dir, 'l2d_index.bin')
    pack_path = os.path.join(out_dir, 'l2d_pack.bin')
    with open(idx_path, 'rb') as fh:
        hdr_raw = fh.read(HEADER_TOTAL_BYTES)
        magic, ver, esize, n_pairs, pae_x100, cb_x100, hflags, fshift, b_off, pack_sz = HEADER_STRUCT.unpack_from(hdr_raw, 0)
        assert magic == INDEX_MAGIC and ver == INDEX_VERSION and esize == 40
        buckets = struct.unpack_from(f'<{BUCKET_COUNT}I', hdr_raw, b_off)
        b = h1[0]
        start_i = buckets[b]
        end_i = buckets[b + 1] if b < 255 else n_pairs
        if start_i >= end_i:
            return None
        target = h1 + h2
        use_fence = fshift > 0 and (strategy == 'fence' or (
            strategy == 'auto' and (end_i - start_i) * esize > DIRECT_BUCKET_MAX_BYTES))
        if use_fence:
            S = 1 << fshift
            fence_off = HEADER_TOTAL_BYTES + n_pairs * esize
            f0 = (start_i + S - 1) // S
            f1 = (end_i + S - 1) // S
            page_lo, page_hi = start_i, end_i
            if f1 > f0:
                fh.seek(fence_off + f0 * FENCE_KEY_BYTES)
                fence = fh.read((f1 - f0) * FENCE_KEY_BYTES)
                lo_f, hi_f, best = 0, f1 - f0 - 1, -1
                while lo_f <= hi_f:
                    mid = (lo_f + hi_f) >> 1
                    if fence[mid * FENCE_KEY_BYTES:(mid + 1) * FENCE_KEY_BYTES] <= target:
                        best = mid
                        lo_f = mid + 1
                    else:
                        hi_f = mid - 1
                if best < 0:
                    page_lo, page_hi = start_i, min(end_i, f0 * S)
                else:
                    page_lo, page_hi = (f0 + best) * S, min(end_i, (f0 + best + 1) * S)
            start_i, end_i = page_lo, page_hi
            if start_i >= end_i:
                return None
        fh.seek(HEADER_TOTAL_BYTES + start_i * esize)
        buf = fh.read((end_i - start_i) * esize)

    lo, hi = 0, (end_i - start_i) - 1
    found = None
    while lo <= hi:
        mid = (lo + hi) >> 1
        off = mid * 40
        eh1 = buf[off:off + 12]
        eh2 = buf[off + 12:off + 24]
        if (eh1, eh2) == (h1, h2):
            found = ENTRY_STRUCT.unpack_from(buf, off)
            break
        elif (eh1, eh2) < (h1, h2):
            lo = mid + 1
        else:
            hi = mid - 1
    if found is None:
        return None
    _, _, blob_off, blob_len, nc_u16, flags, best_ilis_q = found
    with open(pack_path, 'rb') as pfh:
        pfh.seek(blob_off)
        blob = pfh.read(blob_len)
    effective_transpose = bool(flags & FLAG_STORED_TRANSPOSED) ^ query_swapped
    return {
        'blob': blob,
        'pae_cutoff': pae_x100 / 100.0,
        'cb_cutoff': cb_x100 / 100.0,
        'n_contacts_hdr': nc_u16,
        'flags': flags,
        'best_ilis_q': best_ilis_q,
        'effective_transpose': effective_transpose,
        'offset': blob_off,
        'length': blob_len,
        'index_bytes_read': (end_i - start_i) * esize,
        'used_fence': bool(use_fence),
    }


def verify_pack(out_dir: str, sqlite_paths, max_samples: int = 500, lis_py_dir: str = None):
    """Verify checksums, index structure, and bit-for-bit decode parity vs unpack_l2d2_1aa().

    Every packed entry is traced back to its exact winning source row through l2d_provenance.tsv.gz,
    so duplicate pairs (same canonical key in several jobs/DBs) are compared against the row that
    actually won, never a losing duplicate. Each checked entry is looked up in BOTH query orders
    (A,B) and (B,A) through the same bucket + binary-search path a browser uses.
    max_samples=0 checks every entry; otherwise an evenly strided sample (always incl. first/last).
    """
    unpack_fn = unpack_l2d_reference
    for candidate_dir in [lis_py_dir, os.environ.get('LIVIA_PYTHON_DIR')]:
        if candidate_dir and os.path.isdir(candidate_dir) and candidate_dir not in sys.path:
            sys.path.insert(0, candidate_dir)
    try:
        import lis as _lis_mod
        if hasattr(_lis_mod, 'unpack_l2d2_1aa'):
            unpack_fn = _lis_mod.unpack_l2d2_1aa
            print('[Verify] Reference decoder: LIVIA lis.unpack_l2d2_1aa()')
    except Exception:
        print('[Verify] Reference decoder: built-in unpack_l2d_reference() (lis.py not importable)')

    manifest = json.load(open(os.path.join(out_dir, 'l2d_manifest.json')))
    idx_path = os.path.join(out_dir, 'l2d_index.bin')
    pack_path = os.path.join(out_dir, 'l2d_pack.bin')
    prov_path = os.path.join(out_dir, 'l2d_provenance.tsv.gz')

    # 1. Checksums and sizes
    for key, path in (('index', idx_path), ('pack', pack_path), ('provenance', prov_path)):
        meta = manifest['files'][key]
        assert os.path.getsize(path) == meta['bytes'], f'{key} size mismatch'
        assert _sha256_file(path) == meta['sha256'], f'{key} SHA-256 mismatch'

    # 2. Header, bucket table, canonical + strictly sorted keys, in-bounds blobs
    with open(idx_path, 'rb') as fh:
        hdr = fh.read(HEADER_TOTAL_BYTES)
        magic, ver, esize, n_pairs, pae_x100, cb_x100, hflags, fshift, b_off, pack_sz = HEADER_STRUCT.unpack_from(hdr, 0)
        assert magic == INDEX_MAGIC and ver == INDEX_VERSION and esize == ENTRY_STRUCT.size
        assert n_pairs == manifest['counts']['n_pairs'] and pack_sz == manifest['files']['pack']['bytes']
        assert b_off == HEADER_STRUCT.size
        buckets = struct.unpack_from(f'<{BUCKET_COUNT}I', hdr, b_off)
        assert buckets[0] == 0
        for b in range(BUCKET_COUNT - 1):
            assert buckets[b] <= buckets[b + 1], f'Bucket table not monotonic at {b}'
        assert buckets[-1] <= n_pairs
        entries = [ENTRY_STRUCT.unpack(fh.read(ENTRY_STRUCT.size)) for _ in range(n_pairs)]
        stride = (1 << fshift) if fshift else 0
        n_fence = ((n_pairs + stride - 1) // stride) if stride else 0
        for k in range(n_fence):
            fk = fh.read(FENCE_KEY_BYTES)
            e = entries[k * stride]
            assert fk == e[0] + e[1], f'Fence key {k} != entry {k * stride} key'
        assert fh.read(1) == b'', 'Trailing bytes after index (entries + fence)'
    covered = 0
    prev_key = None
    for i, (h1, h2, off, length, nc_u16, flags, ilis_q) in enumerate(entries):
        assert h1 <= h2, f'Entry {i} not canonical (h1 > h2)'
        assert prev_key is None or (h1, h2) > prev_key, f'Entry {i} not strictly sorted / duplicate key'
        prev_key = (h1, h2)
        b = h1[0]
        b_end = buckets[b + 1] if b < 255 else n_pairs
        assert buckets[b] <= i < b_end, f'Entry {i} outside its bucket {b}'
        assert off + length <= pack_sz and length >= 8, f'Entry {i} blob out of bounds'
        assert flags & ~FLAG_STORED_TRANSPOSED == 0, f'Entry {i} has unknown flag bits'
        covered += length
    assert covered == pack_sz, 'Pack bytes not fully covered by index entries'

    # 2b. Sequences sidecar: each row's hash must equal sha256(f"{mol_type}:{seq}")[:24]
    seq_path = os.path.join(out_dir, 'l2d_sequences.tsv.gz')
    if os.path.exists(seq_path):
        meta = manifest['files'].get('sequences', {})
        assert _sha256_file(seq_path) == meta.get('sha256'), 'sequences SHA-256 mismatch'
        n_seq = 0
        with gzip.open(seq_path, 'rt', encoding='utf-8') as sq:
            sq.readline()
            for line in sq:
                sh, mt, ln, seq = line.rstrip('\n').split('\t')
                assert seq_hash_hex(mt, seq) == sh, f'Sequence hash mismatch for {sh}'
                assert int(ln) == (len(seq.split(',')) if mt not in ('protein', 'dna', 'rna') else len(seq))
                n_seq += 1
        assert n_seq == meta.get('n_sequences'), 'sequences row count mismatch'

    # 3. Provenance -> exact winning source rows
    prov = []
    with gzip.open(prov_path, 'rt', encoding='utf-8') as pv:
        header = pv.readline().rstrip('\n').split('\t')
        assert header[:4] == ['entry', 'h1', 'h2', 'source_file']
        for line in pv:
            f = line.rstrip('\n').split('\t')
            prov.append((int(f[0]), f[1], f[2], f[3], f[4], f[5], f[6], int(f[7])))
    assert len(prov) == n_pairs, 'Provenance row count != n_pairs'

    if max_samples and max_samples < n_pairs:
        step = n_pairs / float(max_samples)
        sample_idx = sorted({int(k * step) for k in range(max_samples)} | {0, n_pairs - 1})
    else:
        sample_idx = list(range(n_pairs))

    by_file = {os.path.basename(p): p for p in sqlite_paths}
    conns = {}
    pae_cutoff = pae_x100 / 100.0
    fields = ('res_i', 'res_j', 'rank_mask', 'n_ranks', 'clis', 'clis_ij', 'clis_ji',
              'pae', 'pae_ij', 'pae_ji', 'plddt_i', 'plddt_j')
    row_sql = (
        'SELECT c.blob, c.n_contacts, c.best_ilis, jc1.seq_hash, jc2.seq_hash '
        'FROM contacts_2d c '
        'JOIN job_chains jc1 ON jc1.job_name = c.job_name AND jc1.chain = c.chain_i '
        'JOIN job_chains jc2 ON jc2.job_name = c.job_name AND jc2.chain = c.chain_j '
        'WHERE c.job_name = ? AND c.chain_i = ? AND c.chain_j = ?'
    )
    checked = checked_transposed = 0
    for i in sample_idx:
        ent_i, h1x, h2x, src_file, jn, ci, cj, pflags = prov[i]
        h1, h2, off, length, nc_u16, flags, ilis_q = entries[i]
        assert ent_i == i and h1.hex() == h1x and h2.hex() == h2x and pflags == flags, f'Provenance row {i} mismatch'
        if src_file not in by_file:
            raise RuntimeError(f'--verify needs source DB {src_file} on the command line')
        if src_file not in conns:
            conns[src_file] = _open_ro(by_file[src_file])
        row = conns[src_file].execute(row_sql, (jn, ci, cj)).fetchone()
        assert row is not None, f'Source row missing: {src_file} {jn} {ci}-{cj}'
        orig_blob, nc, ilis_v, hi, hj = row
        # The stored orientation is the source row's (chain_i, chain_j) orientation.
        expect = (h2x, h1x) if flags & FLAG_STORED_TRANSPOSED else (h1x, h2x)
        assert (hi, hj) == expect, f'Orientation mismatch at entry {i}'
        assert nc_u16 == min(65535, nc)
        assert ilis_q == max(0, min(255, int(round(max(0.0, min(1.0, float(ilis_v))) * 255.0))))

        res_fwd = lookup_in_pack(out_dir, hi, hj)   # query in the source's own (i, j) order
        res_rev = lookup_in_pack(out_dir, hj, hi)   # query reversed
        if fshift:
            for strat in ('bucket', 'fence'):
                for qa, qb in ((hi, hj), (hj, hi)):
                    alt = lookup_in_pack(out_dir, qa, qb, strategy=strat)
                    assert alt is not None and alt['offset'] == off, f'{strat} lookup mismatch at entry {i}'
                    if strat == 'fence':
                        assert alt['used_fence']
        assert res_fwd is not None and res_rev is not None, f'Lookup failed for entry {i}'
        assert res_fwd['offset'] == off and res_rev['offset'] == off
        assert res_fwd['effective_transpose'] is False, 'Source order must decode untransposed'
        if hi != hj:
            assert res_rev['effective_transpose'] is True, 'Reversed order must decode transposed'
        assert res_fwd['blob'][:4] == MAGIC_L23Z, 'Packed blob must be L23Z'

        dec_orig = unpack_fn(orig_blob, pae_cutoff)
        dec_pack = unpack_fn(res_fwd['blob'], pae_cutoff)
        for field in fields:
            a = dec_orig[field].tolist() if hasattr(dec_orig[field], 'tolist') else list(dec_orig[field])
            b = dec_pack[field].tolist() if hasattr(dec_pack[field], 'tolist') else list(dec_pack[field])
            assert a == b, f'Bit-for-bit mismatch: entry {i} {src_file} {jn} {ci}-{cj} field={field}'
        assert len(dec_pack['res_i']) == nc, f'n_contacts mismatch at entry {i}'
        checked += 1
        if flags & FLAG_STORED_TRANSPOSED:
            checked_transposed += 1
    for c in conns.values():
        c.close()

    print(
        f'[Verify PASS] {n_pairs:,} index entries valid (canonical, strictly sorted, bucketed, '
        f'{pack_sz:,} pack bytes fully covered); SHA-256 OK; {checked:,} entries decode bit-for-bit '
        f'identical to their winning source row via unpack_l2d2_1aa() in both query orders '
        f'({checked_transposed:,} stored-transposed).'
    )
    return {'n_pairs': n_pairs, 'checked': checked, 'checked_transposed': checked_transposed}


def main():
    ap = argparse.ArgumentParser(description='Pack LIVIA L2D2/L2D3 SQLites into L2DP v1 static HTTP Range packfile.')
    ap.add_argument('inputs', nargs='+', help='Input .l2d.sqlite file(s)')
    ap.add_argument('-o', '--out-dir', required=True, help='Output directory for l2d_index.bin, l2d_pack.bin, l2d_manifest.json')
    ap.add_argument('--min-ilis', type=float, default=0.0, help='Minimum best_ilis filter (default 0.0)')
    ap.add_argument('--dedup-policy', default='best_ilis', choices=['best_ilis'], help='Duplicate canonical pair merge policy')
    ap.add_argument('--zlib-level', type=int, default=6, help='zlib level when transcoding L23S/L22 -> L23Z (default 6)')
    ap.add_argument('--allowlist', default=None, help='Optional JSON/text allowlist of job_names or [h1, h2] pairs')
    ap.add_argument('--max-pairs', type=int, default=0, help='Optional cap on unique pairs (0 = unlimited)')
    ap.add_argument('--fence-shift', type=int, default=-1, help='Fence stride = 2**shift entries (-1 = auto, 0 = no fence)')
    ap.add_argument('--species', default=None, help='Optional species tag in manifest')
    ap.add_argument('--dataset-version', default=None, help='Optional dataset version tag in manifest')
    ap.add_argument('--verify', action='store_true', help='Run full post-pack self-check vs unpack_l2d2_1aa()')
    ap.add_argument('--verify-sample', type=int, default=500, help='Max pairs to decode-check in --verify (0 = all)')
    ap.add_argument('--lis-dir', default=None, help='LIVIA/python dir, so --verify uses lis.unpack_l2d2_1aa (else $LIVIA_PYTHON_DIR, else a byte-identical built-in decoder)')
    ap.add_argument('--quiet', action='store_true', help='Suppress progress logs')
    args = ap.parse_args()

    allow_pairs, allow_jobs = _load_allowlist(args.allowlist)
    pack_sqlites(
        args.inputs,
        args.out_dir,
        min_ilis=args.min_ilis,
        dedup_policy=args.dedup_policy,
        zlib_level=args.zlib_level,
        allow_pairs=allow_pairs,
        allow_jobs=allow_jobs,
        max_pairs=args.max_pairs,
        fence_shift=args.fence_shift,
        species=args.species,
        dataset_version=args.dataset_version,
        quiet=args.quiet,
    )
    if args.verify:
        verify_pack(args.out_dir, args.inputs, max_samples=args.verify_sample, lis_py_dir=args.lis_dir)


if __name__ == '__main__':
    main()
