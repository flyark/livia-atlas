# HANDOFF: L2DP v1 static Range packfiles for LIVIA Atlas 2D contacts (O2 AGY)

**For:** the O2 AGY agent that packs L2D3 sidecars on O2 and stages them for `flyrnai.org/livia-atlas` + Zenodo.
**Date:** 2026-12-03.
**Status:** format, packer, verifier, and browser client (`l2d.js` + Pair page `#c-pair-2d` with live `#c-mono` Mol* 3D sync and `?l2d=` preview) are implemented, verified (§8), and published in `flyark/livia-atlas`.

| file (in `livia-atlas/`) | role |
|---|---|
| `tools/pack_l2d.py` | the packer. Single file, Python ≥ 3.8, stdlib only (+ `zstandard` only if inputs hold `L23S`/`L22S` blobs). |
| `tools/verify_l2d_parity.py` | end-to-end check of a **served** pack: HTTP 206 lookups + Python parity vs the source rows + JS parity through `l2d.js` (when `node` is present) + optional SHA-256 of the served files. No machine paths. |
| `tools/l2d_range_server.py` | local HTTP server with Range/206 + CORS + `--mount`, for tests and the Atlas `?l2d=` preview |
| `l2d.js` | zero-dependency browser Range client + Hybrid 2D contacts pair card (`window.L2D`) |

Copy the three `tools/` files (plus `l2d.js` for Node JS parity) to O2 via `git pull` on `flyark/livia-atlas` or `scp`. `verify_l2d_parity.py` imports `pack_l2d.py` from its own folder when `lis.py` is not available, and starts `l2d_range_server.py` when no `--url` is given.

---

## 1. What the packer does

Input: one or more `*.l2d.sqlite` sidecars written by `LIVIA/python/lis.py` (`_L2D2StreamingWriter`). Tables used: `contacts_2d`, `job_chains`, `sequences`, `meta`.

For every `contacts_2d` row (one chain pair of one job):

1. **Key:** `hi = job_chains[job, chain_i].seq_hash`, `hj = job_chains[job, chain_j].seq_hash`. These are 24 hex = 12 bytes, `sha256(f"{mol_type}:{seq}")[:24]`, identical to `lis._l2d2_seq_hash`. Canonical key `(h1, h2) = sorted(hi, hj)` compared as raw bytes. Entry `flags` bit 0 = 1 when the stored blob is in `(hj, hi)` order, meaning `hi > hj` and the blob's `res_i` belongs to `h2`.
2. **Blob:** written to the pack as `L23Z` (zlib). `L23Z` blobs are copied byte for byte. `L23S` (zstd) blobs are inflated and re-deflated as `L23Z`. Legacy `L22Z`/`L22S` blobs are upgraded to `L23Z` by duplicating `cq` into `cq_ij` and `cq_ji`, which is exactly how `unpack_l2d2_1aa` already reads them. Browsers then decode with the native `DecompressionStream('deflate')`, with no WASM. All four local campaign DBs checked (892k rows) are already 100% `L23Z`. Check your O2 DBs: if they were written with `zstandard` installed they will be `L23S`, and the packer transcodes them.
3. **Duplicates:** the same canonical pair can occur in several jobs or DBs, e.g. `PCGF1___RING1` and `RING1___PCGF1` run as separate jobs, or fly `Bx___Chi` and `FBgn0265598___FBgn0013764`. Policy `best_ilis`: keep the single row with the highest `best_ilis`. Ties go to higher `n_contacts`, then the lexicographically smallest `(job_name, chain_i, chain_j)`. Rows are **not** unioned, because a union would merge 5-bit `rank_mask` values from different runs into a meaningless consensus. In the full human E3/kinase DB, 4,438 of 473,620 rows were duplicates.
4. **Rows skipped:** no `job_chains` hash for either chain, `n_contacts = 0`, or `best_ilis < --min-ilis` (default 0, keeps everything).
5. **Two passes:** pass 1 reads keys and scores only (no blobs) to choose the winners. Pass 2 streams the winning blobs to `l2d_pack.bin`. If winners are < 2% of a DB it uses primary-key point lookups, otherwise one sequential scan.

## 2. Output files

Per pack directory:

| file | served to browsers | content |
|---|---|---|
| `l2d_index.bin` | **yes** (Range) | header + bucket table + sorted entries + fence |
| `l2d_pack.bin` | **yes** (Range) | concatenated `L23Z` blobs |
| `l2d_manifest.json` | yes (small JSON) | counts, sizes, SHA-256 of every file, sources, dedup note |
| `l2d_sequences.tsv.gz` | no (build input) | `seq_hash, mol_type, len, seq` for every hash in the pack |
| `l2d_provenance.tsv.gz` | no (audit) | `entry, h1, h2, source_file, job_name, chain_i, chain_j, flags, n_contacts, best_ilis_q` |

### 2.1 `l2d_index.bin` layout (all little-endian)

**Fixed header (32 B)**

| off | type | field |
|---|---|---|
| 0 | char[4] | magic `L2DI` |
| 4 | u16 | version = 1 |
| 6 | u16 | entry_bytes = 40 |
| 8 | u32 | n_pairs |
| 12 | u16 | pae_cutoff × 100 (1200) |
| 14 | u16 | cb_cutoff × 100 (800) |
| 16 | u16 | flags (bit 0 = all blobs L23Z) |
| 18 | u16 | fence_shift (0 = no fence; else fence stride S = 2^fence_shift) |
| 20 | u32 | bucket_table_offset = 32 |
| 24 | u64 | pack_bytes (size of `l2d_pack.bin`) |

**Bucket table (1,024 B at offset 32):** 256 × u32. `bucket[b]` = index of the first entry with `h1[0] == b`. The end of bucket b is `bucket[b+1]`, or `n_pairs` for b = 255. Header + table = **1,056 B**, read once per pack.

**Entries (n_pairs × 40 B at offset 1056),** sorted by `(h1, h2)` as raw bytes, strictly increasing:

| off | type | field |
|---|---|---|
| 0 | u8[12] | h1 |
| 12 | u8[12] | h2 |
| 24 | u64 | blob offset in `l2d_pack.bin` (8-byte aligned in the record) |
| 32 | u32 | blob length |
| 36 | u16 | n_contacts (capped at 65535) |
| 38 | u8 | flags (bit 0 = stored transposed) |
| 39 | u8 | round(255 × best_ilis) |

**Fence (optional, at offset 1056 + 40·n_pairs):** `ceil(n_pairs / S)` keys of 24 B (`h1 ‖ h2` of entries 0, S, 2S, …). `fence_shift` is chosen automatically so the two index reads of a lookup are balanced: S ≈ √(0.6 · n/256). Packs under about 105k pairs get no fence. Override with `--fence-shift`.

### 2.2 `l2d_pack.bin` blob = the unchanged L2D3 blob

`"L23Z"` + u32 n + zlib(`di[u16 n] dj[i16 n] rank_mask[u8 n] cq_ij[u8 n] cq_ji[u8 n] plddt_i[u8 n] plddt_j[u8 n]`). This is the same layout `lis.py pack_l2d2_1aa()` writes.

### 2.3 Lookup (browser), as implemented in `l2d_client.js` and replicated by `pack_l2d.lookup_in_pack()`

1. `hA = seqHash(seqA)`, `hB = seqHash(seqB)`. `querySwapped = hA > hB`. Key = `min ‖ max`.
2. Read `bytes=0-1055` once and cache it.
3. Bucket b = key[0]. If the bucket is ≤ 16 KB or the pack has no fence, read the whole bucket. Otherwise read the bucket's fence keys, pick the page that starts at the greatest fence key ≤ key, and read that page (≤ S entries). Binary search in RAM.
4. Read the blob `bytes=off-(off+len-1)` from `l2d_pack.bin` and inflate it.
5. Transpose iff `flags.bit0 XOR querySwapped`. Transposing swaps `res_i↔res_j`, `clis_ij↔clis_ji`, `pae_ij↔pae_ji`, `plddt_i↔plddt_j` and re-sorts by `(res_i, res_j)`. The result is always oriented A = first argument.

## 3. Running on O2

```bash
# one-time: the three tools side by side (+ l2d.js only if you want the JS parity check on O2)
mkdir -p ~/l2dp
scp livia-atlas/tools/{pack_l2d.py,verify_l2d_parity.py,l2d_range_server.py} livia-atlas/l2d.js o2:~/l2dp/
module load python/3.10.11 2>/dev/null || true          # any Python >= 3.8
python3 -c "import zstandard" 2>/dev/null || pip install --user zstandard   # only needed for L23S/L22S inputs
export LIVIA_PYTHON_DIR=/path/to/LIVIA/python           # optional: lets --verify use lis.unpack_l2d2_1aa itself
export L2D_CAMPAIGNS=/path/to/dir/with/the/.l2d.sqlite  # optional: where verify_l2d_parity.py finds source DBs
```

`--verify` and `verify_l2d_parity.py` use `lis.unpack_l2d2_1aa` when `--lis-dir` or `$LIVIA_PYTHON_DIR` points at `LIVIA/python`. Otherwise they use the built-in stdlib decoder in `pack_l2d.py`, which matches `lis.py` value for value. That was checked on 20,000 real blobs and exhaustively for every (`cq_ij`, `cq_ji`) byte pair at 4 PAE cutoffs, with float32 rounding emulated after every operation.

```bash
#!/bin/bash
#SBATCH -p short -t 0-02:00 -c 1 --mem=8G -J l2dp_human
#SBATCH -o l2dp_%x_%j.log
set -euo pipefail
OUT=/n/scratch/users/${USER:0:1}/$USER/l2dp/v0.2.0/human-predictomes
python3 ~/l2dp/pack_l2d.py \
  /path/to/human_*_L2D3.l2d.sqlite \
  -o "$OUT" --species human --dataset-version v0.2.0 \
  --verify --verify-sample 5000 --lis-dir "${LIVIA_PYTHON_DIR:-}"
# local end-to-end check before staging (serves $OUT itself on a free loopback port):
python3 ~/l2dp/verify_l2d_parity.py --pack "$OUT" --sample 1000 ${L2D_CAMPAIGNS:+--campaigns "$L2D_CAMPAIGNS"} \
  $(command -v node >/dev/null && echo --client ~/l2dp/l2d.js)
```

- **One pack per Atlas dataset id** (e.g. `human-predictomes`, `flypredictome`, `human-kinase-tf`, …). Do not build one global pack: datasets have different model counts and provenance, and Atlas already keys everything by dataset id. List several sidecars in one call when they belong to the same dataset; duplicates across them are then merged under the policy above.
- `--min-ilis X` drops low-scoring rows. Default 0 keeps every pair the sidecar has. If you filter, record the threshold in `datasets.json` so the UI can say why a pair has no 2D map.
- `--allowlist file.json` (`[[h1, h2], …]` or a list of job names) packs a subset.
- **SQLite on NFS:** the packer opens DBs read-only (`mode=ro`). Copy them to node-local `/tmp` or `/n/scratch` first if `/n/groups` I/O is slow.
- **Measured locally** (Apple SSD) on the full `human_binary_e3_kinase_L2D3.l2d.sqlite` (245 MB, 473,620 rows): pack in **3.6 s**, **5.5 s** wall including `--verify --verify-sample 3000`, **peak RSS 0.50 GB**. The sidecars came out at 0.58 MB (`l2d_sequences.tsv.gz`, 2,065 sequences) and 12.7 MB (`l2d_provenance.tsv.gz`). Budget RAM ≈ **1.1 KB per pair** and request about 2× that (`--mem=8G` covers about 3.5M pairs). Pass 1 holds one small tuple per unique pair; blobs are never all in RAM.

### 3.1 Verification (must pass before staging)

```bash
# 1) at pack time: SHA-256 of all files, header, bucket monotonicity, strict sort, fence keys, full pack coverage,
#    sequence hashes, and per-entry bit-for-bit decode vs the exact winning source row,
#    looked up in both query orders through every lookup path (bucket and fence).
python3 pack_l2d.py <sqlites...> -o OUT --verify --verify-sample 0 [--lis-dir LIVIA/python]   # 0 = every entry (5000+ for millions)

# 2) after upload: bytes on the host are the bytes you built (verify_l2d_parity.py --sha does the same)
U=https://www.flyrnai.org/livia-atlas/versions/<ver>/l2d/<id>
curl -s $U/l2d_manifest.json | python3 -m json.tool | grep sha256
curl -s $U/l2d_index.bin | sha256sum     # == files.index.sha256
curl -s $U/l2d_pack.bin  | sha256sum     # == files.pack.sha256

# 3) the host answers Range with 206, no compression, with CORS
curl -s -D - -o /dev/null -H 'Range: bytes=0-1055' -H 'Origin: https://flyark.github.io' \
  https://www.flyrnai.org/livia-atlas/versions/<ver>/l2d/<id>/l2d_index.bin
#   expect: HTTP 206, Content-Range: bytes 0-1055/<size>, Content-Length: 1056,
#           Access-Control-Allow-Origin present, Access-Control-Expose-Headers incl. Content-Range,
#           and NO Content-Encoding (gzip on .bin breaks byte offsets).

# 4) end-to-end against the live URL: HTTP 206 lookups + Python parity vs the source rows (+ JS parity through
#    l2d.js when node >= 18 is on PATH) + SHA-256 of the served files. Needs the local OUT dir (manifest + provenance)
#    and the source DBs (--campaigns, else $L2D_CAMPAIGNS, else the build-time dir recorded in the manifest).
python3 verify_l2d_parity.py --pack OUT --url $U/ --sample 400 --client l2d.js --sha \
    [--campaigns DIR] [--lis-dir LIVIA/python]
#    then repeat with the Zenodo copy (flat names): serve-side names differ, so check it with step 2's sha256sum.
```

Exit codes: 0 PASS, 1 mismatch (the lines above it say which entry, which lookup path, which field), 2 cannot run (missing DB, no decoder, unreadable header).

> [!WARNING]
> **Host configuration:** `.bin` files must be served as `application/octet-stream` with `Accept-Ranges: bytes` and without `mod_deflate` or gzip (`SetEnvIfNoCase Request_URI \.bin$ no-gzip`). They must also send CORS headers, as the existing `versions/*/*.zip` files already do for Atlas.

## 4. Expected sizes

Per pair: 40 B index + 24/S B fence + one blob. Measured mean blob sizes: **251 B** (human E3/kinase, median 200), **272 B** (fly whitelist), **485 B** (Walter whitelist), **472 B** (assembly); higher-iLIS pairs run larger (412–541 B at iLIS ≥ 0.2). The full 469,182-pair human E3/kinase pack measured **19.1 MB index + 117.9 MB pack**.

The pair counts below are the Atlas `datasets.json` species totals and only illustrate the scale. The real row count is whatever your O2 sidecars hold, and the packer reports it in the manifest.

| scale (pairs) | index | pack @ 251 B | pack @ 485 B | cold lookup: index bytes read |
|---|---|---|---|---|
| 469k (measured, human E3/kinase) | 19.1 MB | 117.9 MB (measured) | n/a | median 4.3 KB (incl. 1,056 header) |
| Fly 1.22M | 49 MB | 0.31 GB | 0.59 GB | ≈ 5.3 KB |
| Viral 1.69M | 68 MB | 0.43 GB | 0.82 GB | ≈ 6 KB |
| Human 2.34M | 94 MB | 0.59 GB | 1.13 GB | ≈ 7 KB |
| 10M (AFDB-scale) | 402 MB | 2.5 GB | 4.9 GB | ≈ 13 KB |
| 100M | 4.0 GB | 25 GB | 49 GB | ≈ 39 KB |

A cold first lookup is 3 Range reads for unfenced packs and 4 for fenced ones (header, fence slice, entry page, blob). Later lookups in the same pack reuse the cached header and slices. Measured on the 469k pack over local HTTP: median **4,555 B** total per cold lookup, p95 6,920 B, max 17,424 B. Without the fence, the same lookups read 20 KB each, and a 2.3M pack would need about 365 KB per bucket.

## 5. Staging layout

```
https://www.flyrnai.org/livia-atlas/versions/<ver>/l2d/<dataset-id>/
    l2d_index.bin
    l2d_pack.bin
    l2d_manifest.json
    l2d_sequences.tsv.gz      (optional on the web host; required in the Zenodo record)
    l2d_provenance.tsv.gz     (optional on the web host; required in the Zenodo record)
```

Zenodo stores files flat, so name them `l2d-<dataset-id>-index.bin`, `l2d-<dataset-id>-pack.bin`, `l2d-<dataset-id>-manifest.json`, and so on. The bytes must be identical to the flyrnai.org copies (same SHA-256). The client accepts explicit file URLs (`{ index, pack }`), so the flat names work. Zenodo `.../files/<name>/content` already answers Range for Atlas zips, but check it with the curl in §3.1 step 3. Per-file limit is 50 GB.

## 6. `datasets.json` contract (Atlas side)

Add one `l2d` object to each dataset entry that has a pack:

```json
"l2d": {
  "format": "L2DP/1",
  "url": "https://www.flyrnai.org/livia-atlas/versions/<ver>/l2d/<dataset-id>/",
  "fallback": {
    "index": "https://zenodo.org/api/records/<rec>/files/l2d-<dataset-id>-index.bin/content",
    "pack":  "https://zenodo.org/api/records/<rec>/files/l2d-<dataset-id>-pack.bin/content"
  },
  "pairs": 469182,
  "indexBytes": 19120224, "indexSha256": "<files.index.sha256>",
  "packBytes": 117884106, "packSha256": "<files.pack.sha256>",
  "paeCutoff": 12, "cbCutoff": 8, "models": 5, "minIlis": 0,
  "keys": "data/screens/<dataset-id>/l2d_keys.json"
}
```

Copy the numbers from `l2d_manifest.json` (`counts.n_pairs`, `files.*.bytes`, `files.*.sha256`, `pae_cutoff`, `cb_cutoff`).

**Pair page call:**

```js
const d = await L2D.fetchPairByHashWithFallback(ds.reg.l2d.url, ds.reg.l2d.fallback, hashA, hashB);
// null = this dataset has no 2D map for this pair (clean miss on the primary is final; both copies are identical)
```

> [!IMPORTANT]
> **The hash must come from the exact sequence the screen folded.** That can differ from the UniProt or AFDB sequence on the Atlas pair page: isoforms, fragments, trimmed constructs (e.g. Walter-whitelist jobs named `…__1180aa`), or fly gene-model choices. One differing residue gives a different hash and a silent miss. So the Atlas build should produce `l2d_keys.json` per dataset, `{ "<Atlas protein key>": "<seq_hash>" }`, from `l2d_sequences.tsv.gz` plus the dataset's job-name ↔ key mapping. That mapping is dataset-specific and belongs in the Atlas build, not in the packer. The pair page then calls `fetchPairByHash` with the mapped hashes, and calls `fetchPair(seqA, seqB)` only when it holds the screen's own sequences.

`l2d_keys.json` values are a single hash, or an array of hashes when a key was folded as more than one sequence. When a key maps to several hashes, the pair page tries each combination, and the first hit wins. For human datasets, map UniProt entry names in job names through `proteins.json` `occ` to Atlas keys, and verify each folded sequence against the CRC64 that Atlas's Pfam table keeps.

Residue numbers in the decoded arrays are 1-based positions in that folded sequence. When the folded sequence is not the UniProt sequence, map positions before drawing UniProt or Pfam domains. Atlas already does this for LIR indices (`toRef` in `app.js`).

## 7. Previewing a pack in Atlas before `datasets.json` lists it (`?l2d=`)

Atlas reads a pack named in the page URL: `?l2d=<folder URL>`, placed before the `#` route. The folder must hold `l2d_index.bin` and `l2d_pack.bin`, and optionally `l2d_keys.json`. When `l2d_keys.json` is present, the pair's Atlas keys are mapped through it. Otherwise Atlas hashes the sequences it has (UniProt/AFDB), which only hits when the screen folded that exact sequence. The Atlas CSP allows `connect-src 'self'` plus flyrnai.org and zenodo.org, so a preview pack must come from the page's own origin or from those hosts. Locally, serve the Atlas checkout and mount the pack on the same port:

```bash
cd livia-atlas
python3 tools/l2d_range_server.py --port 8791 --dir . --mount /l2d-preview=/path/to/pack_dir
open "http://127.0.0.1:8791/?l2d=/l2d-preview/#/human/Q00987/Q8N726"
```

For an O2 staging folder on flyrnai.org: `https://flyark.github.io/livia-atlas/?l2d=https://www.flyrnai.org/livia-atlas/versions/<ver>/l2d/<id>/#/human/<A>/<B>`. The `?l2d=` parsing and validation (http(s) only, same origin or the CSP hosts) live in `app.js`.

**Local verification pack:** A 117,925-pair human verification pack (4.9 MB index, 33.0 MB pack, `l2d_keys.json` for 7,860 Atlas keys) was built from the human E3/kinase and Walter-whitelist sidecars for end-to-end integration testing, keeping pairs that (a) map to two Atlas human keys, (b) were folded with the exact UniProt sequence (CRC64 checked against Atlas's Pfam table), and (c) were folded in an Atlas screen (`tested.bin`).

> [!WARNING]
> **Preview caveat:** this pack mixes two campaigns, so for some pairs the 2D map comes from a different run than the scores Atlas shows. For example, MDM2 × CDKN2A has L2D3 iLIS 0.569 against Atlas best iLIS 0.376. MDM2 × MLLT1, VHL × MBD3 and KEAP1 × ZBTB14 were folded in no Atlas screen at all. Production packs are built per Atlas dataset from that dataset's own runs, so the map and the scores agree.

## 8. Measured verification

| check | result |
|---|---|
| `pack_l2d.py --verify --verify-sample 0`, `test_pack/` (628 pairs from 3 DBs, fence S = 4) | PASS: all 628 entries bit-identical to `unpack_l2d2_1aa()` of their winning row, both query orders, bucket and fence paths; 493 stored transposed, incl. the duplicated fly pair |
| `--verify --verify-sample 3000`, full human E3/kinase pack (469,182 pairs, fence S = 32) | PASS |
| Bake-off harness `parity/parity_test.mjs` (Node) on `test_pack/` over HTTP 206 | PASS: 3,768 decodes (628 × 2 orders × auto/bucket/fence) field-for-field equal, incl. float32 `clis*`/`pae*`; 4,617 requests, all 206 |
| Node parity on the 469k pack (400 random pairs × 2 orders × 3 paths) | PASS: 2,400 decodes; 3,710 requests, all 206 |
| `l2d_selftest.html` in Chromium, Firefox, WebKit (Playwright) | PASS in all 3: 1,256 decodes bit-identical; every `.bin` response 206; 0 page errors |
| SHA-256: Web Crypto vs pure-JS fallback | identical on all archetype sequences + NIST vectors + a 1 MB buffer |
| `l2d_range_server.py` | 206 + `Content-Range` for `a-b` and suffix `-N` ranges, 416 out of range, 204 on OPTIONS, 200 without Range; `--mount` serves a second folder under a prefix, `..` traversal answers 404 |
| `tools/verify_l2d_parity.py` on `atlas_live_pack` (117,925 pairs; 300 sampled; auto-served; `lis.py` decoder) | PASS: 1,800 HTTP lookups (all 206), 0 Python mismatches; JS (`l2d_client.js`, auto/bucket/fence) 1,800 decodes, 0 mismatches; served SHA-256 OK |
| `tools/verify_l2d_parity.py` on `test_pack` (all 628; no env vars; built-in stdlib decoder) | PASS: 3,768 HTTP lookups, 3,768 JS decodes, 0 mismatches |
| built-in stdlib decoder vs `lis.unpack_l2d2_1aa` | identical on 20,000 real blobs and on all 65,536 (`cq_ij`, `cq_ji`) pairs × 4 PAE cutoffs |
| ChimeraX 1.12 `--nogui` opening the exported `.pb` | `;` comment + `; radius/halfbond/dashes =` lines load (2 bonds); a `#` comment line aborts the import (`readpbonds.py:59`), so comments must use `;` |

The JS decoder applies `Math.fround` at every step where numpy rounds to float32, so `clis_ij` (`uint8 / 255`), `pae_ij` (`cutoff × (1 − clis)`) and the means are the identical float32 values, not just close ones.
