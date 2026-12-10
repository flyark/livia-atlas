/*
 * afk.js — Live AlphaFold Kinome (AFK) integration for LIVIA Atlas (Step 1 prototype)
 * Queries EMBL-EBI's public AlphaFold Database Kinome API directly from the browser.
 * Data: Google DeepMind & EMBL-EBI (Basu et al., 2026) · License: CC BY-NC 4.0 (non-commercial research only).
 */
(function (root) {
  'use strict';

  const API_BASE = 'https://alphafold.ebi.ac.uk/api';
  const UP_RE = /^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$/i;

  // Table 2 organism coverage and half-open ETD@10 lower thresholds [low, medium, high, very high]
  const AFK_SPECIES = {
    human: { taxid: 9606, totalKinases: 372, cuts: [1.25, 1.75, 2.25, 2.75] },
    'mus-musculus': { taxid: 10090, totalKinases: 338, cuts: [0.95, 1.45, 1.95, 2.50] },
    fly: { taxid: 7227, totalKinases: 166, cuts: [0.55, 0.90, 1.25, 1.65] },
    worm: { taxid: 6239, totalKinases: 191, cuts: [0.55, 0.90, 1.30, 1.70] },
    yeast: { taxid: 559292, totalKinases: 127, cuts: [0.40, 0.65, 1.05, 1.50] },
    'schizosaccharomyces-pombe': { taxid: 284812, totalKinases: 109, cuts: [0.35, 0.60, 0.95, 1.35] },
  };

  const TIER_KEY = { 'very high': 'vh', high: 'hi', medium: 'med', low: 'lo', 'very low': 'vlo' };
  const TIER_LBL = { 'very high': 'Very High', high: 'High', medium: 'Medium', low: 'Low', 'very low': 'Very Low' };
  const TIER_COL = { 'very high': '#6B21A8', high: '#0B7A61', medium: '#B45309', low: '#526277', 'very low': '#8A96A6' };

  const sitesCache = new Map();
  const annCache = new Map();
  const siteAnnCache = new Map();
  const kinSumCache = new Map();
  const kinSubCache = new Map();

  const supportsSpecies = (spId) => !!AFK_SPECIES[spId];

  function tierOf(spId, etd) {
    const cfg = AFK_SPECIES[spId];
    const v = Number(etd);
    if (!cfg || !Number.isFinite(v)) return 'very low';
    const [lo, med, hi, vh] = cfg.cuts;
    if (v >= vh) return 'very high';
    if (v >= hi) return 'high';
    if (v >= med) return 'medium';
    if (v >= lo) return 'low';
    return 'very low';
  }

  // Fig. 2e singleton-kinase rule: keep sites meeting ETD@10 low cutoff OR calibrated P(k, s) >= 0.25
  function isActionableSite(spId, etd, prob) {
    const cfg = AFK_SPECIES[spId];
    const lo = cfg ? cfg.cuts[0] : 1.25;
    return (Number.isFinite(+etd) && +etd >= lo) || (Number.isFinite(+prob) && +prob >= 0.25);
  }

  function candidateAccs(row) {
    if (!row) return [];
    const seen = new Set();
    const out = [];
    const add = (raw) => {
      for (const tok of String(raw || '').split(/[\s,;]+/)) {
        const s = tok.trim();
        if (!s || !UP_RE.test(s) || seen.has(s)) continue;
        seen.add(s);
        out.push(s);
      }
    };
    add(row.acc);
    add(row.key);
    for (const o of row.occ || []) add(o.name);
    add(row.id);
    return out;
  }

  async function apiJson(path, init = null) {
    const res = await fetch(`${API_BASE}${path}`, init || undefined);
    if (res.status === 404) return null;
    if (!res.ok) throw new Error(`AFDB Kinome API returned HTTP ${res.status}`);
    return res.json();
  }

  async function fetchPhosphoSites(accs) {
    const list = (accs || []).filter(Boolean);
    if (!list.length) return null;
    const key = list.join(',');
    if (sitesCache.has(key)) return sitesCache.get(key);
    const p = (async () => {
      const data = await apiJson('/phosphorylation-sites', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(list),
      }).catch(() => null);
      const rows = (data && data.results) || [];
      for (const acc of list) {
        const hit = rows.find((r) => r.accession === acc && Array.isArray(r.sites) && r.sites.length > 0);
        if (hit) {
          const sites = hit.sites
            .slice()
            .sort((a, b) => (a.residue_number || 0) - (b.residue_number || 0))
            .map((s) => ({ pos: +s.residue_number, res: s.residue || '', etd: Number(s.score) }));
          return { acc: hit.accession, count: hit.count || sites.length, sites };
        }
      }
      return null;
    })();
    sitesCache.set(key, p);
    const out = await p;
    if (!out) sitesCache.delete(key);
    return out;
  }

  async function fetchSubstrateAnnotations(acc) {
    if (!acc) return null;
    if (annCache.has(acc)) return annCache.get(acc);
    const p = apiJson(`/kinase-annotations/${encodeURIComponent(acc)}`).catch(() => null);
    annCache.set(acc, p);
    const out = await p;
    if (!out) annCache.delete(acc);
    return out;
  }

  async function fetchSiteKinases(acc, residue) {
    if (!acc || !residue) return null;
    const key = `${acc}:${residue}`;
    if (siteAnnCache.has(key)) return siteAnnCache.get(key);
    const p = apiJson(`/kinase-annotations/${encodeURIComponent(acc)}?residue=${encodeURIComponent(residue)}`)
      .then((d) => (d && Array.isArray(d.results) && d.results[0]) || null)
      .catch(() => null);
    siteAnnCache.set(key, p);
    const out = await p;
    if (!out) siteAnnCache.delete(key);
    return out;
  }

  async function fetchKinaseSummary(accs) {
    const list = (accs || []).filter(Boolean);
    if (!list.length) return null;
    const key = list.join(',');
    if (kinSumCache.has(key)) return kinSumCache.get(key);
    const p = (async () => {
      for (const acc of list) {
        const d = await apiJson(`/kinase-summary/${encodeURIComponent(acc)}`).catch(() => null);
        if (d && d.kinase_accession) return { acc: d.kinase_accession, ...d };
      }
      return null;
    })();
    kinSumCache.set(key, p);
    return p;
  }

  async function fetchKinaseSubstrates(acc, { rank = 10, limit = 50, offset = 0 } = {}) {
    if (!acc) return null;
    const key = `${acc}:${rank}:${limit}:${offset}`;
    if (kinSubCache.has(key)) return kinSubCache.get(key);
    const qs = `kinase_score_rank=${encodeURIComponent(rank)}&limit=${encodeURIComponent(limit)}&offset=${encodeURIComponent(offset)}`;
    const p = apiJson(`/kinase-substrates/${encodeURIComponent(acc)}?${qs}`).catch(() => null);
    kinSubCache.set(key, p);
    const out = await p;
    if (!out) kinSubCache.delete(key);
    return out;
  }

  function probStyle(prob) {
    const v = Number(prob);
    if (!Number.isFinite(v)) return 'background:#F1F3F6;color:#5F6771';
    if (v >= 0.45) return 'background:#F3EAFB;color:#581C87;font-weight:700';
    if (v >= 0.25) return 'background:#E1F1EB;color:#0A5C49;font-weight:700';
    if (v >= 0.12) return 'background:#F6EEDC;color:#7C5300;font-weight:600';
    return 'background:#F1F3F6;color:#526277';
  }

  function tierPill(spId, etd, rawCls, esc) {
    const cls = rawCls && TIER_KEY[rawCls] ? rawCls : tierOf(spId, etd);
    const tk = TIER_KEY[cls] || 'vlo';
    return `<span class="afk-tier t-${tk}" title="Site trust ETD@10 = ${Number.isFinite(+etd) ? (+etd).toFixed(2) : '—'} (${TIER_LBL[cls] || cls})">${esc(TIER_LBL[cls] || cls)}</span>`;
  }

  function minDist(pos, arr) {
    if (!arr || !arr.length) return Infinity;
    let best = Infinity;
    for (let i = 0; i < arr.length; i++) {
      const d = Math.abs(arr[i] - pos);
      if (d < best) best = d;
    }
    return best;
  }

  function overlapOfSite(pos, side) {
    if (!side) return { kind: 'none', cls: 'none', label: 'Model loading…', tip: '' };
    const lir = side.lir || [];
    const clir = side.clir || [];
    if (!lir.length && !clir.length) {
      return { kind: 'none', cls: 'none', label: 'No 3D interface', tip: 'The selected LIVIA model has no LIR or cLIR contacts' };
    }
    const dc = minDist(pos, clir);
    const dl = minDist(pos, lir);
    if (dc === 0) {
      return { kind: 'direct', cls: 'direct', label: 'At cLIR', distClir: 0, tip: 'At a predicted contact residue (cLIR: PAE ≤ 12 Å, Cβ ≤ 8 Å)' };
    }
    if (dc <= 5) {
      return { kind: 'direct', cls: 'direct', label: `Near cLIR (±${dc} aa)`, distClir: dc, tip: `Within ${dc} aa in sequence of a predicted contact residue (cLIR; 1D sequence offset, not 3D distance)` };
    }
    if (dl === 0) {
      return { kind: 'lir', cls: 'lir', label: 'In LIR', distClir: dc, tip: `At a PAE ≤ 12 Å LIR residue (${Number.isFinite(dc) ? `${dc} aa in sequence from nearest cLIR` : 'no cLIR'})` };
    }
    if (dl <= 3) {
      return { kind: 'lir', cls: 'lir', label: `Near LIR (±${dl} aa)`, distClir: dc, tip: `Within ${dl} aa in sequence of a PAE ≤ 12 Å LIR residue (${Number.isFinite(dc) ? `${dc} aa in sequence from nearest cLIR` : 'no cLIR'})` };
    }
    return {
      kind: 'distal',
      cls: 'distal',
      label: Number.isFinite(dc) ? `Distal (${dc} aa)` : `Distal (${dl} aa)`,
      distClir: dc,
      tip: `Outside LIR (${Number.isFinite(dc) ? `${dc} aa in sequence from nearest cLIR contact` : `${dl} aa in sequence from nearest LIR`})`,
    };
  }

  function buildAccRowMap(sp) {
    const byAcc = new Map();
    const put = (acc, r) => {
      const k = String(acc || '').trim();
      if (!k) return;
      const cur = byAcc.get(k);
      if (!cur || ((r.partners || 0) > (cur.partners || 0)) || ((r.best || -1) > (cur.best || -1))) {
        byAcc.set(k, r);
      }
    };
    for (const r of (sp && sp.rows) || []) {
      if (r.acc) put(r.acc, r);
      put(r.key, r);
      for (const o of r.occ || []) put(o.name, r);
    }
    return byAcc;
  }

  function createPairAtlasHelper(ctx, accToRow) {
    const { sp, edgesFor, testedFor, bandOf, bandLabel, BAND_TXT, BAND_W, esc, gone } = ctx;
    const cache = new Map();
    const pending = new Set();

    const ensure = (subRow, kinList, onDone) => {
      if (!subRow || !kinList || !kinList.length) return;
      const toQuery = [];
      const ij = [];
      for (const k of kinList) {
        const ka = k.kinase_accession;
        const cKey = `${subRow.key}:${ka}`;
        if (cache.has(cKey) || pending.has(cKey)) continue;
        const kinRow = accToRow.get(ka) || null;
        if (!kinRow) {
          cache.set(cKey, { row: null, tested: false, best: NaN });
          continue;
        }
        pending.add(cKey);
        toQuery.push({ cKey, kinRow });
        ij.push([subRow.i, kinRow.i]);
      }
      if (!toQuery.length) return;
      Promise.all([
        typeof edgesFor === 'function' ? edgesFor(sp, ij).catch(() => null) : Promise.resolve(null),
        typeof testedFor === 'function' ? testedFor(sp, ij).catch(() => null) : Promise.resolve(null),
      ]).then(([edgeMap, testedMap]) => {
        for (const { cKey, kinRow } of toQuery) {
          pending.delete(cKey);
          const kk = `${Math.min(subRow.i, kinRow.i)},${Math.max(subRow.i, kinRow.i)}`;
          const e = edgeMap && edgeMap.get(kk);
          const t = testedMap && testedMap.get(kk);
          const hasTested = t !== undefined && t !== -1;
          const best = e ? e.best : (hasTested ? t : NaN);
          cache.set(cKey, { row: kinRow, tested: !!(e || hasTested), best });
        }
        if (!gone() && onDone) onDone();
      }).catch(() => {
        for (const { cKey, kinRow } of toQuery) {
          pending.delete(cKey);
          if (!cache.has(cKey)) cache.set(cKey, { row: kinRow, tested: false, best: NaN });
        }
      });
    };

    const renderPanel = (subRow, selData, onDone) => {
      const top5 = selData.kinases.slice(0, 5);
      ensure(subRow, top5, onDone);
      const bndOf = bandOf || ((v) => (v >= 0.551 ? 1 : v >= 0.339 ? 5 : v >= 0.223 ? 10 : 0));
      const bndLbl = bandLabel || { 1: 'High', 5: 'Medium', 10: 'Acceptable', 0: 'Below cutoff' };
      const bndTxt = BAND_TXT || { 1: '#6B21A8', 5: '#0C735C', 10: '#875F00', 0: '#5F6771' };
      const bndW = BAND_W || { 1: 700, 5: 600, 10: 500, 0: 400 };
      const subLabel = (subRow && (subRow.gene || subRow.key)) || '';
      return `<div class="afk-site-panel">
        <div class="afk-site-hd">
          <b>${esc(subLabel)} ${esc(selData.unp_residue_name + selData.unp_residue_number)}</b>
          <span>ETD@10 = <b>${Number(selData.site_prediction_confidence).toFixed(2)}</b></span>
          ${tierPill(sp.id, selData.site_prediction_confidence, selData.confidence_classification, esc)}
          <span class="muted">· Top candidate ${esc(sp.reg.label)} Ser/Thr kinases (out of ${selData.kinases.length})</span>
        </div>
        <div class="tbl-wrap"><table class="pt compact" data-enh="1">
          <thead><tr><th class="c">Rank</th><th>Kinase</th><th>Group / Family</th><th class="n">AFK P(k,s)</th><th class="n">iLIS</th><th>LIVIA Atlas</th></tr></thead>
          <tbody>${top5.map((k, idx) => {
            const cKey = subRow ? `${subRow.key}:${k.kinase_accession}` : '';
            const hit = cKey ? cache.get(cKey) : null;
            let ilisCell = '<span class="muted">Checking…</span>';
            let pairCell = '<span class="muted">—</span>';
            if (hit) {
              if (hit.tested && Number.isFinite(hit.best)) {
                const b = bndOf(hit.best);
                ilisCell = `<b style="color:${bndTxt[b]};font-weight:${bndW[b]}">${hit.best.toFixed(3)}</b> <span class="band b${b}">${bndLbl[b]}</span>`;
                pairCell = `<a href="#/${sp.id}/${encodeURIComponent(subRow.key)}/${encodeURIComponent(hit.row.key)}" target="_blank" rel="noopener">Open pair ↗</a>`;
              } else if (hit.row) {
                ilisCell = '<span class="muted">Not folded</span>';
                pairCell = `<a href="#/${sp.id}/${encodeURIComponent(hit.row.key)}">Kinase →</a>`;
              } else {
                ilisCell = '<span class="muted">Not in Atlas</span>';
                pairCell = '<span class="muted">—</span>';
              }
            }
            return `<tr>
              <td class="c">#${idx + 1}</td>
              <td><b>${esc(k.kinase_name || k.kinase_accession)}</b> <span class="muted">${esc(k.kinase_accession)}</span></td>
              <td class="muted">${esc([k.kinase_group, k.kinase_family].filter(Boolean).join(' / '))}</td>
              <td class="n"><span class="band" style="${probStyle(k.score)}">${Number(k.score).toFixed(2)}</span></td>
              <td class="n">${ilisCell}</td>
              <td>${pairCell}</td>
            </tr>`;
          }).join('')}</tbody>
        </table></div>
      </div>`;
    };

    return { renderPanel };
  }

  function toRanges(nums) {
    if (!nums || !nums.length) return [];
    const s = [...new Set(nums)].sort((a, b) => a - b);
    const out = [];
    let a = s[0], z = s[0];
    for (let i = 1; i < s.length; i++) {
      if (s[i] <= z + 1) z = s[i];
      else { out.push([a, z]); a = z = s[i]; }
    }
    out.push([a, z]);
    return out;
  }

  function buildAf3Json(kinGene, kinSeq, subGene, subSeq) {
    const clean = (g) => String(g || 'protein').replace(/[^A-Za-z0-9_.-]+/g, '_');
    return JSON.stringify([{
      name: `afk_${clean(kinGene)}_${clean(subGene)}_ADP_2MG`,
      modelSeeds: [1],
      sequences: [
        { protein: { id: 'A', sequence: kinSeq } },
        { protein: { id: 'B', sequence: subSeq } },
        { ligand: { id: 'C', ccdCodes: ['ADP'] } },
        { ion: { id: 'D', ccdCodes: ['MG'] } },
        { ion: { id: 'E', ccdCodes: ['MG'] } },
      ],
      dialect: 'alphafoldserver',
      version: 1,
    }], null, 2);
  }

  function buildPartnerAccLookup(sp, B) {
    const byKey = new Map((B && B.partners || []).map((p) => [p.id, p]));
    const byAcc = new Map();
    const put = (acc, r, p) => {
      const k = String(acc || '').trim();
      if (!k) return;
      const cur = byAcc.get(k);
      if (!cur || ((p ? p.best : -1) > (cur.partner ? cur.partner.best : -1))) {
        byAcc.set(k, { row: r, partner: p || null });
      }
    };
    for (const r of (sp && sp.rows) || []) {
      const p = byKey.get(r.key) || null;
      if (r.acc) put(r.acc, r, p);
      put(r.key, r, p);
      for (const o of r.occ || []) put(o.name, r, p);
    }
    return byAcc;
  }

  function upsertJumpPill(targetHost, opts) {
    const actions = document.querySelector('.phead .actions');
    if (!actions || !targetHost) return;
    let btn = document.getElementById('afk-jump-btn');
    if (!btn || !actions.contains(btn)) {
      btn = document.createElement('button');
      btn.type = 'button';
      btn.id = 'afk-jump-btn';
      actions.appendChild(btn);
    }
    btn.className = 'btn afk-jump' + (opts && opts.accent ? ' has-clir' : '');
    btn.textContent = (opts && opts.label) || 'AlphaFold Kinome ↓';
    btn.title = (opts && opts.title) || 'Jump to AlphaFold Kinome section';
    btn.onclick = () => {
      if (opts && opts.onBeforeScroll) opts.onBeforeScroll();
      const topH = (document.querySelector('.top')?.offsetHeight || 56) + (document.querySelector('.subnav')?.offsetHeight || 42) + 14;
      window.scrollTo({ top: targetHost.getBoundingClientRect().top + window.scrollY - topH, behavior: 'auto' });
    };
  }

  async function hydrateAllSiteKinases(acc, siteKinCache, inflightSet, doneSet, isGone, onDone) {
    if (!acc || inflightSet.has(acc) || doneSet.has(acc)) return;
    inflightSet.add(acc);
    const ann = await fetchSubstrateAnnotations(acc);
    if (isGone && isGone()) return;
    doneSet.add(acc);
    if (ann && Array.isArray(ann.results)) {
      for (const r of ann.results) {
        const pos = +r.unp_residue_number;
        if (!Number.isFinite(pos)) continue;
        const sorted = (r.kinases || []).slice().sort((a, b) => (b.score || 0) - (a.score || 0));
        siteKinCache.set(`${acc}:${pos}`, { ...r, kinases: sorted });
      }
    }
    if (onDone) onDone();
  }

  // ── 1D Lollipop SVG Track (Pair page + Protein substrate view) ──
  function renderLollipopSvg(svgHost, opts) {
    if (!svgHost) return;
    const {
      len, items, selectedPos, mode, lirRanges, clirRanges, bandSpans,
      queryCol = '#00897B', queryLight = '#80CBC4', spId, esc,
      onHover, onClick,
    } = opts;
    const isPairTrack = mode === 'pair' || mode === 'ptm';
    const L = Math.max(1, len || 1);
    const W = 920, padL = 36, padR = 24, iw = W - padL - padR;
    const H = isPairTrack ? 90 : 86;
    const baseY = H - 22;
    const maxStem = baseY - 26;
    const xOf = (pos) => padL + ((Math.max(1, Math.min(L, pos)) - 0.5) / L) * iw;
    const maxVal = mode === 'pair' ? 1 : Math.max(2.8, ...items.map((d) => d.etd || 0));
    const OVL_COL = { direct: '#0B7A61', lir: '#2471A3', distal: '#7C8B9E', none: '#94A3B8' };

    let bgBands = '';
    if (bandSpans && bandSpans.length) {
      for (const b of bandSpans) {
        const x1 = padL + ((Math.max(1, b.s) - 1) / L) * iw;
        const x2 = padL + (Math.min(L, b.e) / L) * iw;
        bgBands += `<rect x="${x1.toFixed(1)}" y="4" width="${Math.max(2, x2 - x1).toFixed(1)}" height="${(baseY - 4).toFixed(1)}" fill="${esc(b.color)}" opacity="0.11" rx="2"><title>${esc(b.label || '')}</title></rect>`;
      }
    }

    let trackBars = `<rect x="${padL}" y="${baseY}" width="${iw}" height="7" rx="3.5" fill="#E5E9F0"/>`;
    if (lirRanges && lirRanges.length) {
      for (const [s, e] of lirRanges) {
        const x1 = padL + ((Math.max(1, s) - 1) / L) * iw;
        const x2 = padL + (Math.min(L, e) / L) * iw;
        trackBars += `<rect x="${x1.toFixed(1)}" y="${baseY}" width="${Math.max(2, x2 - x1).toFixed(1)}" height="7" fill="${queryLight}" opacity="0.85"><title>LIR ${s}–${e}</title></rect>`;
      }
    }
    if (clirRanges && clirRanges.length) {
      for (const [s, e] of clirRanges) {
        const x1 = padL + ((Math.max(1, s) - 1) / L) * iw;
        const x2 = padL + (Math.min(L, e) / L) * iw;
        trackBars += `<rect x="${x1.toFixed(1)}" y="${baseY}" width="${Math.max(2, x2 - x1).toFixed(1)}" height="7" fill="${queryCol}"><title>cLIR ${s}–${e}</title></rect>`;
      }
    }

    // Simple 1-axis residue ticks
    const step = L > 2000 ? 500 : L > 900 ? 200 : L > 350 ? 100 : 50;
    let axis = '';
    const ticks = [1];
    for (let t = step; t < L - step * 0.25; t += step) ticks.push(t);
    if (L > 1) ticks.push(L);
    for (const t of ticks) {
      const tx = xOf(t).toFixed(1);
      axis += `<line x1="${tx}" y1="${baseY + 7}" x2="${tx}" y2="${baseY + 10}" stroke="#CBD5E1" stroke-width="1"/>`;
      axis += `<text x="${tx}" y="${baseY + 19}" text-anchor="${t === 1 ? 'start' : t === L ? 'end' : 'middle'}" font-size="9.5" fill="#64748B" font-family="ui-monospace, monospace">${t}</text>`;
    }

    // Collision-spaced top labels (up to 6 highlights)
    const rankedForLabel = items
      .slice()
      .sort((a, b) => (mode === 'pair' ? (b.prob - a.prob) : (b.etd - a.etd)))
      .slice(0, 7);
    const labelPos = new Set();
    const placedX = [];
    const selItem = selectedPos ? items.find((d) => d.pos === selectedPos) : null;
    if (selItem) {
      placedX.push(xOf(selItem.pos));
      labelPos.add(selItem.pos);
    }
    for (const d of rankedForLabel) {
      if (d.pos === selectedPos) continue;
      const xx = xOf(d.pos);
      if (placedX.some((px) => Math.abs(px - xx) < 42)) continue;
      placedX.push(xx);
      labelPos.add(d.pos);
    }

    let lollies = '';
    let labels = '';
    for (const d of items) {
      const x = xOf(d.pos);
      const val = mode === 'pair' ? (d.prob || 0) : (d.etd || 0);
      const h = 8 + Math.min(1, Math.max(0, val / maxVal)) * maxStem;
      const y = baseY - h;
      const cls = d.tier && TIER_COL[d.tier] ? d.tier : tierOf(spId, d.etd);
      const col = isPairTrack ? (OVL_COL[(d.ovl && d.ovl.cls) || 'none'] || '#94A3B8') : (TIER_COL[cls] || '#526277');
      const isSel = selectedPos === d.pos;
      const r = isSel ? 5.0 : (mode === 'pair' ? (d.prob >= 0.25 ? 4.2 : 3.2) : (d.etd >= (AFK_SPECIES[spId]?.cuts[1] || 1.75) ? 4.2 : 3.2));
      const tip = mode === 'pair'
        ? `${d.res}${d.pos} · P=${d.prob.toFixed(2)} (rank #${d.rank}/${d.totalKinases}) · ETD=${d.etd.toFixed(2)} (${TIER_LBL[cls] || cls})${d.ovl && d.ovl.label ? ` · ${d.ovl.label}` : ''}`
        : mode === 'ptm'
          ? `${d.res}${d.pos} · ETD=${d.etd.toFixed(2)} (${TIER_LBL[cls] || cls})${d.ovl && d.ovl.label ? ` · ${d.ovl.label}` : ''} · click to inspect candidate kinases`
          : `${d.res}${d.pos} · ETD=${d.etd.toFixed(2)} (${TIER_LBL[cls] || cls}) · click to view top kinases`;
      lollies += `<g class="afk-pin${isSel ? ' sel' : ''}" data-pos="${d.pos}" tabindex="0" role="button" aria-label="${esc(tip)}">
        <line x1="${x.toFixed(1)}" y1="${baseY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${isSel ? '#1A5276' : col}" stroke-width="${isSel ? 2.0 : 1.2}" opacity="${isSel ? 1 : 0.8}"/>
        <circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${col}" stroke="${isSel ? '#1A5276' : '#fff'}" stroke-width="${isSel ? 2.0 : 1.0}"/>
        <title>${esc(tip)}</title>
      </g>`;
      if (labelPos.has(d.pos)) {
        const ly = Math.max(11, y - r - 4);
        labels += `<text x="${x.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="10" font-weight="${isSel ? 700 : 600}" fill="${isSel ? '#1A5276' : '#1E293B'}" font-family="ui-monospace, monospace" pointer-events="none">${esc(d.res + d.pos)}</text>`;
      }
    }

    const capHtml = isPairTrack
      ? `<span><b>${mode === 'pair' ? 'AFK P(k,s)' : 'ETD@10'}</b> (height)</span><span><i class="afk-dot" style="background:#0B7A61"></i>At/near cLIR</span><span><i class="afk-dot" style="background:#2471A3"></i>In LIR</span><span><i class="afk-dot" style="background:#7C8B9E"></i>Distal</span><span><i class="afk-dot" style="background:#94A3B8"></i>No interface</span><span class="muted">· bar: LIR / cLIR</span>`
      : `<span><b>ETD@10</b> (height)</span><span><i class="afk-dot" style="background:#6B21A8"></i>Very high</span><span><i class="afk-dot" style="background:#0B7A61"></i>High</span><span><i class="afk-dot" style="background:#9A6700"></i>Medium</span><span><i class="afk-dot" style="background:#526277"></i>Low</span><span class="muted">· shaded bands = cLIP sites</span>`;
    svgHost.innerHTML = `<div class="afk-svg-cap">${capHtml}</div>
      <svg class="afk-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="Phosphorylation sites across substrate sequence">
      ${bgBands}${trackBars}${axis}${lollies}${labels}
    </svg>`;

    svgHost.querySelectorAll('.afk-pin').forEach((el) => {
      const pos = +el.dataset.pos;
      el.onmouseenter = () => onHover && onHover(pos);
      el.onmouseleave = () => onHover && onHover(0);
      el.onclick = () => onClick && onClick(pos);
      el.onkeydown = (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onClick && onClick(pos); } };
    });
  }

  // ── Mount A: Pair Page Card (Catalytic cLIR vs Distal Docking) ──
  async function mountPairCard(host, ctx) {
    const ctrl = { refresh() {} };
    if (!host || !ctx || !supportsSpecies(ctx.sp.id)) return ctrl;
    const { sp, P, O, getIface, onSelectRes, onHoverRes, onSites, esc, fmtInt, tipQ, mountSections, gone } = ctx;
    const accToRow = buildAccRowMap(sp);
    const pairAtlas = createPairAtlasHelper(ctx, accToRow);
    const emitPairSites = (byIdx) => {
      if (typeof onSites !== 'function') return;
      const fmtList = (arr) => (arr || []).map((s) => {
        const t = s.tier && TIER_LBL[s.tier] ? s.tier : tierOf(sp.id, s.etd);
        return { pos: s.pos, res: s.res || '', etd: s.etd, tier: t, label: TIER_LBL[t] || t, col: TIER_COL[t] || '#526277' };
      });
      onSites([fmtList(byIdx[0]), fmtList(byIdx[1])]);
    };

    const [sumP, sumO] = await Promise.all([
      fetchKinaseSummary(candidateAccs(P)),
      fetchKinaseSummary(candidateAccs(O)),
    ]);
    if (gone()) return ctrl;
    if (!sumP && !sumO) {
      // Non-kinase pair: optional collapsed-by-default interface phosphosite overlay
      const [phP, phO] = await Promise.all([
        fetchPhosphoSites(candidateAccs(P)),
        (O && O.key !== P.key) ? fetchPhosphoSites(candidateAccs(O)) : Promise.resolve(null),
      ]);
      if (gone() || (!phP && !phO)) return ctrl;
      emitPairSites({ 0: phP ? phP.sites : [], 1: phO ? phO.sites : [] });

      const sides = [];
      if (phP) sides.push({ idx: 0, row: P, ph: phP });
      if (phO) sides.push({ idx: 1, row: O, ph: phO });

      let expanded = false;
      let activeSideIdx = -1;
      let ptmFilter = 'auto'; // 'auto' | 'near' | 'direct' | 'all'
      let selectedPos = 0;
      let showAllRows = false;
      let loadingSiteKey = '';
      const siteKinCache = new Map();
      const hydInflight = new Set();
      const hydDone = new Set();
      const OVL_RANK = { direct: 0, lir: 1, distal: 2, none: 3 };

      const loadPtmSite = async (acc, pos) => {
        const key = `${acc}:${pos}`;
        if (siteKinCache.has(key)) { renderPtm(); return; }
        loadingSiteKey = key;
        renderPtm();
        const data = await fetchSiteKinases(acc, pos);
        if (gone()) return;
        loadingSiteKey = '';
        siteKinCache.set(key, data);
        renderPtm();
      };

      const renderPtm = () => {
        if (gone()) return;
        const iface = (typeof getIface === 'function' ? getIface() : null) || [];
        const perSide = sides.map((sd) => {
          const sIf = iface[sd.idx] || null;
          const sLen = (sIf && sIf.len) || sd.row.clen || sd.row.len || Math.max(1, ...sd.ph.sites.map((x) => x.pos));
          const sSeq = (sIf && sIf.seq) || '';
          const enriched = sd.ph.sites.map((x) => ({
            ...x,
            tier: tierOf(sp.id, x.etd),
            ovl: overlapOfSite(x.pos, sIf),
            seqMismatch: !!(sSeq && sSeq[x.pos - 1] && sSeq[x.pos - 1] !== x.res),
          }));
          const nDirect = enriched.filter((x) => x.ovl.cls === 'direct').length;
          const nLir = enriched.filter((x) => x.ovl.cls === 'lir').length;
          return { ...sd, iface: sIf, len: sLen, seq: sSeq, enriched, nDirect, nLir };
        });

        const totalDirect = perSide.reduce((a, x) => a + x.nDirect, 0);
        const totalLir = perSide.reduce((a, x) => a + x.nLir, 0);
        const totalSites = perSide.reduce((a, x) => a + x.enriched.length, 0);

        if (activeSideIdx < 0 || activeSideIdx >= perSide.length) {
          let bestIdx = 0;
          perSide.forEach((x, i) => {
            const b = perSide[bestIdx];
            if ((x.nDirect - b.nDirect) || (x.nLir - b.nLir) || (x.enriched.length - b.enriched.length)) {
              if (x.nDirect > b.nDirect || (x.nDirect === b.nDirect && (x.nLir > b.nLir || (x.nLir === b.nLir && x.enriched.length > b.enriched.length)))) {
                bestIdx = i;
              }
            }
          });
          activeSideIdx = bestIdx;
        }

        const pillLabel = totalDirect > 0
          ? `AFK · ${totalDirect} near cLIR ↓`
          : totalLir > 0
            ? `AFK · ${totalLir} in LIR ↓`
            : `AFK · ${fmtInt(totalSites)} phosphosites ↓`;
        upsertJumpPill(host, {
          label: pillLabel,
          accent: totalDirect > 0 || totalLir > 0,
          title: 'Jump to AlphaFold Kinome interface phosphosites (expands panel)',
          onBeforeScroll: () => {
            if (!expanded) { expanded = true; renderPtm(); }
          },
        });

        const cur = perSide[activeSideIdx];
        if (expanded) hydrateAllSiteKinases(cur.ph.acc, siteKinCache, hydInflight, hydDone, gone, renderPtm);
        const sideDesc = perSide.map((x) => `${esc(x.row.gene)} (${fmtInt(x.enriched.length)} site${plS(x.enriched.length)}${x.nDirect ? `, ${x.nDirect} near cLIR` : x.nLir ? `, ${x.nLir} in LIR` : ''})`).join(' · ');

        if (!expanded) {
          host.innerHTML = `<div class="card-head" style="margin:0">
              <div>
                <h2>AlphaFold Kinome · Interface phosphosites${tipQ('Predicted Ser/Thr phosphorylation sites (EMBL-EBI / Google DeepMind AlphaFold Kinome, CC BY-NC 4.0) checked against this pair\'s 3D LIR/cLIR contacts.')}</h2>
                <div class="muted">${sideDesc}${totalDirect ? ` · <b>${totalDirect}</b> near 3D cLIR contact` : totalLir ? ` · <b>${totalLir}</b> inside 3D LIR` : ''}</div>
              </div>
              <button type="button" class="btn" id="afk-ptm-toggle">Show interface phosphosites ▾</button>
            </div>`;
          const tBtn = host.querySelector('#afk-ptm-toggle');
          if (tBtn) tBtn.onclick = () => { expanded = true; renderPtm(); };
          host.hidden = false;
          if (mountSections) mountSections();
          return;
        }

        const nearList = cur.enriched.filter((s) => s.ovl.cls === 'direct' || s.ovl.cls === 'lir');
        const directList = cur.enriched.filter((s) => s.ovl.cls === 'direct');
        const effFilter = ptmFilter === 'auto' ? (nearList.length ? 'near' : 'all') : ptmFilter;
        const shown = (effFilter === 'direct' ? directList : effFilter === 'near' ? nearList : cur.enriched)
          .slice()
          .sort((a, b) => ((OVL_RANK[a.ovl.cls] ?? 9) - (OVL_RANK[b.ovl.cls] ?? 9)) || (b.etd - a.etd));

        if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
        if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
        const visibleRows = showAllRows ? shown : shown.slice(0, 12);
        const selKey = selectedPos ? `${cur.ph.acc}:${selectedPos}` : '';
        const selData = selKey ? siteKinCache.get(selKey) : null;
        const isLoadingSel = selKey && loadingSiteKey === selKey;

        const sideBtns = perSide.length > 1
          ? `<div class="seg afk-dir" role="group" aria-label="Substrate chain">${perSide.map((x, i) => `<button type="button" data-pside="${i}" class="${i === activeSideIdx ? 'on' : ''}">${esc(x.row.gene)} (${x.nDirect ? `${x.nDirect} cLIR · ` : ''}${x.enriched.length})</button>`).join('')}</div>`
          : '';

        let detailHtml = '';
        if (isLoadingSel) {
          detailHtml = `<div class="afk-site-panel muted">Loading candidate Ser/Thr kinases for ${esc(cur.row.gene)} residue ${selectedPos}…</div>`;
        } else if (selData && Array.isArray(selData.kinases)) {
          detailHtml = pairAtlas.renderPanel(cur.row, selData, renderPtm);
        }

        host.innerHTML = `<div class="card-head afk-hd-stack">
            <div>
              <h2>AlphaFold Kinome · Interface phosphosites${tipQ('Predicted Ser/Thr phosphorylation sites overlaid onto this pair\'s 3D LIR/cLIR contacts. Click any site to inspect candidate kinases.')}</h2>
              <div class="muted"><b>${esc(cur.row.gene)}</b> (UniProt ${esc(cur.ph.acc)}) · ${fmtInt(cur.enriched.length)} Ser/Thr sites · ${cur.nDirect ? `<b>${cur.nDirect}</b> at/near cLIR (±5 aa)` : cur.nLir ? `<b>${cur.nLir}</b> inside 3D LIR` : 'no sites in 3D LIR/cLIR'}</div>
            </div>
            <div class="controls" style="margin:0">
              ${sideBtns}
              <div class="seg afk-flt" role="group" aria-label="Phosphosite filter">
                <button type="button" data-pf="near" class="${effFilter === 'near' ? 'on' : ''}">Near interface (${nearList.length})</button>
                <button type="button" data-pf="direct" class="${effFilter === 'direct' ? 'on' : ''}">At/near cLIR (${directList.length})</button>
                <button type="button" data-pf="all" class="${effFilter === 'all' ? 'on' : ''}">All (${cur.enriched.length})</button>
              </div>
              <button type="button" class="btn afk-hd-right" id="afk-ptm-hide" style="padding:0 10px;font-size:12.5px">Hide ▴</button>
            </div>
          </div>
          <div class="afk-svg-wrap" id="afk-pair-svg"></div>
          ${shown.length ? `<div class="tbl-wrap"><table class="pt compact" data-enh="1">
            <thead><tr><th>Site</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Candidate kinases</th></tr></thead>
            <tbody>${visibleRows.map((s) => {
              const cached = siteKinCache.get(`${cur.ph.acc}:${s.pos}`);
              const kCell = cached && Array.isArray(cached.kinases)
                ? (cached.kinases.length ? cached.kinases.slice(0, 3).map((k) => `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ') : '<span class="muted">—</span>')
                : hydDone.has(cur.ph.acc)
                  ? '<span class="muted">—</span>'
                  : '<span class="muted">Loading…</span>';
              return `<tr class="afk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" title="Click to highlight ${esc(s.res + s.pos)} and view candidate kinases">
                <td><b>${esc(s.res + s.pos)}</b>${s.seqMismatch ? ' <span class="flag" title="Residue letter mismatch with folded sequence">≠</span>' : ''}</td>
                <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
                <td>${tierPill(sp.id, s.etd, s.tier, esc)}</td>
                <td><span class="afk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
                <td class="afk-topks">${kCell}</td>
              </tr>`;
            }).join('')}</tbody>
          </table></div>${shown.length > 12 ? `<div class="pager"><button type="button" class="more" id="afk-pair-more">${showAllRows ? `Show top 12 of ${shown.length} sites` : `Show all ${shown.length} sites`}</button></div>` : ''}` : '<div class="muted" style="padding:10px 0">No Ser/Thr phosphosites near this chain\'s 3D interface. Switch to All.</div>'}
          ${detailHtml}
          <div class="afk-license">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(cur.ph.acc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

        const svgHost = host.querySelector('#afk-pair-svg');
        const sideCol = cur.idx === 0 ? '#00897B' : '#E64A19';
        const sideLight = cur.idx === 0 ? '#80CBC4' : '#FFAB91';
        renderLollipopSvg(svgHost, {
          len: cur.len,
          items: shown,
          selectedPos,
          mode: 'ptm',
          lirRanges: cur.iface ? toRanges(cur.iface.lir) : [],
          clirRanges: cur.iface ? toRanges(cur.iface.clir) : [],
          queryCol: sideCol,
          queryLight: sideLight,
          spId: sp.id,
          esc,
          onHover: (pos) => onHoverRes && onHoverRes(pos ? cur.idx : -1, pos),
          onClick: (pos) => {
            selectedPos = pos;
            if (onSelectRes) onSelectRes(cur.idx, pos);
            loadPtmSite(cur.ph.acc, pos);
          },
        });

        host.querySelectorAll('[data-pside]').forEach((b) => {
          b.onclick = () => { activeSideIdx = +b.dataset.pside; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; renderPtm(); };
        });
        host.querySelectorAll('[data-pf]').forEach((b) => {
          b.onclick = () => { ptmFilter = b.dataset.pf; showAllRows = false; renderPtm(); };
        });
        const hideBtn = host.querySelector('#afk-ptm-hide');
        if (hideBtn) hideBtn.onclick = () => { expanded = false; renderPtm(); };
        const moreBtn = host.querySelector('#afk-pair-more');
        if (moreBtn) moreBtn.onclick = () => { showAllRows = !showAllRows; renderPtm(); };
        host.querySelectorAll('.afk-row').forEach((tr) => {
          const pos = +tr.dataset.pos;
          tr.onmouseenter = () => onHoverRes && onHoverRes(cur.idx, pos);
          tr.onmouseleave = () => onHoverRes && onHoverRes(-1, 0);
          tr.onclick = () => {
            selectedPos = pos;
            if (onSelectRes) onSelectRes(cur.idx, pos);
            loadPtmSite(cur.ph.acc, pos);
          };
        });
        host.hidden = false;
        if (mountSections) mountSections();
      };

      ctrl.refresh = renderPtm;
      renderPtm();
      return ctrl;
    }

    // Build available direction(s): { id, kinRow, kinIdx, kinSum, subRow, subIdx }
    const dirs = [];
    if (sumP && O && O.key !== P.key) dirs.push({ id: 'AB', kinRow: P, kinIdx: 0, kinSum: sumP, subRow: O, subIdx: 1 });
    if (sumO && O && O.key !== P.key) dirs.push({ id: 'BA', kinRow: O, kinIdx: 1, kinSum: sumO, subRow: P, subIdx: 0 });
    if (sumP && (!O || O.key === P.key)) dirs.push({ id: 'AA', kinRow: P, kinIdx: 0, kinSum: sumP, subRow: P, subIdx: 0 });

    const resolvedDirs = (await Promise.all(dirs.map(async (d) => {
      const ph = await fetchPhosphoSites(candidateAccs(d.subRow));
      if (!ph) return null;
      const ann = await fetchSubstrateAnnotations(ph.acc);
      if (!ann || !Array.isArray(ann.results) || !ann.results.length) return null;
      const kinAcc = d.kinSum.kinase_accession;
      const sites = ann.results.map((s) => {
        const sorted = (s.kinases || []).slice().sort((a, b) => (b.score || 0) - (a.score || 0));
        const rIdx = sorted.findIndex((k) => k.kinase_accession === kinAcc);
        const kHit = rIdx >= 0 ? sorted[rIdx] : null;
        return {
          pos: +s.unp_residue_number,
          res: s.unp_residue_name || '',
          etd: Number(s.site_prediction_confidence),
          tier: s.confidence_classification || tierOf(sp.id, s.site_prediction_confidence),
          prob: kHit ? Number(kHit.score) : 0,
          rank: rIdx >= 0 ? rIdx + 1 : sorted.length + 1,
          totalKinases: sorted.length || AFK_SPECIES[sp.id].totalKinases,
          top3: sorted.slice(0, 3),
          kinases: sorted,
        };
      });
      return { ...d, subAcc: ph.acc, sites };
    }))).filter(Boolean);

    const coveredSubIdx = new Set(resolvedDirs.map((d) => d.subIdx));
    const kinChains = [];
    if (sumP && !coveredSubIdx.has(0)) kinChains.push({ idx: 0, row: P, sum: sumP });
    if (sumO && O && O.key !== P.key && !coveredSubIdx.has(1)) kinChains.push({ idx: 1, row: O, sum: sumO });
    const extraKinPh = (await Promise.all(kinChains.map(async (kc) => {
      const ph = await fetchPhosphoSites(candidateAccs(kc.row));
      if (!ph || !ph.sites || !ph.sites.length) return null;
      return { kind: 'ptm', id: 'PTM_' + kc.idx, subIdx: kc.idx, subRow: kc.row, kinSum: kc.sum, subAcc: ph.acc, ph };
    }))).filter(Boolean);

    const views = [
      ...resolvedDirs.map((d) => ({ kind: 'ks', ...d })),
      ...extraKinPh,
    ];
    if (gone() || !views.length) return ctrl;
    {
      const byIdx = {};
      for (const v of views) {
        if (!byIdx[v.subIdx]) byIdx[v.subIdx] = v.kind === 'ks' ? v.sites : v.ph.sites;
      }
      emitPairSites(byIdx);
    }

    let activeViewIdx = 0;
    let filterMode = 'auto'; // 'auto' | 'actionable' | 'top10' | 'all'
    let ptmFilter = 'auto'; // 'auto' | 'near' | 'direct' | 'all'
    let selectedPos = 0;
    let showAllRows = false;
    let loadingSiteKey = '';
    const siteKinCache = new Map();
    const hydInflight = new Set();
    const hydDone = new Set();
    const OVL_RANK = { direct: 0, lir: 1, distal: 2, none: 3 };

    const loadKinOwnSite = async (acc, pos) => {
      const key = `${acc}:${pos}`;
      if (siteKinCache.has(key)) { render(); return; }
      loadingSiteKey = key;
      render();
      const data = await fetchSiteKinases(acc, pos);
      if (gone()) return;
      loadingSiteKey = '';
      siteKinCache.set(key, data);
      render();
    };

    const render = () => {
      if (gone()) return;
      const iface = (typeof getIface === 'function' ? getIface() : null) || [];
      const curView = views[activeViewIdx] || views[0];

      // Summarize direct cLIR counts across all views for switcher badges + header pill
      const viewMeta = views.map((v) => {
        const sIf = iface[v.subIdx] || null;
        const sSeq = (sIf && sIf.seq) || '';
        if (v.kind === 'ks') {
          const enr = v.sites.map((s) => ({
            ...s,
            ovl: overlapOfSite(s.pos, sIf),
            seqMismatch: !!(sSeq && sSeq[s.pos - 1] && sSeq[s.pos - 1] !== s.res),
          }));
          const act = enr.filter((s) => isActionableSite(sp.id, s.etd, s.prob) && s.rank <= 25);
          const nDir = act.filter((s) => s.ovl.cls === 'direct').length;
          return { v, enr, act, nDir, lbl: `${v.kinRow.gene} → ${v.subRow.gene} (${enr.length})` };
        }
        const enr = v.ph.sites.map((x) => ({
          ...x,
          tier: tierOf(sp.id, x.etd),
          ovl: overlapOfSite(x.pos, sIf),
          seqMismatch: !!(sSeq && sSeq[x.pos - 1] && sSeq[x.pos - 1] !== x.res),
        }));
        const nDir = enr.filter((x) => x.ovl.cls === 'direct').length;
        return { v, enr, nDir, lbl: `${v.subRow.gene} sites (${nDir ? `${nDir} cLIR · ` : ''}${enr.length})` };
      });
      const totalDirectAll = viewMeta.reduce((a, m) => a + m.nDir, 0);

      const dirBtns = views.length > 1
        ? `<div class="seg afk-dir" role="group" aria-label="Kinase direction or chain phosphosites">${viewMeta.map((m, i) => `<button type="button" data-dir="${i}" class="${i === activeViewIdx ? 'on' : ''}">${esc(m.lbl)}</button>`).join('')}</div>`
        : '';

      if (curView.kind === 'ptm') {
        hydrateAllSiteKinases(curView.subAcc, siteKinCache, hydInflight, hydDone, gone, render);
        const meta = viewMeta[activeViewIdx];
        const subSide = iface[curView.subIdx] || null;
        const subLen = (subSide && subSide.len) || curView.subRow.clen || curView.subRow.len || Math.max(1, ...meta.enr.map((x) => x.pos));
        const nearList = meta.enr.filter((s) => s.ovl.cls === 'direct' || s.ovl.cls === 'lir');
        const directList = meta.enr.filter((s) => s.ovl.cls === 'direct');
        const effFilter = ptmFilter === 'auto' ? (nearList.length ? 'near' : 'all') : ptmFilter;
        const shown = (effFilter === 'direct' ? directList : effFilter === 'near' ? nearList : meta.enr)
          .slice()
          .sort((a, b) => ((OVL_RANK[a.ovl.cls] ?? 9) - (OVL_RANK[b.ovl.cls] ?? 9)) || (b.etd - a.etd));

        if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
        if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
        const visibleRows = showAllRows ? shown : shown.slice(0, 12);
        const nLir = meta.enr.filter((s) => s.ovl.cls === 'lir').length;
        const selKey = selectedPos ? `${curView.subAcc}:${selectedPos}` : '';
        const selData = selKey ? siteKinCache.get(selKey) : null;
        const isLoadingSel = selKey && loadingSiteKey === selKey;

        let detailHtml = '';
        if (isLoadingSel) {
          detailHtml = `<div class="afk-site-panel muted">Loading candidate upstream kinases for ${esc(curView.subRow.gene)} residue ${selectedPos}…</div>`;
        } else if (selData && Array.isArray(selData.kinases)) {
          detailHtml = pairAtlas.renderPanel(curView.subRow, selData, render);
        }

        host.innerHTML = `<div class="card-head afk-hd-stack">
            <div>
              <h2>AlphaFold Kinome · Phosphosites${tipQ('Predicted Ser/Thr phosphorylation sites on this kinase chain itself, overlaid onto its LIVIA 3D LIR/cLIR contacts.')}</h2>
              <div class="muted"><b>${esc(curView.subRow.gene)}</b> <span class="afk-tag">${esc(curView.kinSum.kinase_group || 'Ser/Thr')} kinase</span> (UniProt ${esc(curView.subAcc)}) · ${fmtInt(meta.enr.length)} Ser/Thr sites on itself · ${directList.length ? `<b>${directList.length}</b> at/near cLIR (±5 aa)` : nLir ? `<b>${nLir}</b> inside 3D LIR` : 'no sites in 3D LIR/cLIR'}</div>
            </div>
            <div class="controls" style="margin:0">
              ${dirBtns}
              <div class="seg afk-flt" role="group" aria-label="Phosphosite filter">
                <button type="button" data-pf="near" class="${effFilter === 'near' ? 'on' : ''}">Near interface (${nearList.length})</button>
                <button type="button" data-pf="direct" class="${effFilter === 'direct' ? 'on' : ''}">At/near cLIR (${directList.length})</button>
                <button type="button" data-pf="all" class="${effFilter === 'all' ? 'on' : ''}">All (${meta.enr.length})</button>
              </div>
            </div>
          </div>
          <div class="afk-svg-wrap" id="afk-pair-svg"></div>
          ${shown.length ? `<div class="tbl-wrap"><table class="pt compact" data-enh="1">
            <thead><tr><th>Site</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Candidate upstream kinases</th></tr></thead>
            <tbody>${visibleRows.map((s) => {
              const cached = siteKinCache.get(`${curView.subAcc}:${s.pos}`);
              const kCell = cached && Array.isArray(cached.kinases)
                ? (cached.kinases.length ? cached.kinases.slice(0, 3).map((k) => `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ') : '<span class="muted">—</span>')
                : hydDone.has(curView.subAcc)
                  ? '<span class="muted">—</span>'
                  : '<span class="muted">Loading…</span>';
              return `<tr class="afk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" title="Click to highlight ${esc(s.res + s.pos)} and inspect upstream kinases">
                <td><b>${esc(s.res + s.pos)}</b>${s.seqMismatch ? ' <span class="flag" title="Residue letter mismatch with folded sequence">≠</span>' : ''}</td>
                <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
                <td>${tierPill(sp.id, s.etd, s.tier, esc)}</td>
                <td><span class="afk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
                <td class="afk-topks">${kCell}</td>
              </tr>`;
            }).join('')}</tbody>
          </table></div>${shown.length > 12 ? `<div class="pager"><button type="button" class="more" id="afk-pair-more">${showAllRows ? `Show top 12 of ${shown.length} sites` : `Show all ${shown.length} sites`}</button></div>` : ''}` : '<div class="muted" style="padding:10px 0">No Ser/Thr phosphosites near this chain\'s 3D interface. Switch to All.</div>'}
          ${detailHtml}
          <div class="afk-license">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(curView.subAcc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

        const svgHost = host.querySelector('#afk-pair-svg');
        const sideCol = curView.subIdx === 0 ? '#00897B' : '#E64A19';
        const sideLight = curView.subIdx === 0 ? '#80CBC4' : '#FFAB91';
        renderLollipopSvg(svgHost, {
          len: subLen,
          items: shown,
          selectedPos,
          mode: 'ptm',
          lirRanges: subSide ? toRanges(subSide.lir) : [],
          clirRanges: subSide ? toRanges(subSide.clir) : [],
          queryCol: sideCol,
          queryLight: sideLight,
          spId: sp.id,
          esc,
          onHover: (pos) => onHoverRes && onHoverRes(pos ? curView.subIdx : -1, pos),
          onClick: (pos) => {
            selectedPos = pos;
            if (onSelectRes) onSelectRes(curView.subIdx, pos);
            loadKinOwnSite(curView.subAcc, pos);
          },
        });
        host.querySelectorAll('[data-dir]').forEach((b) => {
          b.onclick = () => { activeViewIdx = +b.dataset.dir; filterMode = 'auto'; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; render(); };
        });
        host.querySelectorAll('[data-pf]').forEach((b) => {
          b.onclick = () => { ptmFilter = b.dataset.pf; showAllRows = false; render(); };
        });
        const moreBtn = host.querySelector('#afk-pair-more');
        if (moreBtn) moreBtn.onclick = () => { showAllRows = !showAllRows; render(); };
        host.querySelectorAll('.afk-row').forEach((tr) => {
          const pos = +tr.dataset.pos;
          tr.onmouseenter = () => onHoverRes && onHoverRes(curView.subIdx, pos);
          tr.onmouseleave = () => onHoverRes && onHoverRes(-1, 0);
          tr.onclick = () => {
            selectedPos = pos;
            if (onSelectRes) onSelectRes(curView.subIdx, pos);
            loadKinOwnSite(curView.subAcc, pos);
          };
        });
        host.hidden = false;
        if (mountSections) mountSections();
        upsertJumpPill(host, {
          label: totalDirectAll > 0 ? `AFK · ${totalDirectAll} near cLIR ↓` : `AFK · ${fmtInt(meta.enr.length)} sites ↓`,
          accent: totalDirectAll > 0,
          title: 'Jump to AlphaFold Kinome predictions',
        });
        return;
      }

      const d = curView;
      const kinSide = iface[d.kinIdx] || null;
      const subSide = iface[d.subIdx] || null;
      const subLen = (subSide && subSide.len) || d.subRow.clen || d.subRow.len || Math.max(1, ...d.sites.map((s) => s.pos));
      const subSeq = (subSide && subSide.seq) || '';
      const kinSeq = (kinSide && kinSide.seq) || '';

      const enriched = d.sites.map((s) => ({
        ...s,
        ovl: overlapOfSite(s.pos, subSide),
        seqMismatch: !!(subSeq && subSeq[s.pos - 1] && subSeq[s.pos - 1] !== s.res),
      }));

      const actionable = enriched.filter((s) => isActionableSite(sp.id, s.etd, s.prob) && s.rank <= 25);
      const top10 = enriched.filter((s) => s.rank <= 10);
      const effMode = filterMode === 'auto' ? (actionable.length ? 'actionable' : top10.length ? 'top10' : 'all') : filterMode;
      const shown = (effMode === 'actionable' ? actionable : effMode === 'top10' ? top10 : enriched)
        .slice()
        .sort((a, b) => (b.prob - a.prob) || (a.rank - b.rank) || (b.etd - a.etd));

      if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
      if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
      const visibleRows = showAllRows ? shown : shown.slice(0, 12);
      const nDirect = shown.filter((s) => s.ovl.cls === 'direct').length;
      const nMismatch = shown.filter((s) => s.seqMismatch).length;
      const bestSite = enriched.reduce((best, s) => (!best || s.prob > best.prob ? s : best), null);
      const emptyAutoNote = (actionable.length === 0 && effMode === 'all')
        ? `<div class="note" style="margin:6px 0 8px">No actionable or top-10 ranked sites for ${esc(d.kinRow.gene)} → ${esc(d.subRow.gene)} (max AFK P = ${bestSite ? bestSite.prob.toFixed(2) : '0.00'}, best rank #${bestSite ? bestSite.rank : '—'} / ${bestSite ? bestSite.totalKinases : ''}); showing all ${d.sites.length} ${esc(d.subRow.gene)} sites.</div>`
        : '';

      const selKsSite = selectedPos ? shown.find((s) => s.pos === selectedPos) : null;
      const ksDetailHtml = (selKsSite && Array.isArray(selKsSite.kinases))
        ? pairAtlas.renderPanel(d.subRow, {
            unp_residue_name: selKsSite.res,
            unp_residue_number: selKsSite.pos,
            site_prediction_confidence: selKsSite.etd,
            confidence_classification: selKsSite.tier,
            kinases: selKsSite.kinases,
          }, render)
        : '';

      host.innerHTML = `<div class="card-head afk-hd-stack">
          <div>
            <h2>AlphaFold Kinome · Phosphosites${tipQ('Predicted Ser/Thr kinase-substrate probabilities P(k,s) and site-level trust ETD@10 from Google DeepMind & EMBL-EBI AlphaFold Kinome (Basu et al. 2026), overlaid on this pair\'s LIVIA 3D LIR/cLIR interface.')}</h2>
            <div class="muted">${esc(d.kinRow.gene)} <span class="afk-tag">${esc(d.kinSum.kinase_group || 'Ser/Thr')} kinase</span> → <b>${esc(d.subRow.gene)}</b> (UniProt ${esc(d.subAcc)}) · ${fmtInt(d.sites.length)} Ser/Thr sites · ${nDirect ? `<b>${nDirect}</b> at/near cLIR (±5 aa)` : 'no displayed site within 5 aa in sequence of cLIR'}</div>
          </div>
          <div class="controls" style="margin:0">
            ${dirBtns}
            <div class="seg afk-flt" role="group" aria-label="Phosphosite filter">
              <button type="button" data-f="actionable" class="${effMode === 'actionable' ? 'on' : ''}" title="Sites passing ETD low cutoff or P >= 0.25 within top-25 rank">Actionable (${actionable.length})</button>
              <button type="button" data-f="top10" class="${effMode === 'top10' ? 'on' : ''}">Top-10 rank (${top10.length})</button>
              <button type="button" data-f="all" class="${effMode === 'all' ? 'on' : ''}">All (${d.sites.length})</button>
            </div>
            ${kinSeq && subSeq ? `<button type="button" class="btn afk-hd-right" id="afk-dl-af3" style="padding:0 10px;font-size:12.5px" title="Download an AlphaFold 3 Server JSON for ${esc(d.kinRow.gene)} + ${esc(d.subRow.gene)} with catalytic ADP and 2 Mg²⁺ cofactors">↓ AF3 JSON (ADP+Mg²⁺)</button>` : ''}
          </div>
        </div>
        ${emptyAutoNote}
        ${nMismatch ? `<div class="note" style="margin:6px 0 8px">${nMismatch} site residue letter${plS(nMismatch)} differ from the folded construct sequence; verify numbering against UniProt ${esc(d.subAcc)}.</div>` : ''}
        <div class="afk-svg-wrap" id="afk-pair-svg"></div>
        ${shown.length ? `<div class="tbl-wrap"><table class="pt compact" data-enh="1">
          <thead><tr><th>Site</th><th class="n">AFK P(${esc(d.kinRow.gene)})</th><th class="c">Kinase rank</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Top predicted kinases at site</th></tr></thead>
          <tbody>${visibleRows.map((s) => `<tr class="afk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" title="Click to highlight ${esc(s.res + s.pos)} and inspect candidate kinases / LIVIA Atlas iLIS">
            <td><b>${esc(s.res + s.pos)}</b>${s.seqMismatch ? ' <span class="flag" title="Residue letter mismatch with folded sequence">≠</span>' : ''}</td>
            <td class="n"><span class="band" style="${probStyle(s.prob)}">${s.prob.toFixed(2)}</span></td>
            <td class="c">#${s.rank} / ${s.totalKinases}</td>
            <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
            <td>${tierPill(sp.id, s.etd, s.tier, esc)}</td>
            <td><span class="afk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
            <td class="afk-topks">${s.top3.map((k) => k.kinase_accession === d.kinSum.kinase_accession ? `<b>${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})</b>` : `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ')}</td>
          </tr>`).join('')}</tbody>
        </table></div>${shown.length > 12 ? `<div class="pager"><button type="button" class="more" id="afk-pair-more">${showAllRows ? `Show top 12 of ${shown.length} sites` : `Show all ${shown.length} sites`}</button></div>` : ''}` : `<div class="muted" style="padding:10px 0">No sites match this filter. Try switching to All (${d.sites.length}).</div>`}
        ${ksDetailHtml}
        <div class="afk-license">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(d.subAcc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

      const svgHost = host.querySelector('#afk-pair-svg');
      const sideCol = d.subIdx === 0 ? '#00897B' : '#E64A19';
      const sideLight = d.subIdx === 0 ? '#80CBC4' : '#FFAB91';
      renderLollipopSvg(svgHost, {
        len: subLen,
        items: shown,
        selectedPos,
        mode: 'pair',
        lirRanges: subSide ? toRanges(subSide.lir) : [],
        clirRanges: subSide ? toRanges(subSide.clir) : [],
        queryCol: sideCol,
        queryLight: sideLight,
        spId: sp.id,
        esc,
        onHover: (pos) => onHoverRes && onHoverRes(pos ? d.subIdx : -1, pos),
        onClick: (pos) => {
          selectedPos = selectedPos === pos ? 0 : pos;
          render();
          if (selectedPos && onSelectRes) onSelectRes(d.subIdx, pos);
        },
      });

      host.querySelectorAll('[data-dir]').forEach((b) => {
        b.onclick = () => { activeViewIdx = +b.dataset.dir; filterMode = 'auto'; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; render(); };
      });
      host.querySelectorAll('[data-f]').forEach((b) => {
        b.onclick = () => { filterMode = b.dataset.f; showAllRows = false; render(); };
      });
      const moreBtn = host.querySelector('#afk-pair-more');
      if (moreBtn) {
        moreBtn.onclick = () => { showAllRows = !showAllRows; render(); };
      }
      host.querySelectorAll('.afk-row').forEach((tr) => {
        const pos = +tr.dataset.pos;
        tr.onmouseenter = () => onHoverRes && onHoverRes(d.subIdx, pos);
        tr.onmouseleave = () => onHoverRes && onHoverRes(-1, 0);
        tr.onclick = () => {
          selectedPos = pos;
          render();
          if (onSelectRes) onSelectRes(d.subIdx, pos);
        };
      });
      const dlBtn = host.querySelector('#afk-dl-af3');
      if (dlBtn) {
        dlBtn.onclick = () => {
          const json = buildAf3Json(d.kinRow.gene, kinSeq, d.subRow.gene, subSeq);
          const u = URL.createObjectURL(new Blob([json], { type: 'application/json' }));
          const a = document.createElement('a');
          a.href = u;
          a.download = `afk_${d.kinRow.gene}_${d.subRow.gene}_af3.json`.replace(/[^\w.-]+/g, '_');
          a.click();
          setTimeout(() => URL.revokeObjectURL(u), 3000);
        };
      }
      host.hidden = false;
      if (mountSections) mountSections();
      upsertJumpPill(host, {
        label: totalDirectAll > 0
          ? `AFK · ${totalDirectAll} near cLIR ↓`
          : actionable.length > 0
            ? `AFK · ${actionable.length} phosphosites ↓`
            : `AFK · 0 actionable / ${d.sites.length} sites ↓`,
        accent: totalDirectAll > 0,
        title: `Jump to AlphaFold Kinome predictions (${d.kinRow.gene} → ${d.subRow.gene})`,
      });
    };

    ctrl.refresh = render;
    render();
    return ctrl;
  }

  function plS(n) { return n === 1 ? '' : 's'; }

  // ── Mount B: Protein Page Card (Substrate & Ser/Thr Kinase Views) ──
  async function mountProteinCard(host, ctx) {
    const ctrl = { refreshClusters() {} };
    if (!host || !ctx || !supportsSpecies(ctx.sp.id)) return ctrl;
    const {
      sp, P, B, getSitesOf, getSeq, onSelectRes, onHoverRes, onSites,
      esc, fmtInt, bandOf, bandLabel, BAND_TXT, BAND_W, tipQ, onReady, gone,
    } = ctx;

    const accs = candidateAccs(P);
    const [subData, kinSum] = await Promise.all([
      fetchPhosphoSites(accs),
      fetchKinaseSummary(accs),
    ]);
    if (gone()) return ctrl;
    if (!subData && !kinSum) return ctrl;

    if (subData && subData.sites.length && typeof onSites === 'function') {
      onSites(subData.sites.map((s) => {
        const t = tierOf(sp.id, s.etd);
        return { pos: s.pos, res: s.res, etd: s.etd, tier: t, label: TIER_LBL[t] || t, col: TIER_COL[t] || '#526277' };
      }));
    }

    const partnerLookup = buildPartnerAccLookup(sp, B);
    let activeTab = kinSum ? 'kinase' : 'substrate';
    let subFilter = 'all'; // 'all' | 'high' | 'med' | 'clip'
    let selectedPos = (subData && subData.sites.length)
      ? subData.sites.slice().sort((a, b) => (b.etd - a.etd))[0].pos
      : 0;
    let inspectedSite = null;
    let loadingSite = false;

    let kinSubs = [];
    let kinTotal = 0;
    let kinLoading = false;
    let kinLoadedAll = false;
    let kinFilterText = '';
    let kinFilterBand = 'all'; // 'all' | 'pass' | 'low'

    const loadSiteDetail = async (pos) => {
      if (!subData || !pos) return;
      loadingSite = true;
      render();
      const d = await fetchSiteKinases(subData.acc, pos);
      if (gone()) return;
      inspectedSite = d;
      loadingSite = false;
      render();
    };

    const loadKinasePage = async (offset = 0) => {
      if (!kinSum || kinLoading) return;
      kinLoading = true;
      render();
      const d = await fetchKinaseSubstrates(kinSum.acc, { rank: 10, limit: 50, offset });
      if (gone()) return;
      if (d && Array.isArray(d.results)) {
        kinTotal = d.total || 0;
        const seen = new Set(kinSubs.map((x) => x.substrate_accession));
        for (const r of d.results) if (!seen.has(r.substrate_accession)) kinSubs.push(r);
        if (d.results.length < 50 || kinSubs.length >= kinTotal) kinLoadedAll = true;
      } else {
        kinLoadedAll = true;
      }
      kinLoading = false;
      render();
    };

    const inClipSite = (pos) => {
      const sts = (typeof getSitesOf === 'function' ? getSitesOf() : null) || [];
      for (const st of sts) {
        if ((st.foot || []).some((r) => Math.abs(r - pos) <= 5)) return st.c;
      }
      return 0;
    };

    const render = () => {
      if (gone()) return;
      const tabsHtml = (subData && kinSum)
        ? `<div class="seg afk-tabs" role="tablist">
            <button type="button" data-tab="kinase" class="${activeTab === 'kinase' ? 'on' : ''}">As Ser/Thr kinase (${kinTotal ? fmtInt(kinTotal) : 'top-10'} substrates)</button>
            <button type="button" data-tab="substrate" class="${activeTab === 'substrate' ? 'on' : ''}">As substrate (${fmtInt(subData.count)} site${plS(subData.count)})</button>
          </div>`
        : '';

      let bodyHtml = '';
      if (activeTab === 'substrate' && subData) {
        const len = P.clen || P.len || (typeof getSeq === 'function' && (getSeq() || '').length) || Math.max(1, ...subData.sites.map((s) => s.pos));
        const cuts = AFK_SPECIES[sp.id].cuts;
        const enriched = subData.sites.map((s) => ({
          ...s,
          tier: tierOf(sp.id, s.etd),
          clipC: inClipSite(s.pos),
        }));
        const hiList = enriched.filter((s) => s.etd >= cuts[2]);
        const medList = enriched.filter((s) => s.etd >= cuts[1]);
        const clipList = enriched.filter((s) => s.clipC > 0);
        const shown = subFilter === 'high' ? hiList : subFilter === 'med' ? medList : subFilter === 'clip' ? clipList : enriched;
        const sitesArr = (typeof getSitesOf === 'function' ? getSitesOf() : null) || [];

        let panelHtml = '';
        if (loadingSite) {
          panelHtml = `<div class="afk-site-panel muted">Loading candidate kinases for site ${selectedPos}…</div>`;
        } else if (inspectedSite && Array.isArray(inspectedSite.kinases)) {
          const top10 = inspectedSite.kinases.slice(0, 10);
          panelHtml = `<div class="afk-site-panel">
            <div class="afk-site-hd">
              <b>${esc(inspectedSite.unp_residue_name + inspectedSite.unp_residue_number)}</b>
              <span>ETD@10 = <b>${Number(inspectedSite.site_prediction_confidence).toFixed(2)}</b></span>
              ${tierPill(sp.id, inspectedSite.site_prediction_confidence, inspectedSite.confidence_classification, esc)}
              <span class="muted">· Top 10 candidate ${esc(sp.reg.label)} Ser/Thr kinases (out of ${inspectedSite.kinases.length})</span>
            </div>
            <div class="tbl-wrap"><table class="pt compact" data-enh="1">
              <thead><tr><th class="c">Rank</th><th>Kinase</th><th>Group / Family</th><th class="n">AFK P(k,s)</th><th class="n">iLIS</th><th>LIVIA Atlas</th></tr></thead>
              <tbody>${top10.map((k, idx) => {
                const hit = partnerLookup.get(k.kinase_accession);
                const pt = hit && hit.partner;
                const b = pt ? bandOf(pt.best) : -1;
                const ilisCell = pt
                  ? `<b style="color:${BAND_TXT[b]};font-weight:${BAND_W[b]}">${pt.best.toFixed(3)}</b> <span class="band b${b}">${bandLabel[b]}</span>`
                  : `<span class="muted">${hit ? 'Not folded' : 'Not in Atlas'}</span>`;
                const linkCell = hit
                  ? `<a href="#/${sp.id}/${P.key}/${hit.row.key}">${pt ? 'Open pair →' : esc(hit.row.gene)}</a>`
                  : '<span class="muted">—</span>';
                return `<tr>
                  <td class="c">#${idx + 1}</td>
                  <td><b>${esc(k.kinase_name || k.kinase_accession)}</b> <span class="muted">${esc(k.kinase_accession)}</span></td>
                  <td class="muted">${esc([k.kinase_group, k.kinase_family].filter(Boolean).join(' / '))}</td>
                  <td class="n"><span class="band" style="${probStyle(k.score)}">${Number(k.score).toFixed(2)}</span></td>
                  <td class="n">${ilisCell}</td>
                  <td>${linkCell}</td>
                </tr>`;
              }).join('')}</tbody>
            </table></div>
          </div>`;
        }

        bodyHtml = `<div class="controls" style="margin:6px 0 8px">
            <span class="muted">UniProt ${esc(subData.acc)} · ${fmtInt(subData.count)} Ser/Thr phosphosite${plS(subData.count)}${sitesArr.length ? ` · ${clipList.length} near cLIP binding sites` : ''}</span>
            <div class="seg" role="group" aria-label="Filter substrate phosphosites">
              <button type="button" data-sf="all" class="${subFilter === 'all' ? 'on' : ''}">All (${enriched.length})</button>
              <button type="button" data-sf="high" class="${subFilter === 'high' ? 'on' : ''}">High+ (${hiList.length})</button>
              <button type="button" data-sf="med" class="${subFilter === 'med' ? 'on' : ''}">Medium+ (${medList.length})</button>
              ${sitesArr.length ? `<button type="button" data-sf="clip" class="${subFilter === 'clip' ? 'on' : ''}">In cLIP site (${clipList.length})</button>` : ''}
            </div>
          </div>
          <div class="afk-svg-wrap" id="afk-prot-svg"></div>
          ${panelHtml}`;
      } else if (activeTab === 'kinase' && kinSum) {
        const rows = kinSubs.map((r) => {
          const sites = (r.sites || []).slice().sort((a, b) => (b.kinase_score || 0) - (a.kinase_score || 0));
          const topS = sites[0] || { residue: '', residue_number: '', kinase_score: 0, site_prediction_confidence: 0, confidence_classification: 'very low' };
          const hit = partnerLookup.get(r.substrate_accession);
          const pt = hit && hit.partner;
          return { raw: r, sites, topS, hit, pt };
        });
        const filtered = rows.filter((x) => {
          if (kinFilterBand === 'pass' && !(x.pt && x.pt.best >= 0.223)) return false;
          if (kinFilterBand === 'low' && !(x.pt && x.pt.best < 0.223)) return false;
          if (kinFilterText) {
            const q = kinFilterText.toLowerCase();
            const g = x.hit ? x.hit.row.gene : '';
            const hay = `${g} ${x.raw.substrate_accession} ${x.raw.substrate_description || ''}`.toLowerCase();
            if (!hay.includes(q)) return false;
          }
          return true;
        });

        bodyHtml = `<div class="controls" style="margin:6px 0 8px">
            <span class="afk-tag">${esc(kinSum.kinase_group || 'Ser/Thr')} / ${esc(kinSum.kinase_family || 'Kinase')}</span>
            <span class="muted">${kinTotal ? `${fmtInt(kinTotal)} predicted substrates with top-10 ranked sites (showing ${kinSubs.length})` : 'Loading top substrates…'}</span>
            <div class="seg" role="group" aria-label="Overlap filter" style="margin-left:auto">
              <button type="button" data-kf="all" class="${kinFilterBand === 'all' ? 'on' : ''}">All (${rows.length})</button>
              <button type="button" data-kf="pass" class="${kinFilterBand === 'pass' ? 'on' : ''}">In Atlas ≥0.223 (${rows.filter((x) => x.pt && x.pt.best >= 0.223).length})</button>
              <button type="button" data-kf="low" class="${kinFilterBand === 'low' ? 'on' : ''}">Folded &lt;0.223 (${rows.filter((x) => x.pt && x.pt.best < 0.223).length})</button>
            </div>
            <input type="search" id="afk-k-q" placeholder="Filter substrates" value="${esc(kinFilterText)}" style="width:155px">
          </div>
          ${kinLoading && !rows.length ? '<div class="muted" style="padding:10px 0">Loading predicted substrates from AlphaFold Kinome…</div>' : ''}
          ${filtered.length ? `<div class="tbl-wrap"><table class="pt compact" data-enh="1">
            <thead><tr><th>Substrate</th><th>Best site</th><th class="n">Max AFK P</th><th class="n">ETD@10</th><th>Trust tier</th><th class="c">Top-10 sites</th><th class="n">LIVIA Atlas iLIS</th><th>Pair</th></tr></thead>
            <tbody>${filtered.map(({ raw, sites, topS, hit, pt }) => {
              const b = pt ? bandOf(pt.best) : -1;
              const subName = hit ? `<a href="#/${sp.id}/${hit.row.key}"><b>${esc(hit.row.gene)}</b></a>` : `<b>${esc(raw.substrate_accession)}</b>`;
              const desc = raw.substrate_description ? `<div class="muted afk-desc">${esc(raw.substrate_description)}</div>` : '';
              const ilisCell = pt
                ? `<b style="color:${BAND_TXT[b]};font-weight:${BAND_W[b]}">${pt.best.toFixed(3)}</b> <span class="band b${b}">${bandLabel[b]}</span>`
                : `<span class="muted">${hit ? 'Not folded' : 'Not in Atlas'}</span>`;
              const pairCell = pt
                ? `<a href="#/${sp.id}/${P.key}/${hit.row.key}">Pair →</a>`
                : `<a href="https://alphafold.ebi.ac.uk/entry/${esc(raw.substrate_accession)}" target="_blank" rel="noopener">AFDB ↗</a>`;
              const siteTip = sites.slice(0, 8).map((s) => `${s.residue}${s.residue_number} (${Number(s.kinase_score).toFixed(2)})`).join(', ');
              return `<tr>
                <td>${subName}${desc}</td>
                <td><b>${esc(topS.residue + topS.residue_number)}</b></td>
                <td class="n"><span class="band" style="${probStyle(topS.kinase_score)}">${Number(topS.kinase_score).toFixed(2)}</span></td>
                <td class="n">${Number(topS.site_prediction_confidence).toFixed(2)}</td>
                <td>${tierPill(sp.id, topS.site_prediction_confidence, topS.confidence_classification, esc)}</td>
                <td class="c" title="${esc(siteTip)}">${sites.length}</td>
                <td class="n">${ilisCell}</td>
                <td>${pairCell}</td>
              </tr>`;
            }).join('')}</tbody>
          </table></div>` : (!kinLoading ? '<div class="muted" style="padding:10px 0">No loaded substrates match this filter.</div>' : '')}
          ${!kinLoadedAll && rows.length ? `<div class="pager"><button type="button" class="more" id="afk-more" ${kinLoading ? 'disabled' : ''}>${kinLoading ? 'Loading…' : `Load 50 more substrates (${rows.length} / ${fmtInt(kinTotal)})`}</button></div>` : ''}`;
      }

      host.innerHTML = `<div class="card-head">
          <div>
            <h2>AlphaFold Kinome · Phosphosites${tipQ('Live Ser/Thr phosphorylation annotations from EMBL-EBI AlphaFold Kinome (Basu et al. 2026), cross-referenced with LIVIA Atlas iLIS scores and cLIP binding sites.')}</h2>
            <div class="muted">${esc(P.gene)} · Ser/Thr phosphorylation predictions &amp; LIVIA overlap</div>
          </div>
          ${tabsHtml}
        </div>
        ${bodyHtml}
        <div class="afk-license">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc((subData && subData.acc) || (kinSum && kinSum.acc) || P.acc || P.key)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

      host.querySelectorAll('[data-tab]').forEach((b) => {
        b.onclick = () => {
          activeTab = b.dataset.tab;
          if (activeTab === 'kinase' && !kinSubs.length && !kinLoading) loadKinasePage(0);
          else if (activeTab === 'substrate' && selectedPos && !inspectedSite && !loadingSite) loadSiteDetail(selectedPos);
          else render();
        };
      });

      if (activeTab === 'substrate' && subData) {
        const len = P.clen || P.len || (typeof getSeq === 'function' && (getSeq() || '').length) || Math.max(1, ...subData.sites.map((s) => s.pos));
        const cuts = AFK_SPECIES[sp.id].cuts;
        const enriched = subData.sites.map((s) => ({ ...s, tier: tierOf(sp.id, s.etd), clipC: inClipSite(s.pos) }));
        const shown = subFilter === 'high' ? enriched.filter((s) => s.etd >= cuts[2])
          : subFilter === 'med' ? enriched.filter((s) => s.etd >= cuts[1])
          : subFilter === 'clip' ? enriched.filter((s) => s.clipC > 0) : enriched;
        const sitesArr = (typeof getSitesOf === 'function' ? getSitesOf() : null) || [];
        const bandSpans = [];
        const palette = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2'];
        sitesArr.slice(0, 7).forEach((st, idx) => {
          const col = palette[(st.c - 1) % palette.length];
          for (const [s, e] of st.ranges || []) bandSpans.push({ s, e, color: col, label: `cLIP Cluster ${st.c}: ${s}–${e}` });
        });
        const svgHost = host.querySelector('#afk-prot-svg');
        if (svgHost) {
          renderLollipopSvg(svgHost, {
            len,
            items: shown,
            selectedPos,
            mode: 'substrate',
            bandSpans,
            spId: sp.id,
            esc,
            onHover: (pos) => onHoverRes && onHoverRes(pos),
            onClick: (pos) => {
              selectedPos = pos;
              if (onSelectRes) onSelectRes(pos);
              loadSiteDetail(pos);
            },
          });
        }
        host.querySelectorAll('[data-sf]').forEach((b) => { b.onclick = () => { subFilter = b.dataset.sf; render(); }; });
      } else if (activeTab === 'kinase') {
        host.querySelectorAll('[data-kf]').forEach((b) => { b.onclick = () => { kinFilterBand = b.dataset.kf; render(); }; });
        const qIn = host.querySelector('#afk-k-q');
        if (qIn) {
          qIn.oninput = () => {
            kinFilterText = qIn.value.trim();
            const pos = qIn.selectionStart;
            render();
            const next = host.querySelector('#afk-k-q');
            if (next) { next.focus(); if (pos != null) next.setSelectionRange(pos, pos); }
          };
        }
        const moreBtn = host.querySelector('#afk-more');
        if (moreBtn) moreBtn.onclick = () => loadKinasePage(kinSubs.length);
      }

      host.hidden = false;
      const nClipSites = subData ? subData.sites.filter((s) => inClipSite(s.pos) > 0).length : 0;
      const jumpLabel = (kinSum && subData)
        ? (kinTotal ? `AFK · ${fmtInt(kinTotal)} substrates · ${fmtInt(subData.count)} sites ↓` : `AFK · Ser/Thr kinase · ${fmtInt(subData.count)} sites ↓`)
        : kinSum
          ? (kinTotal ? `AFK · ${fmtInt(kinTotal)} substrates ↓` : 'AFK · Ser/Thr kinase ↓')
          : nClipSites > 0
            ? `AFK · ${fmtInt(subData.count)} phosphosites (${nClipSites} in cLIP) ↓`
            : `AFK · ${fmtInt(subData.count)} phosphosites ↓`;
      upsertJumpPill(host, {
        label: jumpLabel,
        accent: !!kinSum || nClipSites > 0,
        title: 'Jump to AlphaFold Kinome phosphosites section',
      });
    };

    host.hidden = false;
    if (onReady) onReady();
    if (kinSum) loadKinasePage(0);
    else if (selectedPos) loadSiteDetail(selectedPos);
    else render();

    ctrl.refreshClusters = () => {
      if (!host.hidden && activeTab === 'substrate') render();
    };
    ctrl.selectSite = (pos) => {
      if (!subData || !pos) return;
      activeTab = 'substrate';
      selectedPos = pos;
      loadSiteDetail(pos);
    };
    return ctrl;
  }

  root.AFK = {
    AFK_SPECIES,
    supportsSpecies,
    tierOf,
    isActionableSite,
    candidateAccs,
    mountPairCard,
    mountProteinCard,
  };
})(window);
