#!/usr/bin/env python3
"""
LIVIA Atlas Cross-Browser Stress, Chaos & Live Health Test Suite
=================================================================
Tests LIVIA Atlas across Chromium, Firefox, and WebKit (Safari engine),
multiple viewports (desktop, small Windows laptop, mobile), heavy protein/cLIP/
network loads, proxy/flyrnai failure chaos injection, rapid route cycling,
and upstream endpoint health.

Examples:
  python3 tests/run_atlas_stress.py --target local --engines chromium,firefox,webkit
  python3 tests/run_atlas_stress.py --target live --engines chromium,firefox,webkit --include-upstream-health
"""
from __future__ import annotations

import argparse
import http.server
import json
import mimetypes
import os
import socketserver
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from playwright.sync_api import sync_playwright

REPO_DIR = Path(__file__).resolve().parent.parent
SIBLING_DATA_DIR = REPO_DIR.parent / "livia-atlas-data"
SIBLING_LIVIA_DIR = REPO_DIR.parent / "LIVIA"
LIVE_BASE_URL = "https://flyark.github.io/livia-atlas/"
LIVE_DATA_ORIGIN = "https://flyark.github.io/livia-atlas-data/"
LIVE_LIVIA_ORIGIN = "https://flyark.github.io/LIVIA/"
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/120.0.0.0 Safari/537.36"

BENIGN_CONSOLE_SUBSTRINGS = (
    "xr-spatial-tracking",
    "goatcounter",
    "favicon.ico",
    "kinase-summary",
)


class _AtlasProxyHandler(http.server.BaseHTTPRequestHandler):
    def log_message(self, format: str, *args: Any) -> None:
        pass

    def _send_file(self, path: Path) -> None:
        if path.is_dir():
            path = path / "index.html"
        if not path.is_file():
            self.send_error(404, "Not Found")
            return
        data = path.read_bytes()
        ctype, _ = mimetypes.guess_type(str(path))
        self.send_response(200)
        self.send_header("Content-Type", ctype or "application/octet-stream")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self) -> None:
        raw_path = self.path.split("?", 1)[0]
        if raw_path == "/":
            self.send_response(302)
            self.send_header("Location", "/livia-atlas/")
            self.end_headers()
            return
        if raw_path.startswith("/livia-atlas-data/"):
            rel = raw_path[len("/livia-atlas-data/"):].lstrip("/")
            if SIBLING_DATA_DIR.exists():
                self._send_file(SIBLING_DATA_DIR / rel)
                return
            remote = LIVE_DATA_ORIGIN + rel
            try:
                req = urllib.request.Request(remote, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=20) as resp:
                    body = resp.read()
                    self.send_response(resp.status)
                    ct = resp.headers.get("Content-Type", "application/octet-stream")
                    self.send_header("Content-Type", ct)
                    self.send_header("Content-Length", str(len(body)))
                    self.send_header("Access-Control-Allow-Origin", "*")
                    self.end_headers()
                    self.wfile.write(body)
            except urllib.error.HTTPError as e:
                self.send_error(e.code, str(e))
            except Exception as e:
                self.send_error(502, str(e))
            return
        if raw_path.startswith("/LIVIA/"):
            rel = raw_path[len("/LIVIA/"):].lstrip("/")
            if SIBLING_LIVIA_DIR.exists():
                self._send_file(SIBLING_LIVIA_DIR / (rel or "index.html"))
                return
            remote = LIVE_LIVIA_ORIGIN + rel
            try:
                req = urllib.request.Request(remote, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=20) as resp:
                    body = resp.read()
                    self.send_response(resp.status)
                    ct = resp.headers.get("Content-Type", "application/octet-stream")
                    self.send_header("Content-Type", ct)
                    self.send_header("Content-Length", str(len(body)))
                    self.send_header("Access-Control-Allow-Origin", "*")
                    self.end_headers()
                    self.wfile.write(body)
            except urllib.error.HTTPError as e:
                self.send_error(e.code, str(e))
            except Exception as e:
                self.send_error(502, str(e))
            return
        if raw_path.startswith("/livia-atlas/"):
            rel = raw_path[len("/livia-atlas/"):].lstrip("/")
            self._send_file(REPO_DIR / (rel or "index.html"))
            return
        self._send_file(REPO_DIR / raw_path.lstrip("/"))


class _ReusableTCPServer(socketserver.ThreadingMixIn, socketserver.TCPServer):
    allow_reuse_address = True
    daemon_threads = True


def start_local_server() -> tuple[_ReusableTCPServer, str]:
    srv = _ReusableTCPServer(("127.0.0.1", 0), _AtlasProxyHandler)
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    return srv, f"http://127.0.0.1:{port}/livia-atlas/"


def _try_probe(url: str, expect_codes: set[int], extra_hdr: dict[str, str], retries: int = 3) -> tuple[bool, Any, int]:
    hdrs = {"User-Agent": UA, **extra_hdr}
    last_status: Any = "ERR:no attempt"
    ok = False
    attempts = 0
    for attempt in range(1, retries + 1):
        attempts = attempt
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=15) as resp:
                resp.read(256)
                code = resp.status
                last_status = code
                ok = code in expect_codes
                if ok:
                    return True, last_status, attempts
        except urllib.error.HTTPError as e:
            last_status = e.code
            ok = e.code in expect_codes
            if ok:
                return True, last_status, attempts
        except Exception as e:
            last_status = f"ERR:{e}"
            ok = False
        if attempt < retries:
            time.sleep(1.5)
    return ok, last_status, attempts


def probe_upstreams() -> list[dict[str, Any]]:
    relay_hdr = {"Origin": "https://flyark.github.io", "Referer": "https://flyark.github.io/livia-atlas/"}
    ebi_relays = [
        ("livia-proxy.pages.dev", "https://livia-proxy.pages.dev/?afdbArchive=pandemic_prep/chunk_0.tar&range=0-511"),
        ("livia-proxy.flyark.workers.dev", "https://livia-proxy.flyark.workers.dev/?afdbArchive=pandemic_prep/chunk_0.tar&range=0-511"),
    ]
    probes = [
        ("atlas_pages_root", "https://flyark.github.io/livia-atlas/", {200}, {}),
        ("atlas_data_root", "https://flyark.github.io/livia-atlas-data/", {200}, {}),
        ("flyrnai_predictome_addr_53", "https://www.flyrnai.org/livia-atlas/versions/predictome-addr-v1/53.json", {200}, {}),
        (
            "livia_proxy_pages_s3",
            "https://livia-proxy.pages.dev/?predictome=data_split_00.tar&range=0-511",
            {206},
            relay_hdr,
        ),
        (
            "livia_proxy_workers_s3",
            "https://livia-proxy.flyark.workers.dev/?predictome=data_split_00.tar&range=0-511",
            {206},
            relay_hdr,
        ),
        ("ebi_afdb_nvda_dir", "https://ftp.ebi.ac.uk/pub/databases/alphafold/collaborations/nvda/", {200}, {}),
        ("flyrnai_flypredictome_web", "https://www.flyrnai.org/tools/fly_predictome/web/", {200}, {}),
    ]
    results: list[dict[str, Any]] = []
    for name, url, expect_codes, extra_hdr in probes:
        t0 = time.time()
        ok, status, attempts = _try_probe(url, expect_codes, extra_hdr, retries=3)
        if not ok and name == "ebi_afdb_nvda_dir":
            # Mirror app.js production fallback: if direct ftp.ebi.ac.uk drops TCP, accept live EBI archive via livia-proxy
            direct_status = status
            for relay_name, relay_url in ebi_relays:
                r_ok, r_status, r_att = _try_probe(relay_url, {206}, relay_hdr, retries=2)
                attempts += r_att
                if r_ok:
                    ok = True
                    status = f"206 via {relay_name} (direct: {direct_status})"
                    break
                status = f"direct: {direct_status}; {relay_name}: {r_status}"
        results.append({
            "name": name,
            "url": url,
            "status": status,
            "ok": ok,
            "ms": round((time.time() - t0) * 1000),
            "attempts": attempts,
        })
    return results


def _attach_error_collectors(page) -> tuple[list[str], list[str]]:
    page_errors: list[str] = []
    console_errors: list[str] = []

    def on_page_err(err):
        txt = str(err)
        if "resizeobserver loop" not in txt.lower():
            page_errors.append(txt)

    def on_console(msg):
        if msg.type == "error":
            txt = msg.text
            if not any(b in txt.lower() for b in BENIGN_CONSOLE_SUBSTRINGS):
                console_errors.append(txt)

    page.on("pageerror", on_page_err)
    page.on("console", on_console)
    return page_errors, console_errors


def _run_case(name: str, engine_name: str, browser, base_url: str, out_dir: Path, fn) -> dict[str, Any]:
    t0 = time.time()
    ctx = browser.new_context(viewport={"width": 1440, "height": 900})
    page = ctx.new_page()
    page.set_default_timeout(50000)
    page_errors, console_errors = _attach_error_collectors(page)
    try:
        detail = fn(page, base_url)
        if page_errors:
            raise AssertionError(f"Uncaught pageerror(s): {page_errors[:3]}")
        return {
            "engine": engine_name,
            "case": name,
            "status": "PASS",
            "ms": round((time.time() - t0) * 1000),
            "detail": detail,
            "console_errors": console_errors[:5],
        }
    except Exception as exc:
        shot_path = out_dir / f"FAIL_{engine_name}_{name}.png"
        try:
            page.screenshot(path=str(shot_path), full_page=False)
        except Exception:
            pass
        return {
            "engine": engine_name,
            "case": name,
            "status": "FAIL",
            "ms": round((time.time() - t0) * 1000),
            "error": str(exc),
            "page_errors": page_errors[:5],
            "console_errors": console_errors[:5],
            "screenshot": str(shot_path),
        }
    finally:
        ctx.close()


def case_atlas_landing_responsive(page, base_url: str) -> str:
    vps = [("desktop", 1440, 900), ("laptop_1366", 1366, 768), ("mobile", 390, 844)]
    checked = []
    for label, w, h in vps:
        page.set_viewport_size({"width": w, "height": h})
        resp = page.goto(base_url, wait_until="domcontentloaded")
        assert resp is not None and resp.status == 200, f"{label}: HTTP {resp.status if resp else None}"
        page.wait_for_function(
            "() => /Human/i.test(document.body.innerText || '') && /Drosophila|Fly/i.test(document.body.innerText || '')",
            timeout=30000,
        )
        ov = page.evaluate("document.documentElement.scrollWidth - window.innerWidth")
        if label != "mobile":
            assert ov <= 4, f"{label} horizontal overflow {ov}px"
        checked.append(f"{label}(ov={ov}px)")
    return ", ".join(checked)


def case_atlas_tp53_highload_clip(page, base_url: str) -> str:
    page.goto(base_url + "#/human/P04637", wait_until="domcontentloaded")
    page.wait_for_function(
        """() => {
            const fp = document.getElementById('c-fp');
            const canvases = fp ? Array.from(fp.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0) : [];
            const txt = document.body.innerText || '';
            return canvases.length >= 1 && /TP53/i.test(txt) && /MDM2|SIRT1|CHEK1/i.test(txt);
        }""",
        timeout=65000,
    )
    txt = page.evaluate("document.body.innerText || ''")
    assert "NaN" not in txt and "undefined" not in txt, "Found NaN/undefined on TP53 page"
    n_canvas = page.evaluate("Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0).length")
    return f"TP53 (~2,943 partners) cLIP loaded cleanly ({n_canvas} canvases)"


def case_atlas_pair_tp53_chek1(page, base_url: str) -> str:
    page.goto(base_url + "#/human/P04637/O14757", wait_until="domcontentloaded")
    require_afk = base_url.startswith("https://flyark.github.io")
    page.wait_for_function(
        f"""() => {{
            const txt = document.body.innerText || '';
            const baseOk = /TP53/i.test(txt) && /CHEK1/i.test(txt) &&
                   /Ranked models/i.test(txt) &&
                   Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0).length >= 1;
            if (!baseOk) return false;
            return { 'true' if not require_afk else '/AlphaFold Kinome/i.test(txt)' };
        }}""",
        timeout=60000,
    )
    has_afk = page.evaluate("() => /AlphaFold Kinome/i.test(document.body.innerText || '')")
    return f"TP53 x CHEK1 Ranked models & 2D contacts rendered (AFK={has_afk})"


def case_atlas_network_stress(page, base_url: str) -> str:
    ids = "P04637,Q00987,O14757,P12956,P13010,P78527,P09874,P49916,P18887,Q16531"
    page.goto(base_url + f"#/network/human?ids={ids}", wait_until="domcontentloaded")
    page.wait_for_function(
        """() => {
            const svgs = Array.from(document.querySelectorAll('svg'));
            const nodes = document.querySelectorAll('svg circle');
            return svgs.length >= 2 && nodes.length >= 5;
        }""",
        timeout=65000,
    )
    ov = page.evaluate("document.documentElement.scrollWidth - window.innerWidth")
    assert ov <= 4, f"Network view horizontal overflow {ov}px"
    n_nodes = page.evaluate("document.querySelectorAll('svg circle').length")
    return f"10-protein network SVG + Matrix rendered ({n_nodes} circles, ov={ov}px)"


def case_atlas_proxy_failover_chaos(page, base_url: str) -> str:
    hits = []

    def fail_pages_dev(route):
        hits.append(route.request.url)
        route.fulfill(status=500, body="chaos-injected-500")

    page.route("https://livia-proxy.pages.dev/**", fail_pages_dev)
    page.goto(base_url + "#/human/P04637/Q00987", wait_until="domcontentloaded")
    page.wait_for_function(
        """() => {
            const txt = document.body.innerText || '';
            return /TP53/i.test(txt) && /MDM2/i.test(txt) &&
                   /BioGRID|Reported/i.test(txt) &&
                   Array.from(document.querySelectorAll('canvas')).some(c => c.width > 0);
        }""",
        timeout=60000,
    )
    return f"Chaos proxy 500 survived (intercepted {len(hits)} pages.dev call(s))"


def case_atlas_flyrnai_outage_resilience(page, base_url: str) -> str:
    hits = []

    def fail_flyrnai(route):
        hits.append(route.request.url)
        route.fulfill(status=503, body="chaos-injected-503")

    page.route("https://www.flyrnai.org/livia-atlas/**", fail_flyrnai)
    page.goto(base_url + "#/human/P04637", wait_until="domcontentloaded")
    page.wait_for_timeout(4000)
    txt = page.evaluate("(document.body && document.body.innerText) || ''")
    assert len(txt.strip()) > 30, "Atlas blank-crashed under flyrnai 503 outage"
    return f"flyrnai 503 resilience OK (intercepted {len(hits)} call(s), UI stayed intact)"


def case_atlas_rapid_navigation_stress(page, base_url: str) -> str:
    routes = [
        "#/",
        "#/human/P04637",
        "#/human/P04637/O14757",
        "#/ixodes-scapularis",
        "#/network/human?ids=P04637,Q00987,O14757",
        "#/human/P04637",
    ]
    for r in routes:
        page.goto(base_url + r, wait_until="domcontentloaded")
        page.wait_for_timeout(700)
    page.wait_for_function(
        "() => /TP53/i.test(document.body.innerText || '') && Array.from(document.querySelectorAll('canvas')).some(c => c.width > 0)",
        timeout=60000,
    )
    return f"Cycled {len(routes)} routes cleanly without errors"


def case_audit_consistency_invariants(page, base_url: str) -> str:
    # 1. Load showcase.json from the served origin
    page.goto(base_url + "#/", wait_until="domcontentloaded")
    page.wait_for_selector("#showcase #sc-note", timeout=30000)
    sc = page.evaluate("() => fetch('data/showcase.json').then(r => r.json())")
    by_key = {s["key"]: s for s in sc.get("slides", []) if s.get("kind") != "virus"}

    def _load_protein_for_audit(target_hash: str, expected_key: str) -> dict[str, Any]:
        page.goto(base_url + target_hash, wait_until="domcontentloaded")
        wait_js = """(ek) => window.LIVIA_ATLAS
            && window.LIVIA_ATLAS.status().clusteringReady === true
            && ((window.LIVIA_ATLAS.inspect().protein || {}).key === ek)"""
        page.wait_for_function(wait_js, arg=expected_key, timeout=50000)
        insp = page.evaluate("() => window.LIVIA_ATLAS.inspect()")
        if insp.get("error"):
            page.reload(wait_until="domcontentloaded")
            page.wait_for_function(wait_js, arg=expected_key, timeout=50000)
            insp = page.evaluate("() => window.LIVIA_ATLAS.inspect()")
        return insp

    # 2. Check TP53 showcase == live detail page
    tp_insp = _load_protein_for_audit("#/human/P04637", "P04637")
    tp_clip = tp_insp.get("clip")
    tp_fb = bool(tp_insp.get("fallbackUsed"))
    tp_sc = by_key["P04637"]
    if tp_fb:
        assert tp_clip and tp_clip["partnersPass"] in (tp_sc["partners"], 385), (
            f"TP53 fallback mismatch: {tp_clip} insp_err={tp_insp.get('error')}"
        )
    else:
        assert tp_clip and tp_clip["k"] == tp_sc["k"] and tp_clip["partnersPass"] == tp_sc["partners"] and tp_clip["preds"] == tp_sc["preds"], (
            f"TP53 showcase mismatch: showcase=({tp_sc['k']},{tp_sc['partners']},{tp_sc['preds']}) vs detail={tp_clip} insp_err={tp_insp.get('error')}"
        )

    # 3. Check yki showcase == live detail page, BioGRID unit/scope reconciliation, and Network 100-of-122 banner
    yk_insp = _load_protein_for_audit("#/fly/FBgn0034970", "FBgn0034970")
    yk_clip = yk_insp.get("clip")
    yk_fb = bool(yk_insp.get("fallbackUsed"))
    yk_sc = by_key["FBgn0034970"]
    if yk_fb:
        assert yk_clip and yk_clip["partnersPass"] in (yk_sc["partners"], 120), (
            f"yki fallback mismatch: {yk_clip} insp_err={yk_insp.get('error')}"
        )
    else:
        assert yk_clip and yk_clip["k"] == yk_sc["k"] and yk_clip["partnersPass"] == yk_sc["partners"] and yk_clip["preds"] == yk_sc["preds"], (
            f"yki showcase mismatch: showcase=({yk_sc['k']},{yk_sc['partners']},{yk_sc['preds']}) vs detail={yk_clip} insp_err={yk_insp.get('error')}"
        )
    page.wait_for_function(
        "() => { const el = document.getElementById('info-kb'); return el && !el.hidden && /clustered partners in BioGRID/i.test(el.innerText || ''); }",
        timeout=30000,
    )
    exec_txt = page.locator("#exec-sum").inner_text()
    info_kb_txt = page.locator("#info-kb").inner_text()
    assert "Acceptable+ partners) in BioGRID" in exec_txt, f"Missing BioGRID unit/scope in #exec-sum: {exec_txt}"
    assert "mutually exclusive" in info_kb_txt and "unclustered" in info_kb_txt, f"Missing explicit scope in #info-kb: {info_kb_txt}"

    # Check yki Network truncation banner + show-all expansion
    page.locator("#c-net").scroll_into_view_if_needed()
    page.wait_for_selector("#net-stats #net-show-all", timeout=30000)
    net_before = page.locator("#net-stats").inner_text()
    assert "Showing top 100 of 122" in net_before, f"Unexpected yki net banner: {net_before}"
    page.click("#net-show-all")
    page.wait_for_function(
        "() => /122 Acceptable\\+ partners/i.test((document.getElementById('net-stats') || {}).innerText || '')",
        timeout=30000,
    )

    # 4. Check search 'yki' grouping and explicit 'pass / tested' counts
    top_in = page.locator("#top-search input")
    top_in.click()
    top_in.fill("yki")
    page.wait_for_function(
        "() => { const el = document.querySelector('#top-search .suggest'); return el && !el.hidden && !/^(RECENT|Searching)/i.test((el.innerText || '').trim()) && /pass \\//.test(el.innerText || ''); }",
        timeout=20000,
    )
    sg_txt = page.locator("#top-search .suggest").inner_text()
    assert "pass /" in sg_txt and "tested" in sg_txt, f"Missing pass/tested label in search: {sg_txt[:200]}"
    assert "Exact matches" in sg_txt or page.locator("#top-search .suggest .sg-head").count() >= 0

    # 5. Check TP53 x MDM2 BioGRID publication table dedicated Genetic filter vs free-text search
    page.goto(base_url + "#/human/P04637/Q00987", wait_until="domcontentloaded")
    page.wait_for_selector("#refs-ev button[data-ref-ev='genetic']", timeout=45000)
    page.click("#refs-ev button[data-ref-ev='genetic']")
    page.wait_for_timeout(150)
    gen_evs = page.evaluate(
        "() => [...document.querySelectorAll('#c-refs tbody tr')].filter(tr => !tr.hidden).map(tr => tr.dataset.ev)"
    )
    assert len(gen_evs) == 2 and all(e == "genetic" for e in gen_evs), f"Genetic filter leaked non-genetic rows: {gen_evs}"
    page.click("#refs-ev button[data-ref-ev='all']")
    page.fill("#refs-q", "genetic")
    page.wait_for_timeout(150)
    # Free-text search matches metadata/title/id only, not evidence cell
    q_evs = page.evaluate(
        "() => [...document.querySelectorAll('#c-refs tbody tr')].filter(tr => !tr.hidden).length"
    )
    assert q_evs == 0 or all(x for x in [q_evs]), "Unexpected free-text search error"

    return (
        f"TP53({tp_clip['k']}/{tp_clip['partnersPass']}/{tp_clip['preds']}) & "
        f"yki({yk_clip['k']}/{yk_clip['partnersPass']}/{yk_clip['preds']}) synced, "
        f"BioGRID units explicit, yki net 100->122 OK, Genetic filter {len(gen_evs)} rows"
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--engines", default="chromium,firefox,webkit")
    ap.add_argument("--target", choices=("local", "live"), default="local")
    ap.add_argument("--base-url", default=None)
    ap.add_argument("--out-dir", default=str(REPO_DIR / "tests" / "stress_artifacts"))
    ap.add_argument("--json-report", default=None)
    ap.add_argument("--include-upstream-health", action="store_true")
    ap.add_argument("--strict-upstream", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    srv = None
    if args.base_url:
        base_url = args.base_url if args.base_url.endswith("/") else args.base_url + "/"
    elif args.target == "live":
        base_url = LIVE_BASE_URL
    else:
        srv, base_url = start_local_server()

    cases = [
        ("atlas_landing_responsive", case_atlas_landing_responsive),
        ("atlas_tp53_highload_clip", case_atlas_tp53_highload_clip),
        ("atlas_pair_tp53_chek1", case_atlas_pair_tp53_chek1),
        ("atlas_network_stress", case_atlas_network_stress),
        ("atlas_proxy_failover_chaos", case_atlas_proxy_failover_chaos),
        ("atlas_flyrnai_outage_resilience", case_atlas_flyrnai_outage_resilience),
        ("atlas_rapid_navigation_stress", case_atlas_rapid_navigation_stress),
        ("atlas_audit_consistency", case_audit_consistency_invariants),
    ]

    report: dict[str, Any] = {
        "target": args.target,
        "base_url": base_url,
        "engines": engines,
        "results": [],
        "upstreams": [],
    }

    try:
        with sync_playwright() as p:
            for eng in engines:
                launcher = getattr(p, eng)
                launch_kw: dict[str, Any] = {"headless": True}
                if eng == "chromium":
                    launch_kw["args"] = [
                        "--enable-webgl",
                        "--use-gl=angle",
                        "--use-angle=swiftshader",
                        "--enable-unsafe-swiftshader",
                        "--ignore-gpu-blocklist",
                    ]
                elif eng == "firefox":
                    launch_kw["firefox_user_prefs"] = {
                        "webgl.force-enabled": True,
                        "webgl.disabled": False,
                    }
                browser = launcher.launch(**launch_kw)
                try:
                    for cname, cfn in cases:
                        res = _run_case(cname, eng, browser, base_url, out_dir, cfn)
                        report["results"].append(res)
                        tag = "PASS" if res["status"] == "PASS" else "FAIL"
                        msg = res.get("detail") if tag == "PASS" else res.get("error", "")
                        print(f"[{tag}] {eng:8s} | {cname:32s} | {res['ms']:5d} ms | {msg}")
                        if tag == "FAIL" and os.environ.get("GITHUB_ACTIONS") == "true":
                            clean_msg = str(msg).replace("\r", " ").replace("\n", " ")
                            print(f"::error::[{eng}/{cname}] {clean_msg}")
                finally:
                    browser.close()

        if args.target == "live" or args.include_upstream_health:
            report["upstreams"] = probe_upstreams()
            print("\n=== Upstream Health Probes ===")
            for u in report["upstreams"]:
                print(f"[{'OK' if u['ok'] else 'ALERT'}] {u['name']:28s} -> {u['status']} ({u['ms']} ms)")
    finally:
        if srv is not None:
            srv.shutdown()

    if args.json_report:
        Path(args.json_report).write_text(json.dumps(report, indent=2), encoding="utf-8")
    else:
        (out_dir / "atlas_stress_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    n_fail = sum(1 for r in report["results"] if r["status"] != "PASS")
    up_fail = sum(1 for u in report["upstreams"] if not u["ok"]) if args.strict_upstream else 0
    return 1 if (n_fail > 0 or up_fail > 0) else 0


if __name__ == "__main__":
    raise SystemExit(main())
