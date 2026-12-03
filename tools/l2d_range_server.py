#!/usr/bin/env python3
"""
l2d_range_server.py: threaded HTTP static server with strict RFC 7233
HTTP Range (206 Partial Content) + CORS support for LIVIA L2DP v1 testing.

Usage:
  python3 tools/l2d_range_server.py --port 8791 --dir <folder>   (Atlas preview: serve the repo root, then open /?l2d=<pack path>)
"""

import argparse
import mimetypes
import os
import re
import sys
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

RANGE_RE = re.compile(r'^bytes=(\d*)-(\d*)$')

EXTRA_MIME = {
    '.js': 'application/javascript; charset=utf-8',
    '.mjs': 'application/javascript; charset=utf-8',
    '.json': 'application/json; charset=utf-8',
    '.html': 'text/html; charset=utf-8',
    '.css': 'text/css; charset=utf-8',
    '.svg': 'image/svg+xml',
    '.bin': 'application/octet-stream',
    '.pb': 'text/plain; charset=utf-8',
}


class RangeRequestHandler(SimpleHTTPRequestHandler):
    protocol_version = 'HTTP/1.1'

    def end_headers(self):
        self.send_header('Accept-Ranges', 'bytes')
        self.send_header('Access-Control-Allow-Origin', '*')
        self.send_header('Access-Control-Allow-Methods', 'GET, HEAD, OPTIONS')
        self.send_header('Access-Control-Allow-Headers', 'Range, Content-Type, Accept')
        self.send_header('Access-Control-Expose-Headers', 'Content-Range, Content-Length, Accept-Ranges, ETag')
        self.send_header('Cache-Control', 'no-cache')
        super().end_headers()

    def translate_path(self, path):
        # --mount /prefix=/abs/dir: serve a second folder under a URL prefix on the same origin
        # (Atlas CSP allows connect-src 'self' only, so a preview pack must share the page's origin).
        clean = path.split('?', 1)[0].split('#', 1)[0]
        for prefix, root in getattr(self.server, 'mounts', ()):
            if clean == prefix or clean.startswith(prefix + '/'):
                rel = clean[len(prefix):].lstrip('/')
                parts = [p for p in rel.split('/') if p and p not in ('.', '..')]
                from urllib.parse import unquote
                return os.path.join(root, *[unquote(p) for p in parts])
        return super().translate_path(path)

    def do_OPTIONS(self):
        self.send_response(HTTPStatus.NO_CONTENT)
        self.send_header('Content-Length', '0')
        self.end_headers()

    def guess_type(self, path):
        _, ext = os.path.splitext(path)
        if ext.lower() in EXTRA_MIME:
            return EXTRA_MIME[ext.lower()]
        return super().guess_type(path)

    def _serve_file(self, send_body: bool):
        path = self.translate_path(self.path)
        if os.path.isdir(path):
            # Delegate directory/index resolution to parent
            f = self.send_head()
            if f:
                try:
                    if send_body:
                        self.copyfile(f, self.wfile)
                finally:
                    f.close()
            return

        if not os.path.isfile(path):
            self.send_error(HTTPStatus.NOT_FOUND, 'File not found')
            return

        file_size = os.path.getsize(path)
        ctype = self.guess_type(path)
        range_hdr = self.headers.get('Range')

        if range_hdr:
            m = RANGE_RE.match(range_hdr.strip())
            if not m:
                self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                self.send_header('Content-Range', f'bytes */{file_size}')
                self.send_header('Content-Length', '0')
                self.end_headers()
                return
            start_s, end_s = m.group(1), m.group(2)
            if start_s == '' and end_s == '':
                self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                self.send_header('Content-Range', f'bytes */{file_size}')
                self.send_header('Content-Length', '0')
                self.end_headers()
                return
            if start_s == '':
                # Suffix byte range: bytes=-N
                suffix = int(end_s)
                if suffix <= 0 or file_size == 0:
                    self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                    self.send_header('Content-Range', f'bytes */{file_size}')
                    self.send_header('Content-Length', '0')
                    self.end_headers()
                    return
                start = max(0, file_size - suffix)
                end = file_size - 1
            else:
                start = int(start_s)
                end = int(end_s) if end_s != '' else file_size - 1
                if start >= file_size or end < start:
                    self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                    self.send_header('Content-Range', f'bytes */{file_size}')
                    self.send_header('Content-Length', '0')
                    self.end_headers()
                    return
                end = min(end, file_size - 1)

            length = end - start + 1
            self.send_response(HTTPStatus.PARTIAL_CONTENT)
            self.send_header('Content-Type', ctype)
            self.send_header('Content-Range', f'bytes {start}-{end}/{file_size}')
            self.send_header('Content-Length', str(length))
            self.end_headers()
            if send_body:
                with open(path, 'rb') as fh:
                    fh.seek(start)
                    remaining = length
                    while remaining > 0:
                        chunk = fh.read(min(65536, remaining))
                        if not chunk:
                            break
                        self.wfile.write(chunk)
                        remaining -= len(chunk)
            return

        # Normal full-file 200 OK
        self.send_response(HTTPStatus.OK)
        self.send_header('Content-Type', ctype)
        self.send_header('Content-Length', str(file_size))
        self.end_headers()
        if send_body:
            with open(path, 'rb') as fh:
                self.copyfile(fh, self.wfile)

    def do_GET(self):
        self._serve_file(send_body=True)

    def do_HEAD(self):
        self._serve_file(send_body=False)

    def log_message(self, fmt, *args):
        if not getattr(self.server, 'quiet', False):
            super().log_message(fmt, *args)


def main():
    ap = argparse.ArgumentParser(description='HTTP Range (206 Partial Content) static server for L2DP v1.')
    ap.add_argument('--bind', default='127.0.0.1', help='Bind address (default 127.0.0.1)')
    ap.add_argument('--port', type=int, default=8765, help='Port (default 8765)')
    ap.add_argument('--dir', default=os.path.dirname(os.path.abspath(__file__)), help='Root directory to serve')
    ap.add_argument('--quiet', action='store_true', help='Suppress access logs')
    ap.add_argument('--mount', action='append', default=[], metavar='PREFIX=DIR',
                    help='Also serve DIR under URL PREFIX (repeatable), e.g. --mount /l2d-preview=/path/to/pack')
    args = ap.parse_args()

    os.chdir(os.path.abspath(args.dir))
    srv = ThreadingHTTPServer((args.bind, args.port), RangeRequestHandler)
    srv.quiet = args.quiet
    srv.mounts = []
    for m in args.mount:
        prefix, _, d = m.partition('=')
        if not prefix.startswith('/') or not d or not os.path.isdir(d):
            ap.error(f'--mount needs /PREFIX=EXISTING_DIR, got {m!r}')
        srv.mounts.append(('/' + prefix.strip('/'), os.path.abspath(d)))
        print(f'  mounted {os.path.abspath(d)} at /{prefix.strip("/")}/', flush=True)
    print(f'Serving {os.getcwd()} on http://{args.bind}:{args.port} (HTTP Range 206 + CORS enabled)', flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == '__main__':
    main()
