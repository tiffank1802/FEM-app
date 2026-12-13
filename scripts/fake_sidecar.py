#!/usr/bin/env python3
"""Fake fem_sidecar HTTP API for the web UI browser test.

Implements the three routes the web UI uses (see docs/solidcraft-integration.md
and apps/fem_sidecar/main.cc) without a solver:

  GET  /api/health          -> {"status": "ok"}
  POST /api/studies        -> a fixed result document with an id (the UI
                              sends ?wait=1; the query string is ignored)
  GET  /api/studies/<id>   -> the stored result document, or 404

Every response carries the same permissive CORS headers as the real sidecar
(the page is served from another local port), including the OPTIONS preflight
that a JSON POST triggers.

The server binds 127.0.0.1 on an ephemeral port by default and prints

    listening on http://127.0.0.1:<port>

so the test can connect. Each request is also echoed to stdout, which lets the
test assert what the browser sent.

Usage:
    python3 scripts/fake_sidecar.py [--port N]
"""
import argparse
import json
import signal
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from threading import Lock
from urllib.parse import urlsplit

CORS_HEADERS = {
    "Access-Control-Allow-Origin": "*",
    "Access-Control-Allow-Methods": "GET, POST, OPTIONS",
    "Access-Control-Allow-Headers": "Content-Type",
    "Access-Control-Max-Age": "600",
}

# Distinctive field values: the browser test asserts that exactly these reach
# the UI after the asynchronous fetch.
FIXED_RESULT = {
    "backend": "fake-elasticity",
    "status": "done",
    "iterations": 7,
    "outputs": ["/tmp/fem-fake/1.vtu"],
}


class SidecarState:
    """Results stored by id, like the real sidecar's in-memory map."""

    def __init__(self):
        self._lock = Lock()
        self._results = {}
        self._next_id = 0

    def store(self, document):
        with self._lock:
            self._next_id += 1
            study_id = str(self._next_id)
            document = dict(document, id=study_id)
            self._results[study_id] = document
            return document

    def find(self, study_id):
        with self._lock:
            return self._results.get(study_id)


STATE = SidecarState()


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, format, *args):
        # Echo requests on stdout in a single line the Node test can grep.
        sys.stdout.write("request: %s %s\n" % (self.command, self.path))
        sys.stdout.flush()

    def _send_json(self, status, document):
        body = (json.dumps(document) + "\n").encode("utf-8")
        self.send_response(status)
        for name, value in CORS_HEADERS.items():
            self.send_header(name, value)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_OPTIONS(self):
        self.send_response(204)
        for name, value in CORS_HEADERS.items():
            self.send_header(name, value)
        self.send_header("Content-Length", "0")
        self.end_headers()

    def do_GET(self):
        path = urlsplit(self.path).path
        if path == "/api/health":
            self._send_json(200, {"status": "ok"})
            return
        if path.startswith("/api/studies/"):
            study_id = path[len("/api/studies/"):]
            document = STATE.find(study_id)
            if document is None:
                self._send_json(404, {"error": "unknown study id"})
            else:
                self._send_json(200, document)
            return
        self._send_json(404, {"error": "not found"})

    def do_POST(self):
        # The real sidecar queues a study unless ?wait=1 asks for the result
        # directly; the fake has no queue and always answers like ?wait=1.
        if urlsplit(self.path).path != "/api/studies":
            self._send_json(404, {"error": "not found"})
            return
        length = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(length).decode("utf-8", errors="replace")
        sys.stdout.write("body: %s\n" % body.replace("\n", " "))
        sys.stdout.flush()
        try:
            study = json.loads(body)
            if not study.get("module") or not study.get("mesh_path"):
                raise ValueError("study needs a module and a mesh_path")
        except (ValueError, AttributeError) as error:
            self._send_json(400, {"error": str(error)})
            return
        document = STATE.store(FIXED_RESULT)
        self._send_json(200, document)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--port", type=int, default=0,
                        help="port to bind on 127.0.0.1 (0 picks a free one)")
    arguments = parser.parse_args()

    server = ThreadingHTTPServer(("127.0.0.1", arguments.port), Handler)
    server.daemon_threads = True

    def stop(_signum, _frame):
        # shutdown() would deadlock from the serving thread: leave the loop
        # by raising, then close the socket in the finally block.
        raise SystemExit(0)

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)

    port = server.server_address[1]
    print("listening on http://127.0.0.1:%d" % port, flush=True)
    try:
        server.serve_forever()
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
