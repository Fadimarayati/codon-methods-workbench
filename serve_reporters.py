"""Loopback-only, two-reporter CUSTOM benchmark. Run with Python 3.11."""
import hashlib
import json
import logging
import secrets
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np
from Bio.Seq import Seq
from custom import TissueOptimizer

ROOT = Path(__file__).resolve().parent
PORT = 8934
HOST = f"127.0.0.1:{PORT}"
LOCK = threading.Lock()
REPORTERS = {
    "/run/gfp": ("gfp", "44f2688342a00e4b01e82be5e655b26499f981515d5da9a6076315627355b403"),
    "/run/luc": ("luc", "abda0b3a5aa96aaa72c6b8e345ebbb67db0936532456cd861c94257224f9babc"),
}


def fixed_run(route):
    key, digest = REPORTERS[route]
    ref = json.loads((ROOT / "alignment-data.json").read_text(encoding="utf8"))[key]
    protein = ref["protein"]
    if hashlib.sha256(protein.encode("ascii")).hexdigest() != digest:
        raise ValueError("Reporter reference failed identity check")
    seed = secrets.randbits(32)
    np.random.seed(seed)
    started = time.monotonic()
    engine = TissueOptimizer("Kidney", n_pool=8)
    engine.optimize(protein)
    ranked = engine.select_best()
    if len(ranked) != 8 or not np.isfinite(ranked["Score"]).all():
        raise ValueError("Incomplete pool")
    for cds in ranked["Sequence"]:
        if str(Seq(cds).translate()) != protein:
            raise ValueError("Translation mismatch")
    winner = ranked.iloc[0]
    return {"key": key, "seed": seed, "seconds": round(time.monotonic() - started, 2),
            "winner": int(ranked.index[0]) + 1, "cds": winner["Sequence"],
            "quality": float(winner["Score"]), "pool": len(ranked)}


class Handler(BaseHTTPRequestHandler):
    def reply(self, status, body, mime):
        self.send_response(status)
        self.send_header("Content-Type", mime)
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.headers.get("Host") != HOST:
            return self.send_error(403)
        paths = {"/": "index.html", "/index.html": "index.html",
                 "/REPORTERS.txt": "REPORTERS.txt", "/ACCESS.txt": "ACCESS.txt"}
        if self.path not in paths:
            return self.send_error(404)
        name = paths[self.path]
        mime = "text/html" if name.endswith("html") else "text/plain"
        body = (ROOT / name).read_bytes()
        if name == "index.html":
            body = body.replace(b"connect-src 'none'", b"connect-src 'self'")
        self.reply(200, body, mime + "; charset=utf-8")

    def do_POST(self):
        if (self.headers.get("Host") != HOST or self.headers.get("Origin") != "http://" + HOST
                or self.headers.get("X-Reporter-Run") != "1"):
            return self.send_error(403)
        if self.path not in REPORTERS:
            return self.send_error(404)
        if self.headers.get("Content-Length", "0") != "0" or self.headers.get("Transfer-Encoding"):
            return self.send_error(400, "This benchmark accepts no request body")
        if not LOCK.acquire(blocking=False):
            return self.send_error(409, "A reporter job is already running")
        try:
            result = fixed_run(self.path)
        except Exception:
            logging.exception("Fixed reporter job failed")
            return self.send_error(500, "Reporter run failed validation or execution")
        finally:
            LOCK.release()
        self.reply(200, json.dumps(result).encode(), "application/json")


if __name__ == "__main__":
    with ThreadingHTTPServer(("127.0.0.1", PORT), Handler) as server:
        print(f"Reporter workbench: http://{HOST}/", flush=True)
        server.serve_forever()
