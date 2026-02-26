#!/usr/bin/env python3
"""
Pipeline Monitoring API Server
===============================
Lightweight HTTP server (port 8787) that serves pipeline status to the
React frontend dashboard.

Data flow:
    run_pipeline_live.py  -->  writes  -->  /tmp/ag_pipeline_status.json
    api_server.py         -->  reads   -->  /tmp/ag_pipeline_status.json
    frontend (vite dev)   -->  polls   -->  GET /api/status (proxied to :8787)

Usage:
    python backend/api_server.py
"""

from __future__ import annotations

import json
import os
import sys
import time
from http.server import HTTPServer, BaseHTTPRequestHandler
from pathlib import Path
from threading import Lock

STATUS_FILE = Path(os.environ.get(
    "PIPELINE_STATUS_FILE",
    "/tmp/ag_pipeline_status.json",
))
PORT = int(os.environ.get("API_PORT", "8787"))

_cache_lock = Lock()
_cache: dict = {}
_cache_mtime: float = 0.0


def _read_status() -> dict:
    """Read status JSON with file-level caching (avoid re-reading within 200ms)."""
    global _cache, _cache_mtime

    if not STATUS_FILE.exists():
        return {"error": "no_status_file", "connected": False}

    mtime = STATUS_FILE.stat().st_mtime
    with _cache_lock:
        if mtime == _cache_mtime and _cache:
            return _cache

    try:
        raw = STATUS_FILE.read_text(encoding="utf-8")
        data = json.loads(raw)
        with _cache_lock:
            _cache = data
            _cache_mtime = mtime
        return data
    except (json.JSONDecodeError, OSError) as exc:
        return {"error": str(exc), "connected": False}


ARCHIVE_DIR = Path(os.environ.get(
    "PIPELINE_ARCHIVE_DIR",
    str(Path(__file__).parent.parent / "runs" / "pyrosetta_flow" / "archives"),
))


def _list_archived_runs() -> dict:
    """List all archived dashboard snapshots."""
    if not ARCHIVE_DIR.exists():
        return {"runs": []}
    runs = []
    for f in sorted(ARCHIVE_DIR.glob("*_dashboard.json"), reverse=True):
        try:
            data = json.loads(f.read_text(encoding="utf-8"))
            runs.append({
                "run_id": data.get("run_id", f.stem),
                "started_at": data.get("started_at", ""),
                "completed": data.get("completed", False),
                "iteration": data.get("iteration", 0),
                "total_iterations": data.get("total_iterations", 0),
                "n_candidates": len(data.get("candidates", [])),
                "best_ddg": min((c.get("ddG", 999) for c in data.get("candidates", [])), default=None),
            })
        except (json.JSONDecodeError, OSError):
            continue
    return {"runs": runs}


class StatusHandler(BaseHTTPRequestHandler):
    """Handles GET /api/status, POST /api/status, GET /api/runs."""

    def do_GET(self) -> None:
        if self.path == "/api/status":
            self._send_json(_read_status())
        elif self.path == "/api/health":
            self._send_json({"status": "ok", "timestamp": time.time()})
        elif self.path == "/api/runs":
            self._send_json(_list_archived_runs())
        elif self.path.startswith("/api/runs/"):
            run_id = self.path[len("/api/runs/"):]
            self._serve_archived_run(run_id)
        elif self.path.startswith("/api/images/"):
            self._serve_image(self.path[len("/api/images/"):])
        else:
            self.send_error(404, "Not Found")

    def do_POST(self) -> None:
        if self.path == "/api/status":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                STATUS_FILE.write_text(
                    json.dumps(data, ensure_ascii=False, indent=2),
                    encoding="utf-8",
                )
                self._send_json({"ok": True})
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
        else:
            self.send_error(404, "Not Found")

    def do_OPTIONS(self) -> None:
        self.send_response(200)
        self._cors_headers()
        self.end_headers()

    def _send_json(self, data: dict) -> None:
        body = json.dumps(data, ensure_ascii=False).encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self._cors_headers()
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _cors_headers(self) -> None:
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")

    def _serve_archived_run(self, run_id: str) -> None:
        """Serve a specific archived run dashboard."""
        archive_path = ARCHIVE_DIR / f"{run_id}_dashboard.json"
        if not archive_path.exists():
            self.send_error(404, f"Run {run_id} not found")
            return
        try:
            data = json.loads(archive_path.read_text(encoding="utf-8"))
            self._send_json(data)
        except (json.JSONDecodeError, OSError) as exc:
            self.send_error(500, str(exc))

    def _serve_image(self, rel_path: str) -> None:
        """Serve image files from the runs directory."""
        import mimetypes
        base = Path(__file__).parent.parent / "runs"
        file_path = (base / rel_path).resolve()
        # Security: ensure path is within runs/
        if not str(file_path).startswith(str(base.resolve())):
            self.send_error(403, "Forbidden")
            return
        if not file_path.exists() or not file_path.is_file():
            self.send_error(404, "Image not found")
            return
        content_type = mimetypes.guess_type(str(file_path))[0] or "application/octet-stream"
        data = file_path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self._cors_headers()
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "public, max-age=300")
        self.end_headers()
        self.wfile.write(data)

    def log_message(self, fmt: str, *args) -> None:
        # Quiet logging - only errors
        if args and isinstance(args[0], str) and args[0].startswith("GET"):
            return
        super().log_message(fmt, *args)


def main() -> None:
    print(f"\033[36m[API Server]\033[0m Starting on http://localhost:{PORT}")
    print(f"\033[36m[API Server]\033[0m Status file: {STATUS_FILE}")
    print(f"\033[36m[API Server]\033[0m Endpoints:")
    print(f"  GET  /api/status  - Pipeline status (frontend polls this)")
    print(f"  POST /api/status  - Update status (pipeline pushes here)")
    print(f"  GET  /api/health  - Health check")
    print()

    server = HTTPServer(("0.0.0.0", PORT), StatusHandler)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print(f"\n\033[36m[API Server]\033[0m Shutting down.")
        server.shutdown()


if __name__ == "__main__":
    main()
