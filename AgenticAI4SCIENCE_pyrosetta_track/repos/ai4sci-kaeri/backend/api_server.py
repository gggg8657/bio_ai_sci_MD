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
import subprocess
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
ROOT_DIR = Path(__file__).resolve().parent.parent

_cache_lock = Lock()
_cache: dict = {}
_cache_mtime: float = 0.0
_process_lock = Lock()
_run_process: subprocess.Popen | None = None
_run_log_path: Path = ROOT_DIR / "runs" / "live_demo" / "latest_run.log"
_run_log_handle = None


def _build_run_command(payload: dict) -> list[str]:
    pipeline_mode = str(payload.get("pipeline_mode", "nim"))
    max_iterations = int(payload.get("max_iterations", 10))
    llm_provider = str(payload.get("llm_provider", "ollama"))
    llm_model = str(payload.get("llm_model", "gemma3:1b"))
    llm_base_url = payload.get("llm_base_url")
    llm_timeout = payload.get("llm_timeout")
    run_id = payload.get("run_id")

    if pipeline_mode == "pyrosetta":
        # PyRosetta flow: standalone mutate-then-dock loop (no NIM API needed)
        n_candidates = int(payload.get("n_candidates", 8))
        seed_base = int(payload.get("seed_base", 1000))
        conda_env = str(payload.get("conda_env", "bio-tools"))
        template_pdb = str(payload.get("template_pdb",
            str(ROOT_DIR / "data" / "fold_test1_model_0.pdb")))
        objective_mode = str(payload.get("objective_mode", "auto"))
        top_k = int(payload.get("top_k", 5))
        rosetta_ddg_max = float(payload.get("rosetta_ddg_max", -5.0))
        rosetta_clash_max = int(payload.get("rosetta_clash_max", 10))
        planner_mode = str(payload.get("planner_mode", "pyrosetta-only"))

        cmd = [
            sys.executable,
            str(ROOT_DIR / "scripts" / "run_pyrosetta_flow.py"),
            "--input", template_pdb,
            "--max-iterations", str(max(1, max_iterations)),
            "--n-candidates", str(max(1, n_candidates)),
            "--seed-base", str(seed_base),
            "--conda-env", conda_env,
            "--objective-mode", objective_mode,
            "--top-k", str(max(1, top_k)),
            "--rosetta-ddg-max", str(rosetta_ddg_max),
            "--rosetta-clash-max", str(rosetta_clash_max),
            "--planner-mode", planner_mode,
        ]
        return cmd

    # Default: NIM API pipeline
    cmd = [
        sys.executable,
        str(ROOT_DIR / "run_pipeline_live.py"),
        "--max-iterations",
        str(max(1, max_iterations)),
        "--llm-provider",
        llm_provider,
        "--llm-model",
        llm_model,
    ]
    if llm_base_url:
        cmd.extend(["--llm-base-url", str(llm_base_url)])
    if llm_timeout is not None:
        cmd.extend(["--llm-timeout", str(int(llm_timeout))])
    if run_id:
        cmd.extend(["--run-id", str(run_id)])
    return cmd


def _start_pipeline_process(payload: dict) -> dict:
    global _run_process, _run_log_handle
    with _process_lock:
        if _run_process and _run_process.poll() is None:
            return {"ok": False, "error": "already_running", "pid": _run_process.pid}

        _run_log_path.parent.mkdir(parents=True, exist_ok=True)
        cmd = _build_run_command(payload)
        if _run_log_handle:
            try:
                _run_log_handle.close()
            except OSError:
                pass
        _run_log_handle = _run_log_path.open("ab")
        _run_process = subprocess.Popen(
            cmd,
            cwd=str(ROOT_DIR),
            stdout=_run_log_handle,
            stderr=subprocess.STDOUT,
            creationflags=0,
        )
        return {"ok": True, "pid": _run_process.pid, "cmd": cmd, "log": str(_run_log_path)}


def _stop_pipeline_process() -> dict:
    global _run_process, _run_log_handle
    with _process_lock:
        if not _run_process or _run_process.poll() is not None:
            return {"ok": False, "error": "not_running"}
        _run_process.terminate()
        try:
            _run_process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            _run_process.kill()
        if _run_log_handle:
            try:
                _run_log_handle.close()
            except OSError:
                pass
            _run_log_handle = None
        return {"ok": True}


def _pipeline_process_status() -> dict:
    global _run_log_handle
    with _process_lock:
        if not _run_process:
            return {"running": False, "pid": None}
        if _run_process.poll() is not None and _run_log_handle:
            try:
                _run_log_handle.close()
            except OSError:
                pass
            _run_log_handle = None
        return {
            "running": _run_process.poll() is None,
            "pid": _run_process.pid,
            "returncode": _run_process.poll(),
            "log": str(_run_log_path),
        }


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


class StatusHandler(BaseHTTPRequestHandler):
    """Handles GET /api/status and POST /api/status."""

    def do_GET(self) -> None:
        if self.path == "/api/status":
            self._send_json(_read_status())
        elif self.path == "/api/run/status":
            self._send_json(_pipeline_process_status())
        elif self.path == "/api/health":
            self._send_json({"status": "ok", "timestamp": time.time()})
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
        elif self.path == "/api/run/start":
            payload = self._read_json_body()
            if payload is None:
                return
            result = _start_pipeline_process(payload)
            self._send_json(result)
        elif self.path == "/api/run/stop":
            self._send_json(_stop_pipeline_process())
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

    def _read_json_body(self) -> dict | None:
        content_length = int(self.headers.get("Content-Length", 0))
        raw = self.rfile.read(content_length) if content_length > 0 else b"{}"
        try:
            return json.loads(raw)
        except json.JSONDecodeError as exc:
            self.send_error(400, str(exc))
            return None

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
    print(f"  GET  /api/run/status  - Pipeline process status")
    print(f"  POST /api/run/start  - Start pipeline run")
    print(f"  POST /api/run/stop   - Stop current run")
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
