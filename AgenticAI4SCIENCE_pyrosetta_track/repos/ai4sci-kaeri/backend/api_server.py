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

import copy
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, TimeoutError as FuturesTimeoutError
from datetime import datetime, timezone
from http.server import HTTPServer, BaseHTTPRequestHandler
from pathlib import Path
from threading import Lock
import subprocess
import signal
import urllib.request
import urllib.error

# Analysis & validation modules (Task #2, #3)
_REPO_ROOT = Path(__file__).resolve().parent.parent
_EXP_LOG = _REPO_ROOT / "runs" / "pyrosetta_flow" / "experiment_log.jsonl"
MAX_VALIDATION_BATCH = 50  # Guard against unbounded validation requests
_VALIDATION_TIMEOUT_SEC = 30  # Timeout for validation subprocess
_validation_executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="validation")

# Ensure project root is importable (moved from _load_experiment_records per review)
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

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
            return copy.deepcopy(_cache)

    try:
        raw = STATUS_FILE.read_text(encoding="utf-8")
        data = json.loads(raw)
        with _cache_lock:
            _cache = data
            _cache_mtime = mtime
        return copy.deepcopy(data)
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


VALIDATION_DIR = Path(os.environ.get(
    "PIPELINE_VALIDATION_DIR",
    str(Path(__file__).parent.parent / "runs" / "pyrosetta_flow" / "09_validation"),
))


def _validate_candidates(candidate_ids: list[str], run_id: str | None = None) -> dict:
    """Run rule-based pharmacological validation on selected candidates.

    Reads pipeline status (live or archived) to get candidate data, applies
    QC rules, and saves results to the validation directory.
    """
    # If run_id specified, read from archived dashboard; otherwise live status
    if run_id:
        archive_path = ARCHIVE_DIR / f"{run_id}_dashboard.json"
        if archive_path.exists():
            data = json.loads(archive_path.read_text(encoding="utf-8"))
            all_candidates = data.get("candidates", [])
        else:
            all_candidates = []
    else:
        status = _read_status()
        all_candidates = status.get("candidates", [])
    cand_map = {c["id"]: c for c in all_candidates}

    results = []
    for cid in candidate_ids:
        cand = cand_map.get(cid)
        if cand is None:
            results.append({"id": cid, "validation": "not_found", "checks": []})
            continue

        checks = []
        ddg = float(cand.get("ddG", 999.0))
        clash = float(cand.get("clashScore", 999.0))
        total = float(cand.get("totalScore", 0.0))

        checks.append({
            "rule": "ddG <= -5.0 kcal/mol",
            "value": ddg,
            "passed": ddg <= -5.0,
        })
        checks.append({
            "rule": "clashScore <= 10",
            "value": clash,
            "passed": clash <= 10.0,
        })
        checks.append({
            "rule": "totalScore <= -300 REU",
            "value": total,
            "passed": total <= -300.0,
        })

        all_passed = all(c["passed"] for c in checks)
        results.append({
            "id": cid,
            "validation": "pass" if all_passed else "fail",
            "checks": checks,
        })

    # Save results to disk
    VALIDATION_DIR.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    out_path = VALIDATION_DIR / f"validation_{ts}.json"
    out_path.write_text(
        json.dumps({"timestamp": ts, "results": results}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    return {"results": results, "saved_to": str(out_path)}


# ---------------------------------------------------------------------------
# Analysis & Math Validation helpers (Task #2, #3)
# ---------------------------------------------------------------------------

def _load_experiment_records() -> list:
    """Load experiment records from the canonical JSONL log."""
    from pyrosetta_flow.ranking import load_experiment_records
    return load_experiment_records(_EXP_LOG)


def _serve_or_compute_analysis(name: str) -> dict:
    """Serve pre-computed analysis JSON, falling back to on-the-fly computation."""
    cached = VALIDATION_DIR / f"analysis_{name}.json"
    if cached.exists():
        try:
            return json.loads(cached.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass
    # Compute on the fly
    from backend.analysis import (
        convergence_by_iteration,
        cross_run_variance,
        rank_stability,
        gate_distribution,
        candidate_evidence,
        compute_full_analysis,
    )
    records = _load_experiment_records()
    funcs = {
        "convergence": lambda: convergence_by_iteration(records),
        "cross_run_variance": lambda: cross_run_variance(records),
        "rank_stability": lambda: rank_stability(records),
        "gate_distribution": lambda: gate_distribution(records),
        "candidate_evidence": lambda: candidate_evidence(records),
        "summary": lambda: compute_full_analysis(records),
    }
    fn = funcs.get(name)
    if fn is None:
        return {"error": f"Unknown analysis: {name}"}
    return fn()


def _refresh_all_analysis() -> dict:
    """Re-compute all analyses from experiment_log.jsonl and persist."""
    from backend.analysis import (
        convergence_by_iteration,
        cross_run_variance,
        rank_stability,
        gate_distribution,
        candidate_evidence,
        compute_full_analysis,
    )
    records = _load_experiment_records()
    VALIDATION_DIR.mkdir(parents=True, exist_ok=True)

    outputs = {
        "convergence": convergence_by_iteration(records),
        "cross_run_variance": cross_run_variance(records),
        "rank_stability": rank_stability(records),
        "gate_distribution": gate_distribution(records),
        "candidate_evidence": candidate_evidence(records),
        "summary": compute_full_analysis(records),
    }
    for name, data in outputs.items():
        path = VALIDATION_DIR / f"analysis_{name}.json"
        path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")

    return {"refreshed": list(outputs.keys()), "directory": str(VALIDATION_DIR)}


def _compute_sar_pssm() -> dict:
    """Compute SAR PSSM from experiment records."""
    from backend.sar_analysis import compute_sar_pssm, compute_epistasis_pairs
    records = _load_experiment_records()
    pssm_result = compute_sar_pssm(records)
    pssm_result["epistasis_pairs"] = compute_epistasis_pairs(records)
    return pssm_result


def _run_math_validation_sync(body: dict) -> dict:
    """Run selective math validation (synchronous worker)."""
    from backend.validation_facade import validate_batch
    sequences = body.get("candidate_sequences", [])
    top_k = body.get("top_k", 3)  # Default capped to 3 due to high ddG noise
    if not isinstance(sequences, list) or not sequences:
        return {"error": "candidate_sequences must be a non-empty array of sequence strings"}
    if len(sequences) > MAX_VALIDATION_BATCH:
        return {"error": f"Too many sequences ({len(sequences)}). Max batch size is {MAX_VALIDATION_BATCH}."}

    records = _load_experiment_records()
    result = validate_batch(sequences, records, top_k=top_k)

    # Persist to validation_status.json (NEVER STATUS_FILE -- R6 constraint)
    VALIDATION_DIR.mkdir(parents=True, exist_ok=True)
    latest = VALIDATION_DIR / "validation_results.json"
    latest.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    # Append to history
    history = VALIDATION_DIR / "validation_history.jsonl"
    with history.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(result, ensure_ascii=False) + "\n")

    return result


def _run_math_validation(body: dict) -> dict:
    """Run math validation in background thread with timeout guard."""
    future = _validation_executor.submit(_run_math_validation_sync, body)
    try:
        return future.result(timeout=_VALIDATION_TIMEOUT_SEC)
    except FuturesTimeoutError:
        future.cancel()
        return {"error": f"Validation timed out after {_VALIDATION_TIMEOUT_SEC}s"}


def _get_last_validation_results() -> dict:
    """Return the most recent math validation results."""
    latest = VALIDATION_DIR / "validation_results.json"
    if latest.exists():
        try:
            return json.loads(latest.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass
    return {"error": "No validation results found. Run POST /api/validation/run first."}


# ---------------------------------------------------------------------------
# Experiment control state (Task #3 UI)
# ---------------------------------------------------------------------------

_experiment_lock = Lock()
_experiment_proc: subprocess.Popen | None = None
_experiment_run_id: str | None = None

_DEFAULT_EXPERIMENT_CONFIG = {
    "max_iterations": 5,
    "n_candidates": 8,
    "top_k": 5,
    "llm_model": "qwen3:8b",
    "objective_mode": "auto",
}


def _get_experiment_config() -> dict:
    return dict(_DEFAULT_EXPERIMENT_CONFIG)


def _list_ollama_models() -> dict:
    """Query local Ollama for available models."""
    try:
        req = urllib.request.Request("http://localhost:11434/api/tags", method="GET")
        with urllib.request.urlopen(req, timeout=5) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            models = [m.get("name", "") for m in data.get("models", [])]
            return {"models": models}
    except (urllib.error.URLError, OSError, json.JSONDecodeError):
        return {"models": ["qwen3:8b"], "error": "Ollama not reachable, showing default"}


def _resolve_bio_tools_python() -> str:
    """Find the bio-tools conda env Python for running experiments."""
    for base in [
        Path.home() / "miniforge3",
        Path.home() / "miniconda3",
        Path.home() / "anaconda3",
    ]:
        p = base / "envs" / "bio-tools" / "bin" / "python"
        if p.exists():
            return str(p)
    return sys.executable  # fallback


def _start_experiment(config: dict) -> dict:
    global _experiment_proc, _experiment_run_id
    with _experiment_lock:
        if _experiment_proc is not None and _experiment_proc.poll() is None:
            return {"error": "Experiment already running", "run_id": _experiment_run_id}

        run_id = f"sst14_mutdock_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}"
        _experiment_run_id = run_id

        template_pdb = str(_REPO_ROOT / "data" / "fold_test1_model_0.pdb")
        python_bin = _resolve_bio_tools_python()

        cmd = [
            python_bin,
            str(_REPO_ROOT / "scripts" / "run_pyrosetta_flow.py"),
            "--input", template_pdb,
            "--max-iterations", str(config.get("max_iterations", 5)),
            "--n-candidates", str(config.get("n_candidates", 8)),
            "--top-k", str(config.get("top_k", 5)),
            "--llm-model", str(config.get("llm_model", "qwen3:8b")),
            "--planner-mode", "pyrosetta-only",
        ]

        # Pass feature toggles as env vars so runner can check them
        features = config.get("features", {})
        env = os.environ.copy()
        for feat_key, feat_val in features.items():
            env[f"FEAT_{feat_key.upper()}"] = "1" if feat_val else "0"

        try:
            _experiment_proc = subprocess.Popen(
                cmd,
                cwd=str(_REPO_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                preexec_fn=os.setsid,
                env=env,
            )
            return {"status": "started", "run_id": run_id, "pid": _experiment_proc.pid}
        except (OSError, FileNotFoundError) as exc:
            _experiment_proc = None
            return {"error": f"Failed to start: {exc}"}


def _stop_experiment() -> dict:
    global _experiment_proc, _experiment_run_id
    with _experiment_lock:
        if _experiment_proc is None or _experiment_proc.poll() is not None:
            _experiment_proc = None
            return {"status": "not_running"}
        try:
            os.killpg(os.getpgid(_experiment_proc.pid), signal.SIGTERM)
            _experiment_proc.wait(timeout=10)
        except (ProcessLookupError, subprocess.TimeoutExpired):
            try:
                os.killpg(os.getpgid(_experiment_proc.pid), signal.SIGKILL)
            except ProcessLookupError:
                pass
        run_id = _experiment_run_id
        _experiment_proc = None
        _experiment_run_id = None
        return {"status": "stopped", "run_id": run_id}


def _experiment_status() -> dict:
    with _experiment_lock:
        if _experiment_proc is None:
            return {"running": False, "run_id": None}
        if _experiment_proc.poll() is not None:
            return {"running": False, "run_id": _experiment_run_id, "exit_code": _experiment_proc.returncode}
        return {"running": True, "run_id": _experiment_run_id, "pid": _experiment_proc.pid}


def _compute_admet_single(sequence: str) -> dict:
    """Compute combined ADMET + nephrotox for a single sequence."""
    import re
    # Validate: only standard amino acid letters
    seq = sequence.upper().strip()
    if not seq or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq):
        return {"error": f"Invalid amino acid sequence: {sequence!r}"}
    from backend.admet import compute_admet_full
    return compute_admet_full(seq)


def _compute_admet_batch(sequences: list[str]) -> dict:
    """Compute ADMET + nephrotox for a batch of sequences."""
    if not isinstance(sequences, list) or not sequences:
        return {"error": "sequences must be a non-empty array of strings"}
    if len(sequences) > MAX_VALIDATION_BATCH:
        return {"error": f"Too many sequences ({len(sequences)}). Max batch size is {MAX_VALIDATION_BATCH}."}
    results = [_compute_admet_single(s) for s in sequences]
    return {"results": results}


def _compute_pharmacology_batch(sequences: list[str], reference: str = "AGCKNFFWKTFTSC") -> dict:
    """Compute all 13 pharmacological properties for a batch of sequences."""
    if not isinstance(sequences, list) or not sequences:
        return {"error": "sequences must be a non-empty array of strings"}
    if len(sequences) > MAX_VALIDATION_BATCH:
        return {"error": f"Too many sequences ({len(sequences)}). Max batch size is {MAX_VALIDATION_BATCH}."}
    from backend.pharmacology import compute_pharmacology
    results = [compute_pharmacology(s, reference) for s in sequences]
    return {"results": results}


def _serve_pdb(rel_path: str) -> tuple[bytes, str] | None:
    """Serve a PDB file. Returns (data, content_type) or None."""
    base_runs = _REPO_ROOT / "runs"
    base_data = _REPO_ROOT / "data"

    # Try runs/ first, then data/
    for base in (base_runs, base_data):
        file_path = (base / rel_path).resolve()
        # Security: ensure path stays within allowed directory (C1 fix)
        try:
            file_path.relative_to(base.resolve())
        except ValueError:
            continue
        # Block symlinks that could escape the allowed directory
        if file_path.is_symlink():
            continue
        if not file_path.suffix.lower() == ".pdb":
            continue
        if file_path.exists() and file_path.is_file():
            return file_path.read_bytes(), "chemical/x-pdb"
    return None


class StatusHandler(BaseHTTPRequestHandler):
    """Handles GET /api/status, POST /api/status, GET /api/runs, POST /api/validate/selected."""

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
        # --- Analysis endpoints (Task #2) ---
        elif self.path == "/api/analysis/convergence":
            self._send_json(_serve_or_compute_analysis("convergence"))
        elif self.path == "/api/analysis/rank-stability":
            self._send_json(_serve_or_compute_analysis("rank_stability"))
        elif self.path == "/api/analysis/gate-distribution":
            self._send_json(_serve_or_compute_analysis("gate_distribution"))
        elif self.path == "/api/analysis/candidate-evidence":
            self._send_json(_serve_or_compute_analysis("candidate_evidence"))
        elif self.path == "/api/analysis/cross-run-variance":
            self._send_json(_serve_or_compute_analysis("cross_run_variance"))
        elif self.path == "/api/analysis/summary":
            self._send_json(_serve_or_compute_analysis("summary"))
        # --- SAR PSSM endpoint ---
        elif self.path == "/api/analysis/sar-pssm":
            self._send_json(_compute_sar_pssm())
        # --- Validation endpoints ---
        elif self.path == "/api/validation/results":
            self._send_json(_get_last_validation_results())
        elif self.path == "/api/validation/criteria":
            from backend.validation_facade import get_criteria_registry
            self._send_json(get_criteria_registry())
        # --- Experiment control endpoints (Task #3 UI) ---
        elif self.path == "/api/experiment/config":
            self._send_json(_get_experiment_config())
        elif self.path == "/api/experiment/models":
            self._send_json(_list_ollama_models())
        elif self.path == "/api/experiment/status":
            self._send_json(_experiment_status())
        # --- ADMET + Nephrotoxicity (Task #3 ADMET) ---
        elif self.path.startswith("/api/admet/"):
            seq = self.path[len("/api/admet/"):]
            if seq:
                self._send_json(_compute_admet_single(seq))
            else:
                self.send_error(400, "Missing sequence in URL path")
        # --- PDB structure serving (Task #4) ---
        elif self.path.startswith("/api/structures/"):
            self._serve_pdb_file(self.path[len("/api/structures/"):])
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
        elif self.path == "/api/validate/selected":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                ids = data.get("candidate_ids", [])
                run_id = data.get("run_id")  # optional: archive run_id
                if not isinstance(ids, list) or not ids:
                    self.send_error(400, "candidate_ids must be a non-empty array")
                    return
                result = _validate_candidates(ids, run_id=run_id)
                self._send_json(result)
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
        # --- Analysis refresh (Task #2) ---
        elif self.path == "/api/analysis/refresh":
            try:
                result = _refresh_all_analysis()
                self._send_json(result)
            except Exception as exc:
                self.send_error(500, str(exc))
        # --- Unified validation (pharmacology + statistical) ---
        elif self.path == "/api/validate/unified":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                from backend.validation_facade import validate_unified
                result = validate_unified(
                    sequences=data.get("sequences", []),
                    criteria=data.get("criteria"),
                    threshold_overrides=data.get("thresholds"),
                    reference=data.get("reference", "AGCKNFFWKTFTSC"),
                )
                self._send_json(result)
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
            except Exception as exc:
                self.send_error(500, str(exc))
        # --- Math validation (legacy) ---
        elif self.path == "/api/validation/run":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                result = _run_math_validation(data)
                if "error" in result:
                    self.send_error(400, result["error"])
                else:
                    self._send_json(result)
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
            except Exception as exc:
                self.send_error(500, str(exc))
        # --- Experiment control (Task #3 UI) ---
        elif self.path == "/api/experiment/run":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body) if body else {}
                result = _start_experiment(data)
                if "error" in result:
                    self._send_json(result)
                else:
                    self._send_json(result)
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
        elif self.path == "/api/experiment/stop":
            self._send_json(_stop_experiment())
        # --- ADMET batch (Task #3 ADMET) ---
        elif self.path == "/api/admet/batch":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                sequences = data.get("sequences", [])
                result = _compute_admet_batch(sequences)
                if "error" in result:
                    self.send_error(400, result["error"])
                else:
                    self._send_json(result)
            except (json.JSONDecodeError, OSError) as exc:
                self.send_error(400, str(exc))
        # --- Pharmacology full report ---
        elif self.path == "/api/pharmacology/batch":
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length)
            try:
                data = json.loads(body)
                sequences = data.get("sequences", [])
                reference = data.get("reference", "AGCKNFFWKTFTSC")
                result = _compute_pharmacology_batch(sequences, reference)
                if "error" in result:
                    self.send_error(400, result["error"])
                else:
                    self._send_json(result)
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

    def _serve_pdb_file(self, rel_path: str) -> None:
        """Serve a PDB structure file."""
        result = _serve_pdb(rel_path)
        if result is None:
            self.send_error(404, "PDB file not found")
            return
        data, content_type = result
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self._cors_headers()
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "public, max-age=60")
        self.end_headers()
        self.wfile.write(data)

    def _serve_image(self, rel_path: str) -> None:
        """Serve image files from the runs directory."""
        import mimetypes
        base = Path(__file__).parent.parent / "runs"
        file_path = (base / rel_path).resolve()
        # Security: ensure path stays within runs/ (C1 fix)
        try:
            file_path.relative_to(base.resolve())
        except ValueError:
            self.send_error(403, "Forbidden")
            return
        # Block symlinks that could escape the allowed directory
        if file_path.is_symlink():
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
