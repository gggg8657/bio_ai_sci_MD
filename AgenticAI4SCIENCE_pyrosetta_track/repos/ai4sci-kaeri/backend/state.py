"""
Shared application state
=========================
Holds mutable singletons (cache, locks, process handles) shared across routers.
Avoids global state scattered in handler classes.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
from pathlib import Path
from threading import Lock
from concurrent.futures import ThreadPoolExecutor

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parent.parent

STATUS_FILE = Path(os.environ.get(
    "PIPELINE_STATUS_FILE",
    "/tmp/ag_pipeline_status.json",
))
ARCHIVE_DIR = Path(os.environ.get(
    "PIPELINE_ARCHIVE_DIR",
    str(REPO_ROOT / "runs" / "pyrosetta_flow" / "archives"),
))
VALIDATION_DIR = Path(os.environ.get(
    "PIPELINE_VALIDATION_DIR",
    str(REPO_ROOT / "runs" / "pyrosetta_flow" / "09_validation"),
))
EXP_LOG = REPO_ROOT / "runs" / "pyrosetta_flow" / "experiment_log.jsonl"

PORT = int(os.environ.get("API_PORT", "8787"))

# Ensure project root is importable
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# ---------------------------------------------------------------------------
# Status file cache
# ---------------------------------------------------------------------------
_cache_lock = Lock()
_cache: dict = {}
_cache_mtime: float = 0.0


def read_status() -> dict:
    """Read status JSON with file-level caching."""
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


# ---------------------------------------------------------------------------
# Constants / limits
# ---------------------------------------------------------------------------
MAX_VALIDATION_BATCH = 50
VALIDATION_TIMEOUT_SEC = 30

validation_executor = ThreadPoolExecutor(
    max_workers=1, thread_name_prefix="validation",
)

# ---------------------------------------------------------------------------
# Experiment process state
# ---------------------------------------------------------------------------
experiment_lock = Lock()
experiment_proc: subprocess.Popen | None = None
experiment_run_id: str | None = None

DEFAULT_EXPERIMENT_CONFIG = {
    "max_iterations": 5,
    "n_candidates": 8,
    "top_k": 5,
    "llm_model": "qwen3:8b",
    "objective_mode": "auto",
}

# ---------------------------------------------------------------------------
# Runtime settings (mutable, updated via /api/settings)
# ---------------------------------------------------------------------------
runtime_settings: dict = {
    "execution_strategy": "sequential",
    "max_iterations": 5,
    "n_candidates": 8,
    "top_k": 5,
    "llm_model": "qwen3:8b",
    "nim_api_key": os.environ.get("NVIDIA_NIM_API_KEY", ""),
    "nim_endpoint_mode": "cloud",
    "validation_n_trials": 10,
}
