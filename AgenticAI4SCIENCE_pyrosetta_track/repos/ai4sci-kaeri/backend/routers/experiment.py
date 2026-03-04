"""Experiment control endpoints (start/stop/status/config)."""
from __future__ import annotations

import json
import logging
import os
import signal
import subprocess
import sys
import threading
import urllib.error
import urllib.request
from datetime import datetime, timezone

from fastapi import APIRouter, HTTPException

from backend.state import (
    REPO_ROOT,
    DEFAULT_EXPERIMENT_CONFIG,
    experiment_lock,
)
import backend.state as state

logger = logging.getLogger(__name__)
router = APIRouter()

# Max runtime in seconds (env-configurable, default 1 hour)
EXPERIMENT_MAX_RUNTIME = int(os.environ.get("EXPERIMENT_MAX_RUNTIME", "3600"))


def _reap_if_dead() -> None:
    """Clean up state if the experiment process has exited (zombie prevention)."""
    if state.experiment_proc is not None and state.experiment_proc.poll() is not None:
        state.experiment_proc = None


def _watchdog(pid: int, run_id: str, timeout: int) -> None:
    """Background thread that kills the experiment if it exceeds *timeout* seconds."""
    try:
        with experiment_lock:
            proc = state.experiment_proc
        if proc is None:
            return
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            logger.warning(
                "Experiment %s (pid %d) exceeded max runtime %ds — terminating",
                run_id, pid, timeout,
            )
            try:
                os.killpg(os.getpgid(pid), signal.SIGTERM)
                proc.wait(timeout=10)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(os.getpgid(pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
            with experiment_lock:
                if state.experiment_proc is proc:
                    state.experiment_proc = None
                    state.experiment_run_id = None
    except Exception:
        logger.exception("Watchdog error for experiment %s", run_id)


def _resolve_bio_tools_python() -> str:
    from pathlib import Path
    for base in [
        Path.home() / "miniforge3",
        Path.home() / "miniconda3",
        Path.home() / "anaconda3",
    ]:
        p = base / "envs" / "bio-tools" / "bin" / "python"
        if p.exists():
            return str(p)
    return sys.executable


@router.get("/experiment/config")
def get_config():
    return dict(DEFAULT_EXPERIMENT_CONFIG)


@router.get("/experiment/models")
def list_models():
    try:
        req = urllib.request.Request("http://localhost:11434/api/tags", method="GET")
        with urllib.request.urlopen(req, timeout=5) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            models = [m.get("name", "") for m in data.get("models", [])]
            return {"models": models}
    except (urllib.error.URLError, OSError, json.JSONDecodeError):
        return {"models": ["qwen3:8b"], "error": "Ollama not reachable, showing default"}


@router.get("/experiment/status")
def get_status():
    with experiment_lock:
        _reap_if_dead()
        if state.experiment_proc is None:
            return {"running": False, "run_id": state.experiment_run_id}
        return {
            "running": True,
            "run_id": state.experiment_run_id,
            "pid": state.experiment_proc.pid,
        }


@router.post("/experiment/run")
def start_experiment(config: dict | None = None):
    config = config or {}
    with experiment_lock:
        # Reap zombie before checking — avoids "already running" false positive
        _reap_if_dead()

        if state.experiment_proc is not None:
            return {"error": "Experiment already running", "run_id": state.experiment_run_id}

        run_id = f"sst14_mutdock_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}"
        state.experiment_run_id = run_id

        template_pdb = str(REPO_ROOT / "data" / "fold_test1_model_0.pdb")
        python_bin = _resolve_bio_tools_python()

        cmd = [
            python_bin,
            str(REPO_ROOT / "scripts" / "run_pyrosetta_flow.py"),
            "--input", template_pdb,
            "--max-iterations", str(config.get("max_iterations", 5)),
            "--n-candidates", str(config.get("n_candidates", 8)),
            "--top-k", str(config.get("top_k", 5)),
            "--llm-model", str(config.get("llm_model", "qwen3:8b")),
            "--planner-mode", "pyrosetta-only",
        ]

        features = config.get("features", {})
        env = os.environ.copy()
        for feat_key, feat_val in features.items():
            env[f"FEAT_{feat_key.upper()}"] = "1" if feat_val else "0"

        try:
            state.experiment_proc = subprocess.Popen(
                cmd,
                cwd=str(REPO_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                preexec_fn=os.setsid,
                env=env,
            )
            pid = state.experiment_proc.pid

            # Launch watchdog thread to enforce max runtime
            max_runtime = int(config.get("max_runtime", EXPERIMENT_MAX_RUNTIME))
            threading.Thread(
                target=_watchdog,
                args=(pid, run_id, max_runtime),
                daemon=True,
                name=f"exp-watchdog-{run_id}",
            ).start()

            return {
                "status": "started",
                "run_id": run_id,
                "pid": pid,
                "max_runtime": max_runtime,
            }
        except (OSError, FileNotFoundError) as exc:
            state.experiment_proc = None
            raise HTTPException(status_code=500, detail=f"Failed to start: {exc}")


@router.post("/experiment/stop")
def stop_experiment():
    with experiment_lock:
        _reap_if_dead()
        if state.experiment_proc is None:
            return {"status": "not_running"}
        try:
            os.killpg(os.getpgid(state.experiment_proc.pid), signal.SIGTERM)
            state.experiment_proc.wait(timeout=10)
        except (ProcessLookupError, subprocess.TimeoutExpired):
            try:
                os.killpg(os.getpgid(state.experiment_proc.pid), signal.SIGKILL)
            except ProcessLookupError:
                pass
        run_id = state.experiment_run_id
        state.experiment_proc = None
        state.experiment_run_id = None
        return {"status": "stopped", "run_id": run_id}
