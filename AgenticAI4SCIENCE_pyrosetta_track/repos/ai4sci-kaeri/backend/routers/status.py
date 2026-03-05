"""Status & health endpoints."""
from __future__ import annotations

import json
import time
from typing import Any, Optional

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from backend.state import STATUS_FILE, ARCHIVE_DIR, read_status

router = APIRouter()


class PipelineStatusUpdate(BaseModel):
    """Request body for POST /api/status — pipeline status push."""
    phase: Optional[str] = Field(None, description="Current pipeline phase")
    iteration: Optional[int] = Field(None, ge=0, description="Current iteration number")
    total_iterations: Optional[int] = Field(None, ge=0)
    candidates: Optional[list[dict[str, Any]]] = Field(None, description="Candidate list")
    started_at: Optional[str] = None
    completed: Optional[bool] = None
    run_id: Optional[str] = None
    agent_states: Optional[dict[str, Any]] = None

    model_config = {"extra": "allow"}


@router.get("/status")
def get_status():
    return read_status()


@router.get("/health")
def health():
    return {"status": "ok", "timestamp": time.time()}


@router.post("/status")
def post_status(data: PipelineStatusUpdate):
    try:
        STATUS_FILE.write_text(
            json.dumps(data.model_dump(exclude_none=False), ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        return {"ok": True}
    except OSError as exc:
        raise HTTPException(status_code=400, detail=str(exc))


@router.get("/runs")
def list_runs():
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
                "best_ddg": min(
                    (c.get("ddG", 999) for c in data.get("candidates", [])),
                    default=None,
                ),
                "label": data.get("label"),
                "llm_model": data.get("llm_model", ""),
            })
        except (json.JSONDecodeError, OSError):
            continue
    return {"runs": runs}


@router.get("/runs/{run_id}")
def get_archived_run(run_id: str):
    archive_path = (ARCHIVE_DIR / f"{run_id}_dashboard.json").resolve()
    if not str(archive_path).startswith(str(ARCHIVE_DIR.resolve())):
        raise HTTPException(status_code=400, detail="Invalid run_id")
    if not archive_path.exists():
        raise HTTPException(status_code=404, detail=f"Run {run_id} not found")
    try:
        return json.loads(archive_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError) as exc:
        raise HTTPException(status_code=500, detail=str(exc))
