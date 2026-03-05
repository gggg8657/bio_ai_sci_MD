from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List
import json


@dataclass
class FlowConfig:
    template_pdb: str
    original_sequence: str = "AGCKNFFWKTFTSC"
    design_positions: List[int] = field(
        default_factory=lambda: [1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14]
    )
    n_candidates: int = 8
    seed_base: int = 1000
    conda_env: str = "bio-tools"
    output_dir: str = "runs/pyrosetta_flow"
    peptide_chain: int = 1  # Chain A = SST14 peptide (14aa)
    max_iterations: int = 2
    top_k: int = 5
    objective_mode: str = "auto"  # auto | ddg_only | ddg_plus_constraints
    rosetta_ddg_max: float = -5.0
    rosetta_clash_max: int = 10
    planner_mode: str = "pyrosetta_only"  # default | pyrosetta_only
    max_parallel_workers: int = 4  # Max parallel FlexPepDock processes
    llm_model_override: str | None = None  # CLI/env override for LLM model name
    script_timeout: int = 300  # Subprocess timeout in seconds
    n_baseline_trials: int = 3  # Best-of-N baseline refinement trials
    convergence_window_size: int = 3  # ConvergenceDetector window
    convergence_significance: float = 0.05  # Mann-Whitney U significance level
    bandit_n_focus: int = 3  # Thompson sampling focus positions
    max_dedup_trials: int = 50  # Max trials before accepting duplicate
    max_random_mutations: int = 3  # Max simultaneous random mutations per candidate
    validation_n_trials: int = 1  # Multi-trial validation (1=off, 10=paper standard)
    validation_max_workers: int = 4  # Parallel workers for validation trials
    validation_early_stop_cv: float = 0.15  # CV threshold for early stopping (0=disabled)


@dataclass
class CandidateResult:
    iteration: int
    candidate_id: str
    sequence: str
    ddg: float
    total_score: float
    clash_score: float
    source: str = "mutate_then_dock"
    selected: bool = False
    objective_mode: str = "ddg_only"
    fail_reason: str = ""


@dataclass
class IterationSummary:
    iteration: int
    run_id: str
    hypothesis: str
    objective_mode: str
    n_candidates: int
    best_ddg: float
    mean_ddg: float
    selected_ids: List[str] = field(default_factory=list)
    critic_hypothesis: str = ""
    report_paths: Dict[str, str] = field(default_factory=dict)


@dataclass
class FlowArtifacts:
    created_at: str
    run_id: str
    config: Dict[str, Any]
    notebook_mapping: List[Dict[str, str]]
    baseline: Dict[str, Any]
    iterations: List[Dict[str, Any]]
    final_candidates: List[Dict[str, Any]]
    summary: Dict[str, Any]

    @classmethod
    def from_parts(
        cls,
        run_id: str,
        config: FlowConfig,
        notebook_mapping: List[Dict[str, str]],
        baseline: Dict[str, Any],
        iterations: List[Dict[str, Any]],
        final_candidates: List[Dict[str, Any]],
        summary: Dict[str, Any],
    ) -> "FlowArtifacts":
        return cls(
            created_at=datetime.now(timezone.utc).isoformat(),
            run_id=run_id,
            config=asdict(config),
            notebook_mapping=notebook_mapping,
            baseline=baseline,
            iterations=iterations,
            final_candidates=final_candidates,
            summary=summary,
        )

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def write_json(self, path: str) -> None:
        output_path = Path(path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(
            json.dumps(self.to_dict(), indent=2, ensure_ascii=False),
            encoding="utf-8",
        )
