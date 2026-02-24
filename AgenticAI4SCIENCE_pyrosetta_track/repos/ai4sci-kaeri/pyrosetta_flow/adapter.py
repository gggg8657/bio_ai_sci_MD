from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Dict, List
import random

from .schema import CandidateResult, FlowConfig

AA_NO_CYS = list("ADEFGHIKLMNPQRSTVWY")


def notebook_mapping() -> List[Dict[str, str]]:
    """Notebook 단계와 파이프라인 모듈 단계의 대응표."""
    return [
        {"notebook": "SSTR2-SST14 구조 입력 준비", "pipeline": "validate_template_pose"},
        {"notebook": "SST14 변이 생성", "pipeline": "generate_random_mutant"},
        {"notebook": "mutate -> dock -> ddG 평가", "pipeline": "run_mutate_then_dock_iteration"},
        {"notebook": "후보 선별 + 다음 실험 가설", "pipeline": "run_planner_critic_loop"},
        {"notebook": "실험 요약 기록", "pipeline": "run_reporter_and_emit_artifacts"},
    ]


def validate_config(config: FlowConfig) -> None:
    if not Path(config.template_pdb).exists():
        raise FileNotFoundError(f"Template PDB not found: {config.template_pdb}")
    if config.n_candidates < 1:
        raise ValueError("n_candidates must be >= 1")
    if not config.design_positions:
        raise ValueError("design_positions must not be empty")


def generate_random_mutant(
    original_seq: str,
    design_positions: List[int],
    rng: random.Random,
    n_mutations: int | None = None,
) -> str:
    seq = list(original_seq)
    valid_positions = [p for p in design_positions if 1 <= p <= len(seq)]
    if not valid_positions:
        return original_seq
    if n_mutations is None:
        n_mutations = rng.randint(1, max(1, min(3, len(valid_positions))))
    mutate_positions = rng.sample(valid_positions, k=min(n_mutations, len(valid_positions)))
    for pos in mutate_positions:
        idx = pos - 1
        current = seq[idx]
        candidates = [aa for aa in AA_NO_CYS if aa != current]
        seq[idx] = rng.choice(candidates)
    return "".join(seq)


def candidate_to_dict(candidate: CandidateResult) -> Dict[str, object]:
    return asdict(candidate)


def choose_objective_mode(requested: str, iteration: int) -> str:
    if requested in {"ddg_only", "ddg_plus_constraints"}:
        return requested
    # auto mode: 초반 탐색은 ddg_only, 이후는 제약 포함
    return "ddg_only" if iteration == 1 else "ddg_plus_constraints"
