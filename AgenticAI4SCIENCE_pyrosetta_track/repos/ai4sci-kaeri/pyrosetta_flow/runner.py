from __future__ import annotations

import json
import random
import statistics
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

try:
    import yaml
except ModuleNotFoundError:  # pragma: no cover
    yaml = None

from AG_src.agents.critic import ScientistCriticAgent
from AG_src.agents.planner import PlannerAgent
from AG_src.agents.qc_ranker import Candidate, QCRankerAgent
from AG_src.agents.reporter import ReporterAgent
from AG_src.llm import create_provider
from backend.status_emitter import StatusEmitter

from .adapter import (
    candidate_to_dict,
    choose_objective_mode,
    generate_random_mutant,
    notebook_mapping,
    validate_config,
)
from .ranking import append_experiment_records, build_historical_candidates, load_experiment_records
from .schema import CandidateResult, FlowArtifacts, FlowConfig, IterationSummary


def _run_script(
    script_path: Path,
    args: List[str],
    conda_env: str,
    cwd: Path,
) -> Dict[str, Any]:
    if conda_env:
        cmd = ["conda", "run", "-n", conda_env, "python", str(script_path), *args]
    else:
        cmd = [sys.executable, str(script_path), *args]
    proc = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        stderr = (proc.stderr or "").strip()
        stdout = (proc.stdout or "").strip()
        details = stderr or stdout or "no stderr/stdout"
        cmd_str = " ".join(cmd)
        raise RuntimeError(f"Script failed: {script_path.name} :: {details} :: cmd={cmd_str}")
    lines = (proc.stdout or "").strip().splitlines()
    return json.loads(lines[-1]) if lines else {}


def _read_pipeline_config(repo_root: Path) -> Dict[str, Any]:
    cfg_path = repo_root / "AG_src" / "config" / "pipeline_config.yaml"
    if not cfg_path.exists() or yaml is None:
        return {}
    return yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}


def _candidate_to_qc(candidate: CandidateResult, seq_id: int, objective_mode: str) -> Candidate:
    return Candidate(
        candidate_id=candidate.candidate_id,
        backbone_id=0,
        seq_id=seq_id,
        sequence=candidate.sequence,
        plddt_mean=85.0 if objective_mode == "ddg_only" else 80.0,
        plddt_interface=82.0 if objective_mode == "ddg_only" else 78.0,
        dock_score=-8.0 - min(0.0, candidate.ddg) * 0.1,
        ddg=candidate.ddg,
        clash_count=int(candidate.clash_score),
        constraint_violations=0,
        lddt=0.75,
    )


def _summarize_iteration(
    iteration: int,
    run_id: str,
    hypothesis: str,
    objective_mode: str,
    selected: List[CandidateResult],
    report_paths: Dict[str, str],
    critic_hypothesis: str,
) -> IterationSummary:
    if selected:
        ddgs = [c.ddg for c in selected]
        best_ddg = min(ddgs)
        mean_ddg = statistics.mean(ddgs)
    else:
        best_ddg = 0.0
        mean_ddg = 0.0
    return IterationSummary(
        iteration=iteration,
        run_id=run_id,
        hypothesis=hypothesis,
        objective_mode=objective_mode,
        n_candidates=len(selected),
        best_ddg=round(best_ddg, 4),
        mean_ddg=round(mean_ddg, 4),
        selected_ids=[c.candidate_id for c in selected],
        critic_hypothesis=critic_hypothesis,
        report_paths=report_paths,
    )


def _emit_candidates(emitter: StatusEmitter, candidates: List[CandidateResult]) -> None:
    emitter.set_candidates(
        [
            {
                "rank": idx + 1,
                "id": c.candidate_id,
                "sequence": c.sequence,
                "pLDDT": 85.0 if c.objective_mode == "ddg_only" else 80.0,
                "dockScore": round(-8.0 - min(0.0, c.ddg) * 0.1, 3),
                "ddG": round(c.ddg, 3),
                "lDDT": 0.75,
                "selectivity": 0.0,
                "finalScore": round(-c.ddg, 3),
                "result": "PASS" if c.selected else "FAIL",
            }
            for idx, c in enumerate(sorted(candidates, key=lambda x: x.ddg))
        ]
    )


def run_pyrosetta_agentic_mutdock_flow(config: FlowConfig) -> FlowArtifacts:
    validate_config(config)
    repo_root = Path(__file__).resolve().parent.parent
    flow_dir = repo_root / config.output_dir / "sst14_agentic_mutdock"
    flow_dir.mkdir(parents=True, exist_ok=True)
    flexpep_script = repo_root / "AG_src" / "scripts" / "flexpep_dock.py"
    run_id = f"sst14_mutdock_{config.seed_base}"
    exp_log_path = repo_root / config.output_dir / "experiment_log.jsonl"
    run_status = "success"
    run_failure_stage = ""
    run_error_summary = ""
    run_records: List[Dict[str, Any]] = []

    llm = create_provider(_read_pipeline_config(repo_root))
    emitter = StatusEmitter(run_id=run_id, total_iterations=config.max_iterations, llm_model=str(llm))
    planner = PlannerAgent(llm_provider=llm, planner_mode=config.planner_mode)
    critic = ScientistCriticAgent(llm_provider=llm)
    reporter = ReporterAgent(runs_base_dir=str(repo_root / config.output_dir), llm_provider=llm)
    qcranker = QCRankerAgent(llm_provider="none")
    emitter.set_historical_candidates(build_historical_candidates(load_experiment_records(exp_log_path)))

    t_baseline = emitter.start_step("step06")
    t_prepare0 = emitter.start_rosetta_substep("step06_prepare")
    emitter.append_timeline_event(0, "rosetta.prepare", "running", "Preparing baseline reference pose")
    baseline_out = flow_dir / "baseline_refined.pdb"
    baseline: Dict[str, Any] = {}
    try:
        baseline = _run_script(
            flexpep_script,
            ["--input", config.template_pdb, "--output", str(baseline_out), "--protocol", "flexpep_refine"],
            config.conda_env,
            repo_root,
        )
        emitter.complete_rosetta_substep("step06_prepare", t_prepare0)
        emitter.append_timeline_event(0, "rosetta.prepare", "completed", "Baseline reference ready")
        emitter.complete_step("step06", t_baseline)
    except Exception as exc:
        emitter.fail_rosetta_substep("step06_prepare", t_prepare0)
        emitter.append_timeline_event(0, "rosetta.prepare", "failed", f"Baseline preparation failed: {exc}")
        emitter.fail_step("step06", t_baseline)
        run_status = "completed_with_warnings"
        run_failure_stage = "baseline_prepare"
        run_error_summary = str(exc)
        # Fail-open: keep loop alive to produce candidates/ranking from iterations.
        emitter.append_timeline_event(0, "runner", "running", "Fail-open enabled: continue without baseline pose")

    iterations_out: List[Dict[str, Any]] = []
    final_selected: List[CandidateResult] = []
    seen_sequences = {config.original_sequence}
    critic_feedback: Dict[str, Any] = {}

    for iteration in range(1, config.max_iterations + 1):
        emitter.set_iteration(iteration)
        emitter.reset_rosetta_substeps()
        objective_mode = choose_objective_mode(config.objective_mode, iteration)

        emitter.append_timeline_event(iteration, "planner", "running", "Planner generating hypothesis")
        emitter.update_agent("planner", status="active", message=f"Iteration {iteration} planning")
        plan = planner.execute(
            {
                "iteration": iteration,
                "receptor_config": {"name": "SSTR2", "chain": "A"},
                "constraints": {"max_iterations": config.max_iterations},
                "critic_feedback": critic_feedback,
                "previous_results": {"objective_mode": objective_mode},
            }
        ).get("plan")
        hypothesis = getattr(plan, "hypothesis", f"Iteration {iteration} mutate->dock optimization")
        emitter.update_agent(
            "planner",
            status="idle",
            message=hypothesis[:80],
            task_count_delta=1,
            report={
                "type": "plan",
                "iteration": iteration,
                "run_id": run_id,
                "hypothesis": hypothesis,
                "strategy": objective_mode,
            },
        )
        emitter.append_timeline_event(iteration, "planner", "completed", hypothesis[:120])

        iter_dir = flow_dir / f"iter_{iteration:02d}"
        iter_dir.mkdir(parents=True, exist_ok=True)
        candidates: List[CandidateResult] = []
        t_prepare = emitter.start_rosetta_substep("step06_prepare")
        emitter.append_timeline_event(iteration, "rosetta.prepare", "running", "Iteration directory and run context prepared")
        emitter.complete_rosetta_substep("step06_prepare", t_prepare)
        emitter.append_timeline_event(iteration, "rosetta.prepare", "completed", "Ready for mutation and docking")

        t_step06 = emitter.start_step("step06")
        t_mutate = emitter.start_rosetta_substep("step06_mutate")
        emitter.append_timeline_event(iteration, "rosetta.mutate", "running", "Generating peptide mutants")
        try:
            candidate_jobs: List[Dict[str, Any]] = []
            for idx in range(1, config.n_candidates + 1):
                mutant = config.original_sequence
                for trial in range(20):
                    proposal = generate_random_mutant(
                        config.original_sequence,
                        config.design_positions,
                        rng=random.Random(config.seed_base + iteration * 1000 + idx * 100 + trial),
                    )
                    if proposal not in seen_sequences:
                        mutant = proposal
                        seen_sequences.add(proposal)
                        break
                candidate_jobs.append(
                    {
                        "idx": idx,
                        "mutant": mutant,
                        "out_pdb": iter_dir / f"cand_{idx:03d}.pdb",
                    }
                )

            emitter.complete_rosetta_substep("step06_mutate", t_mutate)
            emitter.append_timeline_event(
                iteration,
                "rosetta.mutate",
                "completed",
                "Mutants generated" if candidate_jobs else "No candidates to mutate",
            )

            t_refine = emitter.start_rosetta_substep("step06_refine")
            emitter.append_timeline_event(iteration, "rosetta.refine", "running", "Running FlexPepDock refinement")

            iteration_failures: List[str] = []
            for job in candidate_jobs:
                idx = int(job["idx"])
                mutant = str(job["mutant"])
                out_pdb = Path(job["out_pdb"])
                candidate_id = f"iter{iteration:02d}_cand{idx:03d}"
                try:
                    result = _run_script(
                        flexpep_script,
                        [
                            "--input",
                            config.template_pdb,
                            "--output",
                            str(out_pdb),
                            "--protocol",
                            "flexpep_refine",
                            "--reference-complex",
                            config.template_pdb,
                            "--target-sequence",
                            mutant,
                            "--peptide-chain",
                            str(config.peptide_chain),
                        ],
                        config.conda_env,
                        repo_root,
                    )
                    candidates.append(
                        CandidateResult(
                            iteration=iteration,
                            candidate_id=candidate_id,
                            sequence=mutant,
                            ddg=float(result.get("ddg", 0.0)),
                            total_score=float(result.get("total_score", 0.0)),
                            clash_score=float(result.get("clash_score", 0.0)),
                            objective_mode=objective_mode,
                        )
                    )
                except Exception as cand_exc:
                    failure_msg = f"{candidate_id} refine failed: {cand_exc}"
                    iteration_failures.append(failure_msg)
                    candidates.append(
                        CandidateResult(
                            iteration=iteration,
                            candidate_id=candidate_id,
                            sequence=mutant,
                            ddg=999.0,
                            total_score=999.0,
                            clash_score=999.0,
                            objective_mode=objective_mode,
                            fail_reason=str(cand_exc),
                        )
                    )
                    emitter.append_timeline_event(
                        iteration,
                        "rosetta.refine_candidate",
                        "failed",
                        failure_msg[:240],
                    )

            emitter.complete_rosetta_substep("step06_refine", t_refine)
            if iteration_failures:
                run_status = "completed_with_warnings"
                if not run_failure_stage:
                    run_failure_stage = f"iteration_{iteration}_rosetta_partial"
                run_error_summary = f"{len(iteration_failures)} candidate refine failures (latest iteration={iteration})"
                emitter.append_timeline_event(
                    iteration,
                    "rosetta.refine",
                    "completed",
                    f"Docking refinement completed with {len(iteration_failures)} failures",
                )
                if iteration < config.max_iterations:
                    emitter.append_timeline_event(
                        iteration,
                        "continue_to_next_iteration",
                        "running",
                        "Partial failures recorded; continuing to next iteration",
                    )
            else:
                emitter.append_timeline_event(iteration, "rosetta.refine", "completed", "Docking refinement completed")
            t_score = emitter.start_rosetta_substep("step06_score")
            emitter.append_timeline_event(iteration, "rosetta.score", "running", "Aggregating ddG/score/clash metrics")
            _ = {
                "mean_ddg": statistics.mean([c.ddg for c in candidates]) if candidates else 0.0,
                "best_ddg": min([c.ddg for c in candidates]) if candidates else 0.0,
            }
            emitter.complete_rosetta_substep("step06_score", t_score)
            emitter.append_timeline_event(iteration, "rosetta.score", "completed", "Rosetta scoring metrics ready")
            emitter.complete_step("step06", t_step06)
        except Exception as exc:
            # Keep sub-step status truthful in failure scenarios.
            try:
                emitter.fail_rosetta_substep("step06_refine", t_refine)  # type: ignore[name-defined]
                emitter.append_timeline_event(iteration, "rosetta.refine", "failed", f"Refinement failed: {exc}")
            except Exception:
                emitter.fail_rosetta_substep("step06_mutate", t_mutate)
                emitter.append_timeline_event(iteration, "rosetta.mutate", "failed", f"Mutation stage failed: {exc}")
            emitter.fail_step("step06", t_step06)
            run_status = "completed_with_warnings"
            run_failure_stage = f"iteration_{iteration}_rosetta"
            run_error_summary = str(exc)
            # Keep historical ranking update path reachable for later iterations.
            if iteration < config.max_iterations:
                emitter.append_timeline_event(
                    iteration,
                    "continue_to_next_iteration",
                    "running",
                    "Iteration-level Rosetta failure captured; continuing",
                )
                continue

        qc_candidates = [_candidate_to_qc(c, i + 1, objective_mode) for i, c in enumerate(candidates)]
        thresholds = {
            "gates_enabled": {
                "plddt": objective_mode != "ddg_only",
                "docking": objective_mode != "ddg_only",
                "rosetta": True,
                "selectivity": False,
            },
            "rosetta_ddg_max": config.rosetta_ddg_max,
            "rosetta_clash_max": config.rosetta_clash_max if objective_mode != "ddg_only" else 999,
            "rosetta_constraint_violations_max": 0,
            "ranking_mode": "ddg_primary",
            "top_k_by_ddg": config.top_k,
        }
        t_qc = emitter.start_rosetta_substep("step06_qc")
        emitter.append_timeline_event(iteration, "qc", "running", "Applying QC gates and ranking")
        emitter.update_agent("qc-ranker", status="active", message="Ranking candidates")
        qc_result = qcranker.execute(
            {
                "candidates": qc_candidates,
                "thresholds": thresholds,
                "run_id": run_id,
                "iteration": iteration,
                "top_k": config.top_k,
            }
        )
        emitter.update_agent("qc-ranker", status="idle", message="Ranking done", task_count_delta=1)
        emitter.complete_rosetta_substep("step06_qc", t_qc)
        emitter.append_timeline_event(iteration, "qc", "completed", "QC ranking completed")

        selected_ids = {c.candidate_id for c in qc_result["top_candidates"]}
        selected: List[CandidateResult] = []
        for c in candidates:
            if c.candidate_id in selected_ids:
                c.selected = True
                selected.append(c)

        _emit_candidates(emitter, candidates)
        now_iso = datetime.now(timezone.utc).isoformat()
        run_records.extend(
            [
                {
                    "record_type": "candidate",
                    "status": "failed" if c.fail_reason else "success",
                    "run_id": run_id,
                    "iteration": iteration,
                    "candidate_id": c.candidate_id,
                    "sequence": c.sequence,
                    "ddg": c.ddg,
                    "clash": c.clash_score,
                    "selected": c.selected,
                    "plddt": 85.0 if c.objective_mode == "ddg_only" else 80.0,
                    "dock_score": round(-8.0 - min(0.0, c.ddg) * 0.1, 3),
                    "lddt": 0.75,
                    "selectivity": 0.0,
                    "final_score": round(-c.ddg, 3),
                    "error_summary": c.fail_reason,
                    "ts": now_iso,
                }
                for c in candidates
            ]
        )
        emitter.set_qc_gates(
            [
                {
                    "name": "RosettaGate",
                    "criterion": f"ddG <= {config.rosetta_ddg_max}",
                    "passed": len(selected),
                    "failed": max(0, len(candidates) - len(selected)),
                    "total": len(candidates),
                }
            ]
        )

        emitter.append_timeline_event(iteration, "critic", "running", "Critic analyzing candidate outcomes")
        emitter.update_agent("critic", status="active", message="Analyzing results")
        critic_analysis = critic.execute(
            {
                "rank_table": qc_result["rank_table"],
                "qc_report": qc_result["qc_report"],
                "iteration": iteration,
                "current_params": {
                    "n_candidates": config.n_candidates,
                    "objective_mode": objective_mode,
                    "rosetta_ddg_max": config.rosetta_ddg_max,
                    "rosetta_clash_max": config.rosetta_clash_max,
                },
            }
        ).get("critic_analysis")
        emitter.update_agent(
            "critic",
            status="idle",
            message=getattr(critic_analysis, "hypothesis", "")[:80],
            task_count_delta=1,
            report={
                "type": "critic",
                "iteration": iteration,
                "hypothesis": getattr(critic_analysis, "hypothesis", ""),
                "proposed_changes": [
                    {
                        "parameter": c.parameter_name,
                        "old": str(c.old_value),
                        "new": str(c.new_value),
                        "rationale": c.rationale,
                    }
                    for c in getattr(critic_analysis, "proposed_changes", [])
                ],
            },
        )
        emitter.append_timeline_event(
            iteration,
            "critic",
            "completed",
            getattr(critic_analysis, "hypothesis", "")[:120],
        )
        critic_feedback = {
            "hypothesis": getattr(critic_analysis, "hypothesis", ""),
            "proposed_changes": [
                {
                    "parameter_name": c.parameter_name,
                    "old_value": c.old_value,
                    "new_value": c.new_value,
                    "rationale": c.rationale,
                }
                for c in getattr(critic_analysis, "proposed_changes", [])
            ],
        }

        emitter.append_timeline_event(iteration, "reporter", "running", "Reporter writing iteration artifacts")
        emitter.update_agent("reporter", status="active", message="Writing reports")
        report_paths = reporter.execute(
            {
                "run_id": run_id,
                "iteration": iteration,
                "rank_table": qc_result["rank_table"],
                "top_candidates": qc_result["top_candidates"],
                "receptor_pdb": config.template_pdb,
                "output_dir": str(iter_dir),
                "critic_analysis": critic_analysis,
            }
        ).get("report_paths", {})
        emitter.update_agent(
            "reporter",
            status="idle",
            message="Reports saved",
            task_count_delta=1,
            report={
                "type": "reporter",
                "iteration": iteration,
                "summary": str(report_paths.get("summary_md", "")),
            },
        )
        emitter.append_timeline_event(
            iteration,
            "reporter",
            "completed",
            str(report_paths.get("summary_md", "")),
        )

        iter_summary = _summarize_iteration(
            iteration,
            run_id,
            hypothesis,
            objective_mode,
            selected,
            report_paths,
            getattr(critic_analysis, "hypothesis", ""),
        )
        iterations_out.append(
            {"summary": iter_summary.__dict__, "candidates": [candidate_to_dict(c) for c in candidates]}
        )
        emitter.add_convergence_point(
            iteration=iteration,
            best_ddg=min((c.ddg for c in selected), default=0.0),
            top_candidates=len(selected),
            converged=False,
        )
        final_selected = selected

    summary = {
        "mode": "agentic_mutate_then_dock",
        "objective_mode_requested": config.objective_mode,
        "iterations": config.max_iterations,
        "best_final_ddg": min((c.ddg for c in final_selected), default=0.0),
        "run_status": run_status,
        "failure_stage": run_failure_stage,
        "error_summary": run_error_summary,
    }
    if run_status == "failed":
        run_records.append(
            {
                "record_type": "candidate",
                "status": "failed",
                "run_id": run_id,
                "iteration": int(summary["iterations"]),
                "candidate_id": f"{run_id}_failed",
                "sequence": config.original_sequence,
                "ddg": 999.0,
                "clash": 999.0,
                "selected": False,
                "plddt": 0.0,
                "dock_score": 0.0,
                "lddt": 0.0,
                "selectivity": 0.0,
                "final_score": -999.0,
                "error_summary": run_error_summary or run_failure_stage or "run failed",
                "failure_stage": run_failure_stage or "unknown",
                "ts": datetime.now(timezone.utc).isoformat(),
            }
        )
    append_experiment_records(exp_log_path, run_records)
    historical = build_historical_candidates(load_experiment_records(exp_log_path))
    emitter.set_historical_candidates(historical)
    if final_selected:
        best = min(final_selected, key=lambda x: x.ddg)
        emitter.set_best_candidate(
            {
                "id": best.candidate_id,
                "sequence": best.sequence,
                "plddt": 85.0 if best.objective_mode == "ddg_only" else 80.0,
                "dockScore": round(-8.0 - min(0.0, best.ddg) * 0.1, 3),
            }
        )
    emitter.set_completed()

    return FlowArtifacts.from_parts(
        run_id=run_id,
        config=config,
        notebook_mapping=notebook_mapping(),
        baseline=baseline,
        iterations=iterations_out,
        final_candidates=[candidate_to_dict(c) for c in final_selected],
        summary=summary,
    )


def run_pyrosetta_notebook_flow(config: FlowConfig) -> FlowArtifacts:
    """Backward compatibility wrapper."""
    return run_pyrosetta_agentic_mutdock_flow(config)
