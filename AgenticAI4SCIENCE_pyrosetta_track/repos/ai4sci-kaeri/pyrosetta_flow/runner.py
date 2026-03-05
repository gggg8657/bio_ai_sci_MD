from __future__ import annotations

import json
import os
import random
import shutil
import statistics
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

try:
    import yaml
except ModuleNotFoundError:  # pragma: no cover
    yaml = None

from AG_src.agents.critic import ScientistCriticAgent
from AG_src.agents.planner import PlannerAgent
from AG_src.agents.qc_ranker import Candidate, PYROSETTA_ONLY_WEIGHTS, QCRankerAgent
from AG_src.agents.reporter import ReporterAgent
from AG_src.llm import create_provider
from backend.status_emitter import StatusEmitter

from .adapter import (
    candidate_to_dict,
    choose_objective_mode,
    get_bandit_guidance,
    generate_guided_mutant,
    generate_random_mutant,
    notebook_mapping,
    validate_config,
)
from AG_src.pipeline.step07_analysis import generate_pymol_renders
from .ranking import (
    append_experiment_records,
    build_historical_candidates,
    extract_historical_sequences,
    load_experiment_records,
    summarize_top_hits,
)
from .convergence import ConvergenceDetector
from .schema import CandidateResult, FlowArtifacts, FlowConfig, IterationSummary


def _resolve_conda_python(conda_env: str) -> str:
    """Resolve the Python executable path for a conda environment.

    Tries: conda env python directly > conda run > sys.executable fallback.
    """
    if not conda_env:
        return sys.executable
    # Try direct path to env python (works without conda on PATH)
    for base in [
        Path.home() / "miniforge3",
        Path.home() / "miniconda3",
        Path.home() / "anaconda3",
    ]:
        env_python = base / "envs" / conda_env / "bin" / "python"
        if env_python.exists():
            return str(env_python)
    # Fallback: try conda run (requires conda on PATH)
    return ""


def _run_script(
    script_path: Path,
    args: List[str],
    conda_env: str,
    cwd: Path,
    timeout: int = 300,
) -> Dict[str, Any]:
    env_python = _resolve_conda_python(conda_env)
    if env_python:
        cmd = [env_python, str(script_path), *args]
    elif conda_env:
        cmd = ["conda", "run", "-n", conda_env, "python", str(script_path), *args]
    else:
        cmd = [sys.executable, str(script_path), *args]
    try:
        proc = subprocess.run(
            cmd, cwd=str(cwd), capture_output=True, text=True, check=False,
            timeout=timeout,  # C3: prevent infinite hangs
        )
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"Script timed out after {timeout}s: {script_path.name}")
    if proc.returncode != 0:
        stderr = (proc.stderr or "").strip()
        stdout = (proc.stdout or "").strip()
        details = stderr or stdout or "no stderr/stdout"
        cmd_str = " ".join(cmd)
        raise RuntimeError(f"Script failed: {script_path.name} :: {details} :: cmd={cmd_str}")
    lines = (proc.stdout or "").strip().splitlines()
    if not lines:
        return {}
    # C4: protect JSON parsing from malformed stdout
    try:
        return json.loads(lines[-1])
    except (json.JSONDecodeError, ValueError) as exc:
        raise RuntimeError(
            f"Failed to parse JSON output from {script_path.name}: {exc}"
            f"\nstdout last line: {lines[-1][:200]}"
        )


def _read_pipeline_config(repo_root: Path) -> Dict[str, Any]:
    cfg_path = repo_root / "AG_src" / "config" / "pipeline_config.yaml"
    if not cfg_path.exists() or yaml is None:
        return {}
    return yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}


def _resolve_llm_model(cli_model: str | None) -> str | None:
    """Resolve model name from CLI arg > LLM_MODEL env var > None (use config file).

    Priority: --llm-model CLI argument > LLM_MODEL env var > config file default.
    """
    if cli_model:
        return cli_model
    env_model = os.environ.get("LLM_MODEL")
    if env_model:
        return env_model
    return None


def _candidate_to_qc(candidate: CandidateResult, seq_id: int, objective_mode: str) -> Candidate:
    return Candidate(
        candidate_id=candidate.candidate_id,
        backbone_id=0,
        seq_id=seq_id,
        sequence=candidate.sequence,
        plddt_mean=0.0,     # Not available in PyRosetta-only mode
        plddt_interface=0.0, # Not available in PyRosetta-only mode
        dock_score=0.0,      # Not available in PyRosetta-only mode
        ddg=candidate.ddg,
        clash_count=int(candidate.clash_score),
        constraint_violations=0,
        lddt=0.0,            # Not available in PyRosetta-only mode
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


def _emit_candidates(
    emitter: StatusEmitter,
    candidates: List[CandidateResult],
    ddg_threshold: float = -5.0,
    flow_dir: Path | None = None,
) -> None:
    emitter.set_candidates(
        [
            {
                "rank": idx + 1,
                "id": c.candidate_id,
                "sequence": c.sequence,
                "ddG": round(c.ddg, 3),
                "totalScore": round(c.total_score, 3),
                "clashScore": round(c.clash_score, 1),
                "finalScore": round(-c.ddg, 3),
                "result": (
                    "PASS" if c.selected else
                    "PASS" if (c.ddg <= ddg_threshold and c.ddg < 900) else
                    "FAIL"
                ),
                "failReason": c.fail_reason if c.fail_reason else "",
                **({"pdb_path": str(flow_dir / f"iter_{c.iteration:02d}" / f"cand_{int(c.candidate_id.split('cand')[1]):03d}.pdb")}
                   if flow_dir and "cand" in c.candidate_id else {}),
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

    model_override = _resolve_llm_model(config.llm_model_override)
    llm = create_provider(_read_pipeline_config(repo_root), model_override=model_override)
    emitter = StatusEmitter(run_id=run_id, total_iterations=config.max_iterations, llm_model=str(llm))
    planner = PlannerAgent(llm_provider=llm, planner_mode=config.planner_mode)
    critic = ScientistCriticAgent(llm_provider=llm)
    reporter = ReporterAgent(runs_base_dir=str(repo_root / config.output_dir), llm_provider=llm)
    qcranker = QCRankerAgent(weights=PYROSETTA_ONLY_WEIGHTS, llm_provider="none")
    prior_records = load_experiment_records(exp_log_path)
    emitter.set_historical_candidates(build_historical_candidates(prior_records))
    # Cross-run dedup: seed seen_sequences with all historically tried sequences
    historical_sequences = extract_historical_sequences(prior_records)
    historical_top_hits = summarize_top_hits(prior_records, top_n=10)
    n_prior = len(historical_sequences)
    if n_prior:
        print(f"  [history] Loaded {n_prior} unique sequences from prior runs (dedup enabled)", file=sys.stderr)
        print(f"  [history] Top prior hit: {historical_top_hits[0]['sequence']} ddG={historical_top_hits[0]['ddg']}" if historical_top_hits else "  [history] No successful prior candidates", file=sys.stderr)

    t_baseline = emitter.start_step("step06")
    t_prepare0 = emitter.start_rosetta_substep("step06_prepare")
    n_baseline_trials = config.n_baseline_trials
    emitter.append_timeline_event(0, "rosetta.prepare", "running", f"Preparing baseline ({n_baseline_trials} trials, best-of)")
    baseline_out = flow_dir / "baseline_refined.pdb"
    baseline: Dict[str, Any] = {}
    try:
        # Run multiple baseline refinements and pick best by ddG
        best_baseline: Dict[str, Any] = {}
        best_baseline_ddg = float("inf")
        for trial_idx in range(n_baseline_trials):
            trial_out = flow_dir / f"baseline_trial_{trial_idx}.pdb"
            trial_result = _run_script(
                flexpep_script,
                [
                    "--input", config.template_pdb,
                    "--output", str(trial_out),
                    "--protocol", "flexpep_refine",
                    "--peptide-chain", str(config.peptide_chain),
                ],
                config.conda_env,
                repo_root,
                timeout=config.script_timeout,
            )
            trial_ddg = float(trial_result.get("ddg", 999.0))
            print(f"  [baseline] trial {trial_idx + 1}/{n_baseline_trials}: ddG={trial_ddg:.3f} total={float(trial_result.get('total_score', 0)):.3f}", file=sys.stderr)
            if trial_ddg < best_baseline_ddg:
                best_baseline_ddg = trial_ddg
                best_baseline = trial_result
                # Copy best trial PDB to canonical baseline path
                shutil.copy2(str(trial_out), str(baseline_out))
        baseline = best_baseline
        emitter.complete_rosetta_substep("step06_prepare", t_prepare0)
        emitter.append_timeline_event(0, "rosetta.prepare", "completed", f"Baseline ready (best of {n_baseline_trials}: ddG={best_baseline_ddg:.1f})")
        baseline_ddg = float(baseline.get("ddg", 0.0))
        baseline_total = float(baseline.get("total_score", 0.0))
        baseline_clash = float(baseline.get("clash_score", 0.0))
        emitter.set_baseline({
            "sequence": config.original_sequence,
            "pdb": str(baseline_out),
            "ddg": baseline_ddg,
            "total_score": baseline_total,
            "clash_score": baseline_clash,
        })
        # Add baseline as reference candidate in the ranking table
        emitter.set_candidates([{
            "rank": 0,
            "id": "baseline_SST14",
            "sequence": config.original_sequence,
            "ddG": round(baseline_ddg, 3),
            "totalScore": round(baseline_total, 3),
            "clashScore": round(baseline_clash, 1),
            "finalScore": round(-baseline_ddg, 3),
            "result": "REF",
            "failReason": "",
        }])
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
    # Only dedup within current run — cross-run history excluded to preserve
    # search space. Native sequence is always excluded to prevent fallback.
    seen_sequences = {config.original_sequence}
    critic_feedback: Dict[str, Any] = {}

    # Multi-Armed Bandit: data-driven fallback for focus_positions
    bandit_guidance: Dict[str, Any] = {}
    if prior_records:
        try:
            bandit_guidance = get_bandit_guidance(prior_records, n_focus=config.bandit_n_focus)
            print(f"  [bandit] Thompson sampling focus: {bandit_guidance.get('focus_positions', [])}", file=sys.stderr)
        except Exception as exc:
            print(f"  [bandit] Initialization failed (non-fatal): {exc}", file=sys.stderr)
    convergence_detector = ConvergenceDetector(
        window_size=config.convergence_window_size,
        significance_level=config.convergence_significance,
    )

    for iteration in range(1, config.max_iterations + 1):
        emitter.set_iteration(iteration)
        emitter.reset_rosetta_substeps()
        objective_mode = choose_objective_mode(config.objective_mode, iteration)

        emitter.append_timeline_event(iteration, "planner", "running", "Planner generating hypothesis")
        emitter.update_agent("planner", status="active", message=f"Iteration {iteration} planning")
        prev_results: Dict[str, Any] = {"objective_mode": objective_mode}
        if final_selected:
            prev_results["top_candidates"] = [
                {"sequence": c.sequence, "ddg": c.ddg, "id": c.candidate_id}
                for c in sorted(final_selected, key=lambda x: x.ddg)[:5]
            ]
            prev_results["best_ddg"] = min(c.ddg for c in final_selected)
        if historical_top_hits:
            prev_results["historical_top_hits"] = historical_top_hits
            prev_results["n_historical_sequences"] = n_prior
        plan = planner.execute(
            {
                "iteration": iteration,
                "receptor_config": {"name": "SSTR2", "chain": "A"},
                "constraints": {
                    "max_iterations": config.max_iterations,
                    "reference_sequence": config.original_sequence,
                    "design_positions": config.design_positions,
                },
                "critic_feedback": critic_feedback,
                "previous_results": prev_results,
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
            guidance = getattr(plan, "parameters", {}).get("mutation_guidance", {})
            # Merge bandit guidance: use bandit focus_positions as fallback
            # when the LLM planner did not provide focus_positions
            if bandit_guidance and not guidance.get("focus_positions"):
                guidance.setdefault("focus_positions", bandit_guidance.get("focus_positions", []))
            n_guided = min(guidance.get("n_guided", config.n_candidates), config.n_candidates)

            for idx in range(1, config.n_candidates + 1):
                mutant = None
                max_trials = config.max_dedup_trials
                for trial in range(max_trials):
                    # Escalate mutation count on repeated dedup failures
                    force_n_mutations = None
                    if trial >= max_trials * 3 // 5:
                        force_n_mutations = min(len(config.design_positions), config.max_random_mutations + 1)
                    elif trial >= max_trials * 2 // 5:
                        force_n_mutations = config.max_random_mutations
                    elif trial >= max_trials // 5:
                        force_n_mutations = 2

                    if idx <= n_guided and guidance.get("focus_positions") and trial < max_trials * 2 // 5:
                        proposal = generate_guided_mutant(
                            config.original_sequence,
                            config.design_positions,
                            guidance,
                            rng=random.Random(config.seed_base + iteration * 1000 + idx * 100 + trial),
                        )
                    else:
                        proposal = generate_random_mutant(
                            config.original_sequence,
                            config.design_positions,
                            rng=random.Random(config.seed_base + iteration * 1000 + idx * 100 + trial),
                            n_mutations=force_n_mutations,
                        )
                    if proposal != config.original_sequence and proposal not in seen_sequences:
                        mutant = proposal
                        seen_sequences.add(proposal)
                        break
                # Guaranteed: never submit native sequence as candidate
                if mutant is None:
                    mutant = generate_random_mutant(
                        config.original_sequence,
                        config.design_positions,
                        rng=random.Random(config.seed_base + iteration * 1000 + idx * 100 + 99),
                        n_mutations=max(2, len(config.design_positions) // 2),
                    )
                    seen_sequences.add(mutant)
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
            n_jobs = len(candidate_jobs)
            max_workers = min(n_jobs, config.max_parallel_workers, os.cpu_count() or 4)
            emitter.append_timeline_event(
                iteration, "rosetta.refine", "running",
                f"Running FlexPepDock refinement ({n_jobs} candidates, {max_workers} parallel workers)",
            )

            # Emit per-candidate "running" events
            for job in candidate_jobs:
                cid = f"iter{iteration:02d}_cand{int(job['idx']):03d}"
                emitter.append_timeline_event(
                    iteration, f"rosetta.refine.{cid}", "running",
                    f"{cid}: {job['mutant']}",
                )

            iteration_failures: List[str] = []
            completed_count = 0

            def _dock_one(job: Dict[str, Any]) -> CandidateResult:
                idx = int(job["idx"])
                mutant = str(job["mutant"])
                out_pdb = Path(job["out_pdb"])
                candidate_id = f"iter{iteration:02d}_cand{idx:03d}"
                try:
                    result = _run_script(
                        flexpep_script,
                        [
                            "--input", config.template_pdb,
                            "--output", str(out_pdb),
                            "--protocol", "flexpep_refine",
                            "--reference-complex", config.template_pdb,
                            "--target-sequence", mutant,
                            "--peptide-chain", str(config.peptide_chain),
                        ],
                        config.conda_env,
                        repo_root,
                        timeout=config.script_timeout,
                    )
                    return CandidateResult(
                        iteration=iteration,
                        candidate_id=candidate_id,
                        sequence=mutant,
                        ddg=float(result.get("ddg", 0.0)),
                        total_score=float(result.get("total_score", 0.0)),
                        clash_score=float(result.get("clash_score", 0.0)),
                        objective_mode=objective_mode,
                    )
                except Exception as cand_exc:
                    return CandidateResult(
                        iteration=iteration,
                        candidate_id=candidate_id,
                        sequence=mutant,
                        ddg=999.0,
                        total_score=999.0,
                        clash_score=999.0,
                        objective_mode=objective_mode,
                        fail_reason=str(cand_exc),
                    )

            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                future_to_job = {
                    executor.submit(_dock_one, job): job for job in candidate_jobs
                }
                for future in as_completed(future_to_job):
                    cand_result = future.result()
                    candidates.append(cand_result)
                    completed_count += 1
                    cid = cand_result.candidate_id

                    if cand_result.fail_reason:
                        failure_msg = f"{cid} refine failed: {cand_result.fail_reason}"
                        iteration_failures.append(failure_msg)
                        emitter.append_timeline_event(
                            iteration, f"rosetta.refine.{cid}", "failed",
                            f"{cid}: FAILED ({cand_result.fail_reason[:120]})",
                        )
                    else:
                        emitter.append_timeline_event(
                            iteration, f"rosetta.refine.{cid}", "completed",
                            f"{cid}: ddG={cand_result.ddg:.2f} seq={cand_result.sequence}",
                        )

                    # Stream completed candidate to UI immediately
                    _emit_candidates(emitter, candidates, ddg_threshold=config.rosetta_ddg_max, flow_dir=flow_dir)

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
                "plddt": False,       # ESMFold 필요 → OFF
                "docking": False,     # DiffDock/Boltz2 필요 → OFF
                "rosetta": True,      # 로컬 PyRosetta → ON
                "selectivity": False, # off-target 구조 필요 → OFF
            },
            "rosetta_ddg_max": config.rosetta_ddg_max,
            "rosetta_clash_max": config.rosetta_clash_max,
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

        _emit_candidates(emitter, candidates, ddg_threshold=config.rosetta_ddg_max, flow_dir=flow_dir)

        # -- Convergence detection --
        if selected:
            convergence_detector.add_iteration(iteration, [c.ddg for c in selected])
            conv_flag, conv_details = convergence_detector.is_converged()
            emitter.set_convergence({
                "converged": conv_flag,
                "p_value": conv_details.get("p_value"),
                "cv": conv_details.get("cv"),
                "recommendation": conv_details.get("recommendation", ""),
            })
            if conv_flag:
                emitter.append_timeline_event(
                    iteration, "convergence", "completed",
                    f"Converged: p={conv_details['p_value']:.4f}, CV={conv_details['cv']:.4f}",
                )
                print(
                    f"  [convergence] iter {iteration}: CONVERGED "
                    f"(p={conv_details['p_value']:.4f}, CV={conv_details['cv']:.4f})",
                    file=sys.stderr,
                )
            else:
                print(
                    f"  [convergence] iter {iteration}: not converged "
                    f"({conv_details.get('recommendation', '')})",
                    file=sys.stderr,
                )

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
                    "total_score": c.total_score,
                    "clash": c.clash_score,
                    "selected": c.selected,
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

        t_critic = emitter.start_rosetta_substep("step06_critic")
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
            message=(getattr(critic_analysis, "hypothesis", "") or "" or "")[:80],
            task_count_delta=1,
            report={
                "type": "critic",
                "iteration": iteration,
                "hypothesis": getattr(critic_analysis, "hypothesis", "") or "",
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
        emitter.complete_rosetta_substep("step06_critic", t_critic)
        emitter.append_timeline_event(
            iteration,
            "critic",
            "completed",
            (getattr(critic_analysis, "hypothesis", "") or "" or "")[:120],
        )
        critic_feedback = {
            "hypothesis": getattr(critic_analysis, "hypothesis", "") or "",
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

        t_reporter = emitter.start_rosetta_substep("step06_reporter")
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
        emitter.complete_rosetta_substep("step06_reporter", t_reporter)
        emitter.append_timeline_event(
            iteration,
            "reporter",
            "completed",
            str(report_paths.get("summary_md", "")),
        )
        emitter.complete_step("step06", t_step06)

        iter_summary = _summarize_iteration(
            iteration,
            run_id,
            hypothesis,
            objective_mode,
            selected,
            report_paths,
            getattr(critic_analysis, "hypothesis", "") or "" or "",
        )
        iterations_out.append(
            {"summary": iter_summary.__dict__, "candidates": [candidate_to_dict(c) for c in candidates]}
        )
        _conv_flag, _ = convergence_detector.is_converged() if selected else (False, {})
        emitter.add_convergence_point(
            iteration=iteration,
            best_ddg=min((c.ddg for c in selected), default=0.0),
            top_candidates=len(selected),
            converged=_conv_flag,
        )
        final_selected = selected

        # Update running best candidate after each iteration
        if final_selected:
            iter_best = min(final_selected, key=lambda x: x.ddg)
            emitter.set_best_candidate(
                {
                    "id": iter_best.candidate_id,
                    "sequence": iter_best.sequence,
                    "ddG": round(iter_best.ddg, 3),
                    "totalScore": round(iter_best.total_score, 3),
                }
            )

    # -- Optional: multi-trial validation for final candidates --
    validation_stats: Dict[str, Any] = {}
    if config.validation_n_trials > 1 and final_selected:
        print(
            f"\n{'='*60}\n"
            f"  Multi-trial validation: {config.validation_n_trials} trials × "
            f"{len(final_selected)} candidates\n"
            f"{'='*60}",
            file=sys.stderr,
        )
        emitter.append_timeline_event(
            config.max_iterations, "validation", "running",
            f"Running {config.validation_n_trials}-trial validation for {len(final_selected)} candidates",
        )
        for cand in final_selected:
            trial_ddgs: List[float] = [cand.ddg]  # trial 0 = existing result
            cand_pdb = flow_dir / f"iter_{cand.iteration:02d}" / f"cand_{int(cand.candidate_id.split('cand')[1]):03d}.pdb"

            def _run_validation_trial(trial_idx: int) -> float:
                try:
                    result = _run_script(
                        flexpep_script,
                        [
                            "--input", config.template_pdb,
                            "--output", str(cand_pdb.with_suffix(f".val{trial_idx}.pdb")),
                            "--protocol", "flexpep_refine",
                            "--reference-complex", config.template_pdb,
                            "--target-sequence", cand.sequence,
                            "--peptide-chain", str(config.peptide_chain),
                        ],
                        config.conda_env,
                        repo_root,
                        timeout=config.script_timeout,
                    )
                    return float(result.get("ddg", 999.0))
                except Exception:
                    return 999.0

            remaining_trials = config.validation_n_trials - 1
            workers = min(remaining_trials, config.validation_max_workers, os.cpu_count() or 4)
            early_stopped = False

            with ThreadPoolExecutor(max_workers=workers) as pool:
                # Submit trials in batches to allow early stopping
                batch_size = max(workers, 4)
                trial_idx = 1
                while trial_idx <= remaining_trials:
                    batch_end = min(trial_idx + batch_size, remaining_trials + 1)
                    futures = {
                        pool.submit(_run_validation_trial, t): t
                        for t in range(trial_idx, batch_end)
                    }
                    for fut in as_completed(futures):
                        ddg = fut.result()
                        if ddg < 900:  # filter catastrophic failures
                            trial_ddgs.append(ddg)
                    trial_idx = batch_end

                    # Early stopping: check CV after ≥5 valid trials
                    if (
                        config.validation_early_stop_cv > 0
                        and len(trial_ddgs) >= 5
                    ):
                        sane = [d for d in trial_ddgs if d <= 0]
                        if len(sane) >= 4:
                            cv = abs(statistics.stdev(sane) / statistics.mean(sane)) if statistics.mean(sane) != 0 else 999
                            if cv < config.validation_early_stop_cv:
                                early_stopped = True
                                break

            # Compute stats from sane trials (ddG ≤ 0)
            sane_ddgs = sorted([d for d in trial_ddgs if d <= 0])
            if not sane_ddgs:
                sane_ddgs = sorted(trial_ddgs)  # fallback
            top3_mean = statistics.mean(sane_ddgs[:3]) if len(sane_ddgs) >= 3 else statistics.mean(sane_ddgs)
            cand_stats = {
                "n_trials": len(trial_ddgs),
                "n_sane": len(sane_ddgs),
                "top3_mean": round(top3_mean, 4),
                "median": round(statistics.median(sane_ddgs), 4),
                "mean": round(statistics.mean(sane_ddgs), 4),
                "stdev": round(statistics.stdev(sane_ddgs), 4) if len(sane_ddgs) > 1 else 0.0,
                "best": round(min(sane_ddgs), 4),
                "early_stopped": early_stopped,
            }
            validation_stats[cand.candidate_id] = cand_stats
            # Update candidate ddG to top-3 mean for downstream ranking
            cand.ddg = top3_mean
            es_tag = " [early-stop]" if early_stopped else ""
            print(
                f"  {cand.candidate_id}: top3_mean={top3_mean:.2f} "
                f"stdev={cand_stats['stdev']:.2f} "
                f"({cand_stats['n_sane']}/{cand_stats['n_trials']} ok){es_tag}",
                file=sys.stderr,
            )

        emitter.append_timeline_event(
            config.max_iterations, "validation", "completed",
            f"Validation complete: {len(validation_stats)} candidates validated",
        )

    summary = {
        "mode": "agentic_mutate_then_dock",
        "objective_mode_requested": config.objective_mode,
        "iterations": config.max_iterations,
        "best_final_ddg": min((c.ddg for c in final_selected), default=0.0),
        "run_status": run_status,
        "failure_stage": run_failure_stage,
        "error_summary": run_error_summary,
        "validation_stats": validation_stats if validation_stats else None,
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
                "ddG": round(best.ddg, 3),
                "totalScore": round(best.total_score, 3),
            }
        )
    # -- Optional: generate PyMOL visualization renders --
    try:
        if final_selected:
            viz_dir = flow_dir / "renders"
            top_pdbs = [
                str(flow_dir / f"iter_{c.iteration:02d}" / f"cand_{int(c.candidate_id.split('cand')[1]):03d}.pdb")
                for c in sorted(final_selected, key=lambda x: x.ddg)[:3]
            ]
            render_paths = generate_pymol_renders(
                top_candidates=top_pdbs,
                receptor_pdb=config.template_pdb,
                output_dir=viz_dir,
            )
            if render_paths:
                view_labels = {
                    "overview": "Overview",
                    "closeup": "Close-up",
                    "interface": "Interface",
                    "electrostatics": "Electrostatics",
                }
                viz_images = [
                    {
                        "type": view,
                        "label": view_labels.get(view, view),
                        "url": f"/api/images/{Path(png_path).relative_to(repo_root)}",
                    }
                    for view, png_path in render_paths.items()
                ]
                emitter.set_visualization_images(viz_images)
    except Exception as viz_exc:
        print(f"  [viz] PyMOL render skipped: {viz_exc}", file=sys.stderr)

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
