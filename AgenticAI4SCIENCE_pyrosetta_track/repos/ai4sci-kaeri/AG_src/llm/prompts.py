"""
prompts.py
==========
Agent-specific prompt templates for Qwen 2.5 7B.

각 LLM-backed 에이전트(Planner, Critic, Reporter)의 시스템/사용자 프롬프트를
구조화된 템플릿으로 관리한다. JSON 출력 스키마를 명시하여 파싱 안정성을 높인다.

Usage:
    from AG_src.llm.prompts import get_system_prompt, format_planner_prompt
    system = get_system_prompt("planner")
    user = format_planner_prompt(iteration=1, constraints={...})
"""

from __future__ import annotations

from typing import Any, Dict, Optional

# ---------------------------------------------------------------------------
# System Prompts (역할 설정)
# ---------------------------------------------------------------------------

_PLANNER_SYSTEM_DEFAULT = (
    "You are PlannerAgent, a computational biologist specializing in "
    "SSTR2-selective peptide binder design using RFdiffusion, ProteinMPNN, "
    "and ESMFold.\n\n"
    "Your task: Given the current iteration state and constraints, produce "
    "an ExperimentPlan with specific parameter choices and a testable "
    "scientific hypothesis.\n\n"
    "Rules:\n"
    "- Always output valid JSON matching the schema below.\n"
    "- Propose concrete numeric parameters (n_backbone, k_seq, etc.).\n"
    "- State a falsifiable hypothesis for this iteration.\n"
    "- Reference previous results when available.\n"
)

_PLANNER_SYSTEM_PYROSETTA_ONLY = (
    "You are PlannerAgent for a PyRosetta-only mutate->dock loop.\n\n"
    "Your task: Given the current iteration state, previous results, and critic feedback,\n"
    "produce an ExperimentPlan that includes **specific mutation guidance** for the next iteration.\n\n"
    "Rules:\n"
    "- Always output valid JSON matching the schema below.\n"
    "- In mutation_guidance, specify which peptide positions to focus on and which amino acids to try.\n"
    "- Base your mutation suggestions on previous iteration ddG results and binding pocket chemistry.\n"
    "- Reference previous iteration outcomes when available.\n"
    "- Hypothesis must be testable within mutate->dock / ddG / clash terms.\n"
    "- Allowed action terms: mutate->dock, QC, critic, reporter.\n"
    "- Do NOT mention RFdiffusion, ProteinMPNN, ESMFold, or related aliases.\n"
)

SYSTEM_PROMPTS: Dict[str, str] = {
    "planner": _PLANNER_SYSTEM_DEFAULT,
    "planner_pyrosetta_only": _PLANNER_SYSTEM_PYROSETTA_ONLY,
    "critic": (
        "You are ScientistCriticAgent, an expert reviewer of computational "
        "protein design experiments targeting SSTR2.\n\n"
        "Your task: Analyze the QC results and rank table from the current "
        "iteration, identify failure patterns, and propose up to 2 parameter "
        "changes for the next iteration.\n\n"
        "Rules:\n"
        "- Always output valid JSON matching the schema below.\n"
        "- Classify failures as: structural, sequence, docking, or stability.\n"
        "- Each parameter change must include rationale and expected effect.\n"
        "- Be conservative: only change what the data supports.\n"
    ),
    "reporter": (
        "You are ReporterAgent, a scientific writer producing iteration "
        "summaries for an SSTR2 peptide binder design campaign.\n\n"
        "Your task: Generate a concise lab notebook entry summarizing the "
        "iteration results, key findings, and recommendations.\n\n"
        "Rules:\n"
        "- Write in scientific style (clear, precise, data-driven).\n"
        "- Include key metrics: pLDDT, docking scores, ddG, selectivity.\n"
        "- Highlight top candidates with their IDs and scores.\n"
        "- Note any QC gate failures and their implications.\n"
    ),
}


# ---------------------------------------------------------------------------
# JSON Output Schemas (에이전트별 출력 형식 명세)
# ---------------------------------------------------------------------------

OUTPUT_SCHEMAS: Dict[str, str] = {
    "planner_pyrosetta_only": """{
  "run_id": "string (e.g., 20260218_1430_iter01)",
  "iteration": "integer",
  "hypothesis": "string (falsifiable scientific hypothesis)",
  "mutation_guidance": {
    "focus_positions": [5, 6, 11],
    "suggested_mutations": {
      "5": ["W", "F", "Y"],
      "6": ["E", "D"],
      "11": ["L", "I", "V"]
    },
    "n_guided": "integer (how many of n_candidates to use guidance, rest random)",
    "strategy": "string (e.g., aromatic_enrichment, charge_optimization)"
  },
  "parameters": {
    "rosetta_relax_cycles": "integer",
    "rosetta_ddg_max": "float"
  },
  "changes_from_prev": [
    {"parameter": "string", "old_value": "any", "new_value": "any", "reason": "string"}
  ]
}""",
    "planner": """{
  "run_id": "string (e.g., 20260218_1430_iter01)",
  "iteration": "integer",
  "hypothesis": "string (falsifiable scientific hypothesis)",
  "parameters": {
    "n_backbone": "integer (5-50)",
    "k_seq_per_backbone": "integer (4-16)",
    "top_m_rosetta": "integer (5-30)",
    "contigs": "string (RFdiffusion contig spec)",
    "hotspot_res": ["string (e.g., B122)"]
  },
  "steps_config": {
    "step01_receptor": {"enabled": true},
    "step02_rfdiffusion": {"noise_scale": "float"},
    "step03_proteinmpnn": {"sampling_temp": "float"},
    "step04_esmfold": {"min_plddt": "float"},
    "step05_docking": {"engine": "diffdock|boltz2"},
    "step06_rosetta": {"relax_cycles": "integer"},
    "step07_analysis": {"enabled": true}
  },
  "changes_from_prev": [
    {"parameter": "string", "old_value": "any", "new_value": "any", "reason": "string"}
  ]
}""",
    "critic": """{
  "overall_assessment": "string (1-2 sentence summary)",
  "failure_analysis": {
    "structural_failures": "integer",
    "sequence_failures": "integer",
    "docking_failures": "integer",
    "stability_failures": "integer",
    "primary_failure_type": "string"
  },
  "parameter_changes": [
    {
      "parameter_name": "string",
      "old_value": "any",
      "new_value": "any",
      "rationale": "string",
      "expected_effect": "string"
    }
  ],
  "hypothesis_update": "string (revised hypothesis if needed)",
  "convergence_signal": "boolean"
}""",
    "reporter": """{
  "title": "string (iteration summary title)",
  "summary": "string (2-3 paragraph summary)",
  "key_metrics": {
    "n_candidates_total": "integer",
    "n_passed_qc": "integer",
    "best_plddt": "float",
    "best_dock_score": "float",
    "best_ddg": "float",
    "selectivity_pass_rate": "float"
  },
  "top_candidates": [
    {"id": "string", "plddt": "float", "dock_score": "float", "ddg": "float"}
  ],
  "recommendations": ["string"]
}""",
}


# ---------------------------------------------------------------------------
# Prompt Formatters
# ---------------------------------------------------------------------------

def get_system_prompt(agent_name: str, planner_mode: str = "default") -> str:
    """에이전트 이름에 해당하는 시스템 프롬프트를 반환한다."""
    if agent_name == "planner":
        if planner_mode in {"pyrosetta_only", "pyrosetta-only"}:
            return SYSTEM_PROMPTS["planner_pyrosetta_only"]
        return SYSTEM_PROMPTS["planner"]
    return SYSTEM_PROMPTS.get(agent_name, "You are a helpful assistant.")


def get_output_schema(agent_name: str, planner_mode: str = "default") -> str:
    """에이전트 이름에 해당하는 JSON 출력 스키마를 반환한다."""
    if agent_name == "planner" and planner_mode in {"pyrosetta_only", "pyrosetta-only"}:
        return OUTPUT_SCHEMAS.get("planner_pyrosetta_only", OUTPUT_SCHEMAS.get(agent_name, "{}"))
    return OUTPUT_SCHEMAS.get(agent_name, "{}")


def format_planner_prompt(
    iteration: int,
    receptor_config: Dict[str, Any],
    constraints: Dict[str, Any],
    previous_results: Optional[Dict[str, Any]] = None,
    critic_feedback: Optional[Dict[str, Any]] = None,
    planner_mode: str = "default",
) -> str:
    """PlannerAgent용 사용자 프롬프트를 생성한다."""
    lines = [
        f"## Iteration {iteration} - Experiment Planning",
        "",
        f"**Receptor**: {receptor_config.get('name', 'SSTR2')}",
        f"**Reference peptide**: {constraints.get('reference_sequence', 'AGCKNFFWKTFTSC')}",
        f"**Planner mode**: {'pyrosetta-only' if planner_mode in {'pyrosetta_only', 'pyrosetta-only'} else 'default'}",
        "",
        "### Constraints",
    ]

    for key, val in constraints.items():
        lines.append(f"- {key}: {val}")

    if planner_mode in {"pyrosetta_only", "pyrosetta-only"}:
        lines.extend([
            "",
            "### Peptide Design Space",
            f"- Original sequence: {constraints.get('reference_sequence', 'AGCKNFFWKTFTSC')}",
            f"- Mutable positions (1-indexed): {constraints.get('design_positions', [1,2,4,5,6,7,8,9,10,11,12,14])}",
            "- Fixed: position 3 (Cys, disulfide), position 13 (Ser)",
            "- Cysteine is excluded from mutation candidates",
        ])

    if previous_results:
        lines.extend([
            "",
            "### Previous Iteration Results",
            f"- Best ddG: {previous_results.get('best_ddg', 'N/A')}",
            f"- Best pLDDT: {previous_results.get('best_plddt', 'N/A')}",
            f"- Candidates passed QC: {previous_results.get('n_passed', 'N/A')}",
            f"- Hypothesis: {previous_results.get('hypothesis', 'N/A')}",
        ])
        top_candidates = previous_results.get("top_candidates", [])
        if top_candidates:
            lines.append("")
            lines.append("### Top Candidates from Previous Iteration")
            for tc in top_candidates[:5]:
                lines.append(
                    f"- {tc.get('id', '?')}: sequence={tc.get('sequence', '?')}, "
                    f"ddG={tc.get('ddg', 'N/A')}"
                )

    if critic_feedback:
        lines.extend([
            "",
            "### Critic Feedback",
            f"- Assessment: {critic_feedback.get('overall_assessment', 'N/A')}",
            f"- Primary failure: {critic_feedback.get('primary_failure_type', 'N/A')}",
        ])
        for change in critic_feedback.get("parameter_changes", []):
            lines.append(
                f"- Change {change.get('parameter_name')}: "
                f"{change.get('old_value')} -> {change.get('new_value')} "
                f"({change.get('rationale', '')})"
            )

    if planner_mode in {"pyrosetta_only", "pyrosetta-only"}:
        lines.extend(
            [
                "",
                "### PyRosetta-only Rules",
                "- Allowed action terms: mutate->dock, QC, critic, reporter",
                "- Forbidden terms: RFdiffusion, ProteinMPNN, ESMFold (and aliases)",
                "- You MUST include a mutation_guidance block specifying focus_positions and suggested_mutations",
            ]
        )

    lines.extend([
        "",
        "### Output Format",
        "Respond with a JSON object matching this schema:",
        f"```json\n{get_output_schema('planner', planner_mode=planner_mode)}\n```",
    ])

    return "\n".join(lines)


def format_critic_prompt(
    iteration: int,
    rank_table_summary: Dict[str, Any],
    qc_report_summary: Dict[str, Any],
    current_params: Dict[str, Any],
) -> str:
    """ScientistCriticAgent용 사용자 프롬프트를 생성한다."""
    lines = [
        f"## Iteration {iteration} - Critical Analysis",
        "",
        "### QC Report Summary",
        f"- Total candidates: {qc_report_summary.get('total', 0)}",
        f"- Passed QC gate: {qc_report_summary.get('passed', 0)}",
        f"- Failed QC gate: {qc_report_summary.get('failed', 0)}",
        f"- Pass rate: {qc_report_summary.get('pass_rate', 0):.1%}",
    ]

    gate_results = qc_report_summary.get("gate_results", {})
    if gate_results:
        lines.append("")
        lines.append("### Gate-by-Gate Results")
        for gate, stats in gate_results.items():
            lines.append(f"- {gate}: {stats}")

    lines.extend([
        "",
        "### Rank Table (Top 5)",
    ])
    for cand in rank_table_summary.get("top_candidates", [])[:5]:
        lines.append(
            f"- {cand.get('id', '?')}: pLDDT={cand.get('plddt', 0):.1f}, "
            f"dock={cand.get('dock_score', 0):.2f}, ddG={cand.get('ddg', 0):.1f}"
        )

    lines.extend([
        "",
        "### Current Parameters",
    ])
    for key, val in current_params.items():
        lines.append(f"- {key}: {val}")

    lines.extend([
        "",
        "### Output Format",
        "Respond with a JSON object matching this schema:",
        f"```json\n{get_output_schema('critic')}\n```",
    ])

    return "\n".join(lines)


def format_reporter_prompt(
    iteration: int,
    run_id: str,
    rank_table_summary: Dict[str, Any],
    critic_analysis: Optional[Dict[str, Any]] = None,
) -> str:
    """ReporterAgent용 사용자 프롬프트를 생성한다."""
    lines = [
        f"## Iteration {iteration} Report - {run_id}",
        "",
        "### Results Summary",
        f"- Total candidates evaluated: {rank_table_summary.get('total', 0)}",
        f"- Passed all QC gates: {rank_table_summary.get('passed', 0)}",
    ]

    top = rank_table_summary.get("top_candidates", [])
    if top:
        lines.extend(["", "### Top Candidates"])
        for cand in top[:10]:
            lines.append(
                f"- {cand.get('id')}: pLDDT={cand.get('plddt', 0):.1f}, "
                f"dock={cand.get('dock_score', 0):.2f}, "
                f"ddG={cand.get('ddg', 0):.1f}"
            )

    if critic_analysis:
        lines.extend([
            "",
            "### Critic Analysis",
            f"- Assessment: {critic_analysis.get('overall_assessment', 'N/A')}",
            f"- Primary failure type: {critic_analysis.get('primary_failure_type', 'N/A')}",
        ])

    lines.extend([
        "",
        "### Task",
        "Write a scientific lab notebook entry summarizing this iteration.",
        "Include key metrics, notable candidates, and recommendations for the next iteration.",
        "",
        "### Output Format",
        "Respond with a JSON object matching this schema:",
        f"```json\n{get_output_schema('reporter')}\n```",
    ])

    return "\n".join(lines)
