from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Dict, List

from .config import load_config
from .constraint_compiler import ConstraintCompiler, ValidationResult
from .docking import DockingResult, DockingRunner, MockDockingRunner
from .filters import DrugabilityFilter
from .gates import DefaultHILGate, Gate1Report, Gate2Report, Gate3Report, HILGate
from .generator import MutantGenerator
from .scoring import MultiObjectiveScorer
from .stability import SequenceStabilityEstimator, StabilityEstimator


@dataclass(frozen=True)
class OrchestratorResult:
    total_generated: int
    filtered_count: int
    scored_count: int
    top_candidates: List[dict]
    manifest: Dict[str, object]


class SiloBOrchestrator:
    def __init__(
        self,
        config_path: str,
        docking_runner: DockingRunner | None = None,
        gate_impl: HILGate | None = None,
        stability_estimator: StabilityEstimator | None = None,
    ):
        self.config_path = config_path
        self.config = load_config(config_path)
        self.docking_runner = docking_runner or MockDockingRunner()
        self.gates = gate_impl or DefaultHILGate()
        self.stability_estimator = stability_estimator or SequenceStabilityEstimator()
        self.validator = ConstraintCompiler(self.config)
        self.compiled = self.validator.compile()

    def _validate_candidates(self, candidates: List[str]) -> List[ValidationResult]:
        return [self.validator.validate_sequence(candidate) for candidate in candidates]

    def _run_docking(self, sequences: List[str]) -> List[DockingResult]:
        receptor = self.config.sequence_metadata.receptor.name
        return self.docking_runner.dock_batch(sequences, receptor_pdb=receptor)

    def _compute_hil_confidence(
        self,
        validation: ValidationResult,
        dock_result: DockingResult,
        druggability: float,
        diversity: float,
    ) -> float:
        score = 1.0
        score -= len(validation.hard_violations) * 0.3
        score -= len(validation.soft_violations) * 0.1
        if not dock_result.success:
            score -= 0.4
        score -= max(0.0, 0.5 - druggability) * 0.2
        score -= max(0.0, 0.3 - diversity) * 0.2
        return round(max(0.0, min(1.0, score)), 4)

    def _diversity_metric(self, sequence: str, existing: List[str]) -> float:
        if not existing:
            return 1.0
        distances = []
        for previous in existing:
            if len(previous) != len(sequence):
                return 0.0
            distance = sum(a != b for a, b in zip(sequence, previous))
            distances.append(distance / float(len(sequence)))
        return min(distances) if distances else 1.0

    def run(self) -> OrchestratorResult:
        generator = MutantGenerator(self.compiled, self.config)
        seed = int(self.config.orchestration.seed_lineage.stage_seeds.get("candidate_generation", self.config.seed))
        total_target = int(self.config.generator.budget.total_candidates)
        total_target = min(total_target, max(1, self.compiled.design_space_size))

        generated = generator.sample_diverse(total_target, seed=seed)
        validation = self._validate_candidates(generated)
        filterer = DrugabilityFilter()

        filtered: List[str] = []
        filter_results = []
        for candidate, valid in zip(generated, validation):
            filter_result = filterer.filter_candidate(candidate)
            filter_results.append(filter_result)
            if not valid.valid:
                continue
            if filter_result.passed:
                filtered.append(candidate)

        gate1: Gate1Report = self.gates.gate_1_review(generated, filter_results)
        if not self.gates.request_approval(gate1):
            return OrchestratorResult(
                total_generated=len(generated),
                filtered_count=0,
                scored_count=0,
                top_candidates=[],
                manifest={"gate1": asdict(gate1)},
            )

        docking_results = self._run_docking(filtered)
        scorer = MultiObjectiveScorer(self.config.scoring)
        scored: List[dict] = []
        template_seq = self.config.sequence_metadata.peptide.template_sequence
        for candidate, dock_result in zip(filtered, docking_results):
            valid = self.validator.validate_sequence(candidate)
            if not valid.valid:
                continue

            stability_result = self.stability_estimator.estimate(candidate, template_seq)
            diversity = self._diversity_metric(candidate, [item["sequence"] for item in scored])
            druggability = 1.0 - filterer.check_aggregation_prone(candidate)
            hil_confidence = self._compute_hil_confidence(
                valid, dock_result, druggability, diversity,
            )
            scored_candidate: dict = {
                "sequence": candidate,
                "dg": dock_result.dg,
                "stability": stability_result.score,
                "stability_components": stability_result.components,
                "druggability": druggability,
                "diversity": diversity,
                "hil_confidence": hil_confidence,
                "hard_violations": valid.hard_violations,
                "soft_violations": valid.soft_violations,
                "docking_result": dock_result,
                "docking_success": dock_result.success,
            }
            scored_candidate["score"] = scorer.score_candidate(
                dg=scored_candidate["dg"],
                stability=scored_candidate["stability"],
                druggability=scored_candidate["druggability"],
                diversity=scored_candidate["diversity"],
                hil_confidence=scored_candidate["hil_confidence"],
                hard_violations=valid.hard_violations,
                soft_violations=valid.soft_violations,
            )
            scored.append(scored_candidate)

        ranked = scorer.rank_candidates(scored)
        gate2: Gate2Report = self.gates.gate_2_review(ranked)
        if not self.gates.request_approval(gate2):
            return OrchestratorResult(
                total_generated=len(generated),
                filtered_count=len(filtered),
                scored_count=len(ranked),
                top_candidates=[],
                manifest={"gate1": asdict(gate1), "gate2": asdict(gate2)},
            )

        refined = ranked[: max(1, min(3, len(ranked)))]
        gate3 = self.gates.gate_3_review(refined)
        if not self.gates.request_approval(gate3):
            return OrchestratorResult(
                total_generated=len(generated),
                filtered_count=len(filtered),
                scored_count=len(ranked),
                top_candidates=[],
                manifest={"gate1": asdict(gate1), "gate2": asdict(gate2), "gate3": asdict(gate3)},
            )

        manifest: Dict[str, object] = {
            "config_path": self.config_path,
            "stage_counts": {
                "generated": len(generated),
                "filtered": len(filtered),
                "scored": len(ranked),
            },
            "gate1": asdict(gate1),
            "gate2": asdict(gate2),
            "gate3": asdict(gate3),
            "generator_strategy": generator.strategy,
        }
        return OrchestratorResult(
            total_generated=len(generated),
            filtered_count=len(filtered),
            scored_count=len(ranked),
            top_candidates=refined,
            manifest=manifest,
        )
