from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List

from .arms import Arm1SmallMolRunner, Arm2FlexPepRunner, Arm3DeNovoRunner, ArmRunner
from .clients import NimClientBundle
from .config import SiloAConfig, config_hash, load_config
from .models import ArmResult, CandidateRecord, RunStatus
from .scoring import UnifiedScorer


@dataclass(frozen=True)
class PipelineResult:
    run_id: str
    config_hash: str
    arm_results: Dict[str, ArmResult]
    ranked_candidates: List[CandidateRecord]
    manifest: Dict[str, object]


class SiloAOrchestrator:
    def __init__(
        self,
        config_path: str,
        client_bundle: NimClientBundle,
        output_root: Path | None = None,
    ):
        self.config_path = config_path
        self.config = load_config(config_path)
        self.clients = client_bundle
        self.output_root = Path(output_root or self.config.output.root)
        self.scorer = UnifiedScorer(self.config.scoring)

    def _build_arms(self) -> List[ArmRunner]:
        return [Arm1SmallMolRunner(), Arm2FlexPepRunner(), Arm3DeNovoRunner()]

    def execute(self) -> PipelineResult:
        run_id = f"silo_a_{datetime.utcnow():%Y%m%d_%H%M%S}"
        self.output_root.mkdir(parents=True, exist_ok=True)

        arm_results: Dict[str, ArmResult] = {}
        all_candidates: List[CandidateRecord] = []

        for arm in self._build_arms():
            result = arm.run(self.config, self.clients)
            arm_results[arm.name.value] = result
            all_candidates.extend(result.candidates)

        ranked = self.scorer.rank_candidates(all_candidates)

        manifest = {
            "run_id": run_id,
            "config_path": self.config_path,
            "config_hash": config_hash(self.config),
            "timestamp": datetime.utcnow().isoformat(),
            "arm_summary": {
                name: {
                    "status": r.status.value,
                    "candidates": len(r.candidates),
                    "errors": len(r.errors),
                }
                for name, r in arm_results.items()
            },
            "total_ranked": len(ranked),
        }

        manifest_path = self.output_root / self.config.output.manifest_name
        manifest_path.write_text(json.dumps(manifest, indent=2, default=str))

        return PipelineResult(
            run_id=run_id,
            config_hash=config_hash(self.config),
            arm_results=arm_results,
            ranked_candidates=ranked,
            manifest=manifest,
        )
