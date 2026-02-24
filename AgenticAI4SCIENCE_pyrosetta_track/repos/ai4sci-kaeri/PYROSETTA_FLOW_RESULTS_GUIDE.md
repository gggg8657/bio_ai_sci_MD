# PyRosetta Flow Results Guide

PyRosetta-only agentic mutate->dock 실행 결과를 빠르게 확인하는 절차입니다.

## 1) Iteration 산출물 위치

- PDB: `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/cand_YYY.pdb`
- PyMOL render script: `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/07_viz/*_render.pml`
- 리포트: `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/08_reports/summary.md`
- 랭킹 테이블: `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/08_reports/rank_table.csv`

## 2) 3D 확인 절차

### PyMOL GUI로 후보 구조 열기

```bash
pymol runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/cand_YYY.pdb
```

### 렌더 스크립트 재생성/재실행

```bash
pymol -c runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/07_viz/*_render.pml
```

## 3) API 상태 확인 포인트

- 상태 엔드포인트: `http://localhost:8787/api/status`
- 핵심 필드:
  - `timeline`: iteration별 이벤트 흐름과 continue 이벤트 확인
  - `rosetta_substeps`: mutate/refine/score/qc 단계 상태 확인
  - `historical_candidates`: 누적 후보 기록 확인

## 4) 실행 예시

```bash
python scripts/run_pyrosetta_flow.py \
  --input <template_complex.pdb> \
  --max-iterations 5 \
  --planner-mode pyrosetta-only
```

## 5) 계획 검증 체크리스트

### 5-1. 5회 루프 강제 검증

실행 후 artifact JSON에서 `iterations` 길이와 상태 이벤트를 확인합니다.

```bash
python - <<'PY'
import json
from pathlib import Path
p = Path("runs/pyrosetta_flow/pyrosetta_flow_artifacts.json")
d = json.loads(p.read_text(encoding="utf-8"))
iters = d.get("iterations", [])
print("iterations_len =", len(iters))
print("summary_iterations =", d.get("summary", {}).get("iterations"))
PY
```

### 5-2. Planner 문구 검증 (금지 키워드)

각 iteration hypothesis에 금지 키워드가 없는지 확인합니다.

```bash
python - <<'PY'
import json
from pathlib import Path
blocked = ("rfdiffusion", "proteinmpnn", "esmfold")
d = json.loads(Path("runs/pyrosetta_flow/pyrosetta_flow_artifacts.json").read_text(encoding="utf-8"))
for i, it in enumerate(d.get("iterations", []), 1):
    hyp = (it.get("summary", {}) or {}).get("hypothesis", "")
    hit = [k for k in blocked if k in hyp.lower()]
    print(f"iter_{i:02d}:", "OK" if not hit else f"FOUND {hit}")
PY
```

### 5-3. 산출물 존재 검증

최소 1개 iteration에서 아래 파일이 존재해야 합니다.

- `cand_*.pdb`
- `07_viz/*_render.pml`
- `08_reports/summary.md`
- `08_reports/rank_table.csv`

### 5-4. 정적 검증

```bash
python -m compileall pyrosetta_flow AG_src scripts
```
