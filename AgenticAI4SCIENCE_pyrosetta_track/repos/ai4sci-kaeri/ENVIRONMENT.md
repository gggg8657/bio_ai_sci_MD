# ENVIRONMENT.md

## Runtime Environment

| Component | Version | Notes |
|-----------|---------|-------|
| Python | 3.12.12 | `bio-tools` conda 환경 |
| Node.js | 20.20.0 | 프론트엔드 빌드/개발 |
| npm | 11.11.0 | 패키지 관리 |
| Conda env | `bio-tools` | CPU 기본, GPU PyTorch/PyRosetta 선택 |
| CUDA | `cpu` (default) | GPU 환경 시 CUDA 12.x 호환 |

## Python Packages (bio-tools)

| Package | Version |
|---------|---------|
| PyRosetta | 2026.06+release |
| PyMOL (open-source) | 3.1.0 |
| FastAPI + uvicorn | backend API 서버 |
| pytest | 테스트 프레임워크 |

## Frontend Dependencies (주요)

| Package | Version |
|---------|---------|
| react | ^19.2.0 |
| react-dom | ^19.2.0 |
| molstar | ^5.6.1 |
| vitest | ^4.0.18 |
| @testing-library/react | ^16.3.2 |
| @testing-library/jest-dom | ^6.9.1 |
| @testing-library/user-event | ^14.6.1 |
| @vitejs/plugin-react | ^5.1.1 |
| lucide-react | ^0.574.0 |
| @radix-ui/react-tooltip | ^1.2.8 |

## CREATE

```bash
conda create -n bio-tools python=3.12 -y
conda activate bio-tools
pip install -r requirements.txt    # if/when provided
```

## ACTIVATE

```bash
conda activate bio-tools
```

## VERIFY

```bash
python -V                           # 3.12.12
python -c "import pyrosetta; print(pyrosetta.__version__)"
node -v                             # v20.20.0
npm -v                              # 11.11.0
```

## RUN

```bash
# 파이프라인
python scripts/run_pyrosetta_flow.py --input data/fold_test1_model_0.pdb --max-iterations 5 --planner-mode pyrosetta-only

# 메인 진입점
python run_pipeline_live.py --enable-pyrosetta-flow --pyrosetta-input data/fold_test1_model_0.pdb

# 백엔드 API (FastAPI)
python3 -m uvicorn backend.main:app --host 0.0.0.0 --port 8787

# 프론트엔드
cd frontend && npm run dev
```

## TEST

```bash
# 프론트엔드 (32 tests — Vitest + RTL)
cd frontend && npx vitest run

# 백엔드 + 파이프라인 (118 tests — pytest, 93% coverage)
python -m pytest pyrosetta_flow/tests/ -v

# 컴파일 체크
python -m compileall pyrosetta_flow AG_src scripts
```

## NOTES

- PyRosetta and GPU stack can vary by machine; verify import/runtime before long runs.
- Results are saved under `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/`.
- Status API fields to check: `timeline`, `rosetta_substeps`, `historical_candidates`.
- Backend is FastAPI with 6 routers in `backend/routers/` (admet, analysis, experiment, static, status, validation).
