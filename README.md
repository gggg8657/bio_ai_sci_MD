# PRST_N_FM

**SSTR2 타겟 방사선의약품 후보 탐색 — AI Co-Scientist 파이프라인**

SSTR2(P30874)에 대한 SST-14 기반 변이/대체 리간드 탐색을 자동화하는 dual-silo 파이프라인.
- **Silo A**: 3-Arm 가상 스크리닝 (소분자 MolMIM, 펩타이드 FlexPep, de novo RFdiffusion)
- **Silo B**: HIL SST-14 돌연변이 생성 (제약 컴파일 → 필터 → 도킹 → 안정성 → 다목적 스코어링 → 게이트)

두 파이프라인은 YAML config 기반 오케스트레이션, NVIDIA NIM API 클라이언트 추상화, 가중치 기반 점수 정합을 공유한다.

> 상세 아키텍처: [docs/SYSTEM_ARCHITECTURE.md](docs/SYSTEM_ARCHITECTURE.md)

---

## 환경 설치

### 요구사항

- Ubuntu 22.04 / WSL2
- Miniconda 또는 Anaconda
- NVIDIA API 키 (`nvapi-` 접두사, [build.nvidia.com](https://build.nvidia.com)에서 발급) -- GPU 불필요

### 빠른 시작

```bash
# 1. 레포 클론
git clone https://github.com/MD-Agent/PRST_N_FM.git
cd PRST_N_FM

# 2. Conda 환경 생성 (PyRosetta + FoldMason + PyMOL 포함)
conda env create -f environment-bio-tools.yml

# 3. 활성화
conda activate bio-tools

# 4. 환경 검증
python scripts/verify_bio_tools_env.py

# 5. BioNeMo API 의존성 (선택)
pip install -r bionemo/requirements.txt

# 6. API 키 설정
echo "nvapi-YOUR_KEY" > molmim.key
```

또는 원클릭 스크립트:

```bash
bash scripts/setup_ubuntu2204.sh
```

### 포함 도구

#### 로컬 도구 (Conda `bio-tools`)

| 도구 | 버전 | 용도 |
|------|------|------|
| PyRosetta | 2026.06 | 분자 모델링 (scoring, relax, docking) |
| FoldMason | 4.dd3c235 | 구조 기반 다중 정렬 + lDDT 평가 |
| PyMOL | 3.1.0 (OSS) | 분자 시각화 |
| Biopython | 1.86 | 구조 파일 파싱/변환 |
| RDKit | 2025.03.6 | 화학 정보학 |
| Meeko | 0.7.1 | AutoDock-GPU 전처리 |

#### NVIDIA NIM API (GPU 불필요, 클라우드 추론)

| 모델 | 용도 | 클라이언트 |
|------|------|-----------|
| MolMIM | 소분자 생성/QED 최적화 | `bionemo/molmim_client.py` |
| DiffDock | Blind molecular docking | `bionemo/diffdock_client.py` |
| RFdiffusion | De novo 펩타이드 바인더 설계 | `bionemo/rfdiffusion_client.py` |
| ProteinMPNN | 역접힘 (backbone → sequence) | `bionemo/proteinmpnn_client.py` |
| ESMFold | 서열 → 구조 예측 | `bionemo/esmfold_client.py` |

---

## Silo A — 3-Arm Virtual Screening Pipeline

> 코드: [`pipelines/silo_a/`](pipelines/silo_a/) | 설정: [`sstr2_a_default.yaml`](pipelines/silo_a/configs/sstr2_a_default.yaml)

SSTR2에 대해 기존 리간드(SST-14)보다 더 강하게 결합하는 분자를 3가지 경로로 병렬 탐색:

```
                      AlphaFold3 복합체
                     (SSTR2 + Somatostatin)
                            |
                  바인딩 포켓 분석 (35잔기)
                     /      |       \
             Arm 1         Arm 2         Arm 3
           소분자        펩타이드       De Novo
          MolMIM        변이체       RFdiffusion
             |             |             |
         DiffDock      FlexPepDock   ProteinMPNN
           도킹           도킹           |
             |             |         ESMFold
              \            |         /
                통합 랭킹 & 비교
```

### 주요 결과

| Arm | 방법 | 후보 수 | 주요 지표 | 상태 |
|-----|------|---------|----------|------|
| 1 | 소분자 (MolMIM + DiffDock) | 40 (15 도킹) | QED=0.94, confidence=-3.0 | 완료 |
| 2 | 펩타이드 변이체 | 13 | Ala scan + 강화 변이체 | 분석 완료 |
| 3 | De Novo (RFdiff + MPNN + ESMFold) | 16 | pLDDT=81.4 (최고) | 완료 |
| **통합** | **FastDesign + De Novo 통합 파이프라인** | **20** | **가중합 스코어 랭킹** | **완료** |

```bash
# 테스트 실행
python3 -m pytest pipelines/silo_a/tests/ -q   # 9 tests
```

### 노트북

| 노트북 | 설명 |
|--------|------|
| [`SSTR2_SST14_demo.ipynb`](notebooks/SSTR2_SST14_demo.ipynb) | FastDesign 기반 펩타이드 서열 최적화 (py3Dmol 3D 뷰어 포함) |
| [`demo_sstr2_virtual_screening.ipynb`](notebooks/demo_sstr2_virtual_screening.ipynb) | 3-Arm 가상 스크리닝 결과 시각화 |
| [`unified_sstr2_binder_discovery.ipynb`](notebooks/unified_sstr2_binder_discovery.ipynb) | FastDesign + De Novo 통합 파이프라인 |
| [`presentation_sstr2_pipeline.ipynb`](notebooks/presentation_sstr2_pipeline.ipynb) | 발표용 결과 대시보드 |

> 상세 보고서: [experiments/00_FULL_REPORT.md](experiments/00_FULL_REPORT.md)

---

## Silo B — HIL SST-14 Mutant Generation Pipeline

> 코드: [`pipelines/silo_b/`](pipelines/silo_b/) | 설정: [`sst14_mutation_default.yaml`](pipelines/silo_b/configs/sst14_mutation_default.yaml)

SST-14 (`AGCKNFFWKTFTSC`)를 템플릿으로 SSTR2 결합성을 개선한 돌연변이 후보를 생성하고, Human-in-the-Loop(HIL) 3단계 게이트로 정제하는 시스템.

```
Config → Constraint Compiler → Generator → Drugability Filter
  → Docking (PyRosetta FlexPepDock) → Stability Estimator
  → Multi-Objective Scoring → HIL Gate 1/2/3 → Top Candidates
```

| 모듈 | 파일 | 역할 |
|------|------|------|
| Config | `src/config.py` | Pydantic 기반 YAML 스키마 (30+ 모델) |
| Constraint | `src/constraint_compiler.py` | frozen/pharmacophore/pairwise 제약 컴파일 |
| Generator | `src/generator.py` | enumerate/sampling/GA-BO 전략 자동 선택 |
| Filter | `src/filters.py` | NG/DG 모티프, Met 산화, aggregation |
| Docking | `src/docking.py` | PyRosettaDockingRunner + MockDockingRunner |
| Stability | `src/stability.py` | SequenceStabilityEstimator (Kyte-Doolittle 5지표) |
| Scoring | `src/scoring.py` | dG/stability/druggability/diversity/HIL confidence 가중합 |
| Gates | `src/gates.py` | 3단계 HIL 게이트 (static → docking triage → human) |
| Orchestrator | `src/orchestrator.py` | 전체 파이프라인 실행 + manifest 생성 |

```bash
# 테스트 실행
python3 -m pytest pipelines/silo_b/tests/ -q   # 24 tests
```

> 상세 설계: [pipelines/silo_b/docs/ARCHITECTURE.md](pipelines/silo_b/docs/ARCHITECTURE.md)

---

## 실험 기록

| # | 실험 | 설명 | 문서 |
|---|------|------|------|
| 00 | **전체 보고서** | **전체 실험 종합 보고서** | [experiments/00_FULL_REPORT.md](experiments/00_FULL_REPORT.md) |
| 01 | CIF -> PDB 변환 | AlphaFold3 mmCIF 13개 -> PDB 변환 | [experiments/01_cif_to_pdb.md](experiments/01_cif_to_pdb.md) |
| 02 | FoldMason MSA | 3개 모델 구조 정렬, lDDT 0.664 | [experiments/02_foldmason_msa.md](experiments/02_foldmason_msa.md) |
| 03 | PyMOL 시각화 | PDB 로드/시각화 테스트 (WSL) | [experiments/03_pymol_visualization.md](experiments/03_pymol_visualization.md) |
| 04 | PyRosetta 환경구축 | 설치/동작 확인, 향후 계획 | [experiments/04_pyrosetta_setup.md](experiments/04_pyrosetta_setup.md) |
| 05 | SSTR2 Virtual Screening | 3-Arm 가상 스크리닝 파이프라인 | [experiments/05_sstr2_virtual_screening.md](experiments/05_sstr2_virtual_screening.md) |

---

## 파이프라인 개요

### 구조 분석 파이프라인

```mermaid
flowchart TD
  A["Input PDB set (candidates/poses/conditions)"] --> B["MCP: Normalize PDB (chain/altloc/cleanup)"]
  B --> C["Existing Software: Compute dG per candidate"]
  B --> D["FoldMason: Structure-based MSA + Guide Tree + lDDT"]
  C --> E["Evidence Builder: Join dG + FoldMason QC"]
  D --> E
  E --> F["LLM (AI-Scientist) Decision + Rationale"]
  F --> G{Action}
  G -->|Keep| H["Shortlist candidates + supporting evidence"]
  G -->|Recompute| I["Queue recalculation or rerun with fixed inputs"]
  G -->|Discard/Deprioritize| J["Exclude or lower priority"]
  G -->|Explore diversity| K["Pick reps across clusters"]
  H --> L["Evidence Package"]
  I --> L
  J --> L
  K --> L
```

SVG 버전: [docs/pipeline_orchestration.svg](docs/pipeline_orchestration.svg)

---

## 디렉토리 구조

```
PRST_N_FM/
├── README.md                        # 이 파일
├── ENVIRONMENT.md                   # 환경 재현 SSOT
├── environment-bio-tools.yml        # conda 환경 정의
│
├── pipelines/                       # ★ 핵심 파이프라인 코드
│   ├── silo_a/                      # Silo A: 3-Arm Virtual Screening
│   │   ├── configs/sstr2_a_default.yaml
│   │   ├── src/                     # config, models, clients, arms, scoring, orchestrator
│   │   └── tests/                   # unit 9개
│   └── silo_b/                      # Silo B: HIL SST-14 Mutant Generation
│       ├── configs/sst14_mutation_default.yaml
│       ├── src/                     # config, constraint_compiler, generator, filters,
│       │                            #   docking, stability, scoring, gates, orchestrator
│       ├── tests/                   # unit 24개
│       └── docs/                    # ARCHITECTURE.md, METHODOLOGY.md
│
├── bionemo/                         # NVIDIA NIM API 클라이언트 & 레거시 스크립트
│   ├── api_base.py                  # 공통 API 베이스 (NVIDIABaseClient)
│   ├── molmim_client.py             # MolMIM 소분자 생성
│   ├── diffdock_client.py           # DiffDock 도킹
│   ├── rfdiffusion_client.py        # RFdiffusion 백본 설계
│   ├── proteinmpnn_client.py        # ProteinMPNN 역접힘
│   ├── esmfold_client.py            # ESMFold 구조 예측
│   └── 04~07_sstr2_*.py             # 레거시 arm 스크립트 (→ pipelines/silo_a로 이관됨)
│
├── data/fold_test1/                 # AlphaFold3 예측 구조 (PDB/CIF/MSA/Templates)
├── results/sstr2_docking/           # 도킹 결과 (arm1~3, binding_pocket.json)
├── notebooks/                       # Jupyter 노트북 & 실험 결과
├── experiments/                     # 실험 기록 (00~05)
├── scripts/                         # 유틸리티 & 실행 스크립트 (23개)
│
└── docs/                            # 참조 문서
    ├── SYSTEM_ARCHITECTURE.md       # ★ 시스템 아키텍처 전체 문서
    ├── BIONEMO_REFERENCE.md
    ├── PYROSETTA_REFERENCE.md
    ├── FOLDMASON_REFERENCE.md
    ├── PYMOL_REFERENCE.md
    └── ...
```

---

## 스크립트 목록

### 환경 & 유틸리티

| 스크립트 | 설명 |
|---------|------|
| `scripts/setup_ubuntu2204.sh` | Ubuntu 22.04/WSL2 원클릭 환경 설치 (Conda + bio-tools) |
| `scripts/verify_bio_tools_env.py` | Conda 환경 정상 동작 검증 (Biopython, PyRosetta 등) |
| `scripts/cif_to_pdb.py` | mmCIF -> PDB 일괄 변환 (Biopython) |
| `scripts/compile_mermaid.sh` | Mermaid 다이어그램 -> SVG/PNG 컴파일 |
| `scripts/run_pymol_pdb.sh` | PyMOL로 PDB 시각화 실행 래퍼 |
| `scripts/build_autodock_gpu.sh` | AutoDock-GPU 소스 빌드 (CUDA/OpenCL) |

### BioNeMo API 테스트

| 스크립트 | 설명 |
|---------|------|
| `scripts/test_molmim.sh` | MolMIM 클라이언트 동작 테스트 |
| `scripts/test_molmim_curl.sh` | MolMIM API curl 직접 호출 테스트 |
| `scripts/test_diffdock.sh` | DiffDock 클라이언트 동작 테스트 |
| `scripts/test_esmfold.sh` | ESMFold 클라이언트 동작 테스트 |

### SSTR2 파이프라인 실행

| 스크립트 | 설명 |
|---------|------|
| `scripts/run_sstr2_pipeline.sh` | **전체 파이프라인 일괄 실행** (Step 0 + Arm 1~3) |
| `scripts/run_pocket_analysis.sh` | Step 0: 바인딩 포켓 분석 단독 실행 |
| `scripts/run_arm1.sh` | Arm 1: 소분자 스크리닝 실행 |
| `scripts/run_arm2.sh` | Arm 2: 펩타이드 변이체 분석 실행 |
| `scripts/run_arm3.sh` | Arm 3: De Novo 바인더 설계 실행 |
| `scripts/run_arm3_step2.sh` | Arm 3 Step 2: ProteinMPNN 단독 재실행 |
| `scripts/run_arm3_step2_v2.sh` | Arm 3 Step 2: ProteinMPNN + ESMFold 재실행 (수정 버전) |
| `scripts/run_arm3_esmfold.sh` | Arm 3 Step 3: ESMFold 단독 재실행 |
| `scripts/run_scenarios.sh` | MolMIM 시나리오 스크립트(01~03) 일괄 실행 |

### Git 관리

| 스크립트 | 설명 |
|---------|------|
| `scripts/git_status.sh` | Git 상태 + 리모트 정보 확인 |
| `scripts/push_bionemo.sh` | BioNeMo 관련 파일 pull + push |
| `scripts/push_pipeline.sh` | 파이프라인 결과 stage + commit + push |
| `scripts/sync_and_push.sh` | Stash → pull --rebase → pop → push (충돌 방지) |

---

## 참고 문서

### 아키텍처
- [시스템 아키텍처](docs/SYSTEM_ARCHITECTURE.md) -- Silo A/B 전체 구조, 데이터 흐름, ASCII 다이어그램

### 실험 보고서
- [전체 실험 보고서](experiments/00_FULL_REPORT.md)
- [파이프라인 비교 분석](docs/pipeline_comparison.md) -- 4가지 파이프라인 설계 철학/입출력/스코어링 비교
- [데모 노트북 버전 비교](docs/sstr2_demo_version_comparison.md) -- V1 vs V2 구조/의존성/출력 비교
- [과학적 비교 분석](docs/sstr2_scientific_comparison.md)

### 도구 레퍼런스
- [BioNeMo / NVIDIA NIM 완전 가이드](docs/BIONEMO_REFERENCE.md) -- 13개 AI 모델 + 응용 워크플로우
- [BioNeMo 모듈 가이드](bionemo/README.md) -- API 클라이언트 코드 사용법
- [PyRosetta 완전 가이드](docs/PYROSETTA_REFERENCE.md) -- 14개 기능 + 펩타이드 설계
- [FoldMason 완전 가이드](docs/FOLDMASON_REFERENCE.md) -- 구조 정렬 + 수용체 분석
- [PyMOL 완전 가이드](docs/PYMOL_REFERENCE.md) -- 시각화 + 도킹 포즈 분석
- [환경 호환성 분석](docs/ENV_COMPATIBILITY.md)
- [PDB 시각화 도구 비교](docs/PDB_VISUALIZATION_TOOLS.md)

---

## 라이선스

- **PyRosetta**: 학술 라이선스 필요 ([RosettaCommons](https://www.rosettacommons.org/software/license-and-download))
- **FoldMason**: GPL-3.0 ([steineggerlab/foldmason](https://github.com/steineggerlab/foldmason))
- **PyMOL Open-Source**: BSD-like
- **NVIDIA NIM API**: [NVIDIA API TOS](https://www.nvidia.com/en-us/data-center/products/nvidia-ai-enterprise/eula/)
