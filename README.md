# bio_ai_sci_MD

구조 바이오 AI와 분자동역학(MD) 워크플로를 위한 도구·conda 환경 설정 저장소. 단일 `environment.yml`을 공유 프로필로 삼아 Windows와 WSL에서 동일한 환경을 재현한다.

## Quickstart

```bash
# 기본 환경 (bio)
conda env create -f environment.yml
conda activate bio
python -V

# 바이오 도구 환경 (bio-tools: PyRosetta + Biopython + AutoDock-GPU)
conda env create -f environment-bio-tools.yml
conda activate bio-tools
python scripts/verify_bio_tools_env.py
```

WSL 최초 설정은 `scripts/install_miniconda_wsl.sh` 참고. 자세한 내용은 `CONDA_SETUP.md`, `ENVIRONMENT.md`.

## Docs

- [`ENVIRONMENT.md`](ENVIRONMENT.md) — 환경 프로필(`bio`, `bio-tools`) 정의
- [`CONDA_SETUP.md`](CONDA_SETUP.md) — Windows/WSL conda 설정
- [`docs/PDB_VISUALIZATION_TOOLS.md`](docs/PDB_VISUALIZATION_TOOLS.md) · [`docs/PYMOL_REFERENCE.md`](docs/PYMOL_REFERENCE.md) — 구조 시각화
- [`docs/FOLDMASON_REFERENCE.md`](docs/FOLDMASON_REFERENCE.md) · [`docs/FOLDMASON_CHECK.md`](docs/FOLDMASON_CHECK.md) — FoldMason
- [`docs/ENV_COMPATIBILITY.md`](docs/ENV_COMPATIBILITY.md) — 도구 호환성

## Scripts

- `install_miniconda_wsl.sh` — WSL Miniconda 설치
- `setup_ubuntu2204.sh` — Ubuntu 22.04 셋업
- `build_autodock_gpu.sh` — AutoDock-GPU 빌드
- `verify_bio_tools_env.py` — bio-tools 환경 검증
- `cif_to_pdb.py` — CIF → PDB 변환
- `run_pymol_pdb.sh` — PyMOL PDB 렌더
- `compile_mermaid.sh` — mermaid 다이어그램 렌더
