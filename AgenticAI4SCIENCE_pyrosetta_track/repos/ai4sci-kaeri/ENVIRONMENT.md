# ENVIRONMENT.md

- ENV_NAME: `bio-tools`
- PYTHON: `3.12` (tested in current workspace; `3.10+` supported)
- CUDA: `cpu` (default) or GPU-enabled PyTorch/PyRosetta environment

## CREATE

`environment.yml` is not present in this repo yet, so use manual creation:

- `conda create -n bio-tools python=3.12 -y`
- `conda activate bio-tools`
- Optional package bootstrap:
  - `pip install -r requirements.txt` (if/when requirements file is provided)

## ACTIVATE

- `conda activate bio-tools`

## VERIFY

- `python -V`
- `python -c "import torch; print(torch.__version__, torch.cuda.is_available())"`

## RUN

- `python scripts/run_pyrosetta_flow.py --input data/fold_test1_model_0.pdb --max-iterations 5 --planner-mode pyrosetta-only`
- `python run_pipeline_live.py --enable-pyrosetta-flow --pyrosetta-input data/fold_test1_model_0.pdb`

## TEST/SMOKE

- `python -m compileall pyrosetta_flow AG_src scripts`
- `python scripts/run_pyrosetta_flow.py --input data/fold_test1_model_0.pdb --max-iterations 5 --planner-mode pyrosetta-only --output-json runs/pyrosetta_flow/ui_smoke_artifacts_qwen3_iter5.json`

## NOTES

- PyRosetta and GPU stack can vary by machine; verify import/runtime before long runs.
- Results are saved under `runs/pyrosetta_flow/sst14_agentic_mutdock/iter_XX/`.
- Status API fields to check: `timeline`, `rosetta_substeps`, `historical_candidates`.
