# Refactoring Plan — AI-Scientist SSTR2 Pipeline Dashboard

**Date**: 2026-03-03
**Review Team**: viewer-analyst, frontend-reviewer, backend-reviewer, pipeline-reviewer
**Scope**: Frontend (React/Vite), Backend (Python API), PyRosetta Pipeline

---

## Overview

4-agent 병렬 코드 리뷰를 통해 도출된 리팩토링 계획.
총 22개 이슈, 4단계 우선순위 (Critical → Low).

---

## Critical — 즉시 수정

| ID | 영역 | 이슈 | 파일 | 설명 |
|----|------|------|------|------|
| C1 | Backend | Path traversal 취약점 | api_server.py:454-469, 689-709 | `.startswith()` → `pathlib.relative_to()` 교체, symlink 차단 |
| C2 | Backend | 캐시 뮤테이션 위험 | api_server.py:50-75 | `_read_status()` 반환 시 `copy.deepcopy()` 적용 |
| C3 | Pipeline | subprocess timeout 없음 | runner.py (FlexPepDock 호출) | `subprocess.run(timeout=300)` 추가, 무한 행 방지 |
| C4 | Pipeline | JSON stdout 파싱 미보호 | runner.py (flexpep_dock.py 결과) | `json.loads()` try/except + fallback |
| C5 | Pipeline | StatusEmitter 파일 잠금 없음 | status_emitter.py:flush() | `fcntl.flock()` 적용, 병렬 쓰기 충돌 방지 |

## High — Sprint 1 (1-2일)

| ID | 영역 | 이슈 | 파일 | 설명 |
|----|------|------|------|------|
| H1 | 3D Viewer | 아카이브 모드 3D 버튼 | CandidateTable.tsx:649 | PDB 없는 아카이브에서 버튼 비활성화 |
| H2 | Frontend | 폴링 레이스 컨디션 | usePipelineStatus.ts:259-295 | AbortController 추가, useReducer 전환 |
| H3 | Frontend | CandidateTable 분리 | CandidateTable.tsx (708줄) | useCandidateSort, useAdmetBatch 훅 추출 |
| H4 | Backend | 단일파일 라우팅 | api_server.py (735줄, if/elif 25개) | FastAPI 마이그레이션, 자동 OpenAPI 문서 |
| H5 | Backend | Validation 엔드포인트 중복 | api_server.py, validation.py, unified_validation.py | 3개 → 1개 통합 facade |
| H6 | Pipeline | 테스트 커버리지 0% | pyrosetta_flow/ | pytest 스위트 작성 (목표: 60%) |

## Medium — Sprint 2 (2-3일)

| ID | 영역 | 이슈 | 파일 | 설명 |
|----|------|------|------|------|
| M1 | Frontend | Prop drilling | App.tsx → 7 depth | PipelineContext, CandidateContext 도입 |
| M2 | Frontend | 접근성 보완 | CandidateTable, AgentMonitor, VisualizationPanel | 키보드 nav, aria-expanded, Escape 핸들러 |
| M3 | Frontend | 미사용 파일 삭제 | src/mockData.ts (6,346B) | data/mockData.ts만 활성 — 중복 삭제 |
| M4 | Backend | 에러 응답 불일관 | api_server.py 전체 | JSON 에러 응답 표준화 |
| M5 | Backend | Status 스키마 검증 | POST /api/status | jsonschema 적용 |
| M6 | Pipeline | 매직 넘버 하드코딩 | runner.py, adapter.py, schema.py | ConfigClass/YAML로 추출 |
| M7 | Pipeline | 듀얼 아키텍처 중복 | AG_src/pipeline (8-step) vs pyrosetta_flow (2-step) | 통합 설계 문서 작성 |

## Low — Sprint 3 (1일)

| ID | 영역 | 이슈 | 파일 | 설명 |
|----|------|------|------|------|
| L1 | Frontend | MetricCard 메모이제이션 | PharmacologyPanel.tsx:160 | React.memo 적용 |
| L2 | Frontend | 색상/폰트 일관성 | 전체 컴포넌트 | text-[10px]/text-xs/text-[11px] 통일, 대비 보강 |
| L3 | Backend | 실험 프로세스 관리 | api_server.py:349-410 | 타임아웃, 리소스 제한, 헬스체크 메트릭 |
| L4 | Pipeline | 아카이브 PDB 포함 | archive 생성 로직 | 향후 아카이브에 PDB 바이너리 포함 |

---

## 개발 전략

### 도구 활용
- **Claude Code**: 아키텍처 설계, 복잡한 리팩토링, 코드 리뷰
- **Codex CLI**: 반복적 수정 (파일 일괄 변환, 테스트 생성, lint 수정)
- **tmux 팀원 모드**: 병렬 작업 (frontend/backend/pipeline 동시 진행)

### 코드 품질 메트릭 (현재 → 목표)

| 메트릭 | 현재 | 목표 |
|--------|------|------|
| Backend 파일 수 | 1 (735줄) | 6+ (모듈별 100-150줄) |
| Frontend 최대 컴포넌트 | 708줄 | 300줄 이하 |
| pyrosetta_flow 테스트 커버리지 | 0% | 60% |
| 보안 취약점 | 2 (path traversal) | 0 |
| TypeScript strict violations | ~10 | 0 |

### 브랜치 전략
```
main
 └── refactor/critical-security    (C1-C5)
 └── refactor/frontend-arch        (H1-H3, M1-M3, L1-L2)
 └── refactor/backend-fastapi      (H4-H5, M4-M5, L3)
 └── refactor/pipeline-quality     (H6, M6-M7, L4)
```

---

## 참고: 리뷰 발견사항 상세

### 3D Viewer (Mol*)
- Mol* v5.6.1 정상 설치, MoleculeViewer 코드 정상
- **근본 원인**: 아카이브에 PDB 파일 미포함 → 404
- 현재 실행(live)에서는 정상 작동 확인

### Frontend (13 컴포넌트, 4,176줄)
- CandidateTable 708줄 (8 useState, 복잡한 메모이제이션)
- usePipelineStatus 19필드 대형 상태 객체
- 접근성 기본 수준 (aria 51개) 이나 키보드 nav 부족
- 미사용 mockData.ts 존재

### Backend (api_server.py 735줄)
- 34+ 엔드포인트, if/elif 체인 라우팅
- path traversal 취약점 2건 (structures, images)
- 3개 validation 모듈 중복
- 캐시 thread-safety 미흡

### Pipeline (runner.py 844줄 중심)
- AG_src/pipeline (8-step)과 pyrosetta_flow (2-step) 이중 구조
- subprocess timeout 없음, JSON 파싱 미보호
- StatusEmitter 파일 잠금 없음
- pyrosetta_flow 테스트 0%
