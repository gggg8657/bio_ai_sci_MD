# TODO — AI-Scientist SSTR2 Pipeline

**Updated**: 2026-03-03
**Status**: REFACTORING_PLAN.md 22항목 중 19항목 완료

---

## Completed (2026-03-03)

| ID | 작업 | 비고 |
|----|------|------|
| C1-C5 | Critical 보안/안정성 수정 | path traversal, deepcopy, timeout, JSON 파싱, fcntl |
| H1 | 3D Viewer 아카이브 버튼 | Mol* 연동 정상화 |
| H2 | usePipelineStatus 레이스 컨디션 | AbortController 추가 |
| H3 | CandidateTable 훅 분리 | 708줄→250줄, 4개 커스텀 훅 추출 |
| H4 | FastAPI 마이그레이션 | 6 routers, create_app() factory, Pydantic |
| H5 | Validation facade 통합 | 3개 모듈 → 1개 facade |
| H6 | Pipeline 테스트 스위트 | 118 tests, 93% coverage |
| M1 | PipelineContext | prop drilling 완화 |
| M2 | 접근성 개선 | aria-expanded, keyboard nav, focus trap |
| M3 | mockData.ts 삭제 | 미사용 파일 정리 |
| M4 | 에러 응답 표준화 | FastAPI HTTPException 활용 |
| M5 | Status 스키마 검증 | Pydantic BaseModel 적용 |
| M6 | 매직 넘버 설정화 | FlowConfig에 7개 파라미터 추출 |
| L4 | 아카이브 PDB 포함 | _save_archive()에서 PDB 복사, pdb_path 필드 |

---

## Remaining TODO

### High Priority

- [ ] **M7: 듀얼 아키텍처 통합 설계 문서**
  - AG_src/pipeline (8-step full) vs pyrosetta_flow (2-step Rosetta)
  - 향후 3-ARM 파이프라인 통합 고려한 공통 인터페이스 설계
  - 공통 StatusEmitter, 공통 FlowConfig 기반 추상화 방향 문서화

### Medium Priority

- [ ] **L1: MetricCard React.memo**
  - PharmacologyPanel.tsx:160 — 불필요한 리렌더 방지

- [ ] **L2: 색상/폰트 일관성 정리**
  - text-[10px]/text-xs/text-[11px] → 공통 tailwind utility 통일
  - 대비율 WCAG AA 확인

- [ ] **L3: 실험 프로세스 관리 강화**
  - experiment router에 타임아웃, 리소스 제한, 헬스체크 추가
  - zombie 프로세스 방지

### Paper / Experiment

- [ ] **FlexPepDock 분산 프로토콜 확정**
  - 현재: best-of-3 (파이프라인), best-of-10 (논문 v1)
  - 분석 결과: single-trial stdev=17.24 REU, max range=122.96 REU
  - 결정 필요: best-of-N, trimmed mean, median 중 논문 표준 선택
  - LIT-01(native) 4paper=-36.71 vs v1=-43.78 (Δ=+7.06) — 추가 trial 고려

- [ ] **3-ARM 파이프라인 통합**
  - 상위 디렉토리 AG_src/pipeline 8-step full pipeline
  - 현재는 pyrosetta_flow만 대시보드 연동
  - 향후 3-ARM (Silo A: virtual screening, Silo B: mutation sim) 통합 UI

- [ ] **Wet-lab 실험 제안서 생성 (WS5)**
  - Top 후보 서열 기반 합성/바인딩 실험 프로토콜 자동 생성
  - 68Ga/177Lu/225Ac 표지 조건 포함

### Infrastructure

- [ ] **Frontend 테스트 추가**
  - 현재: 0% (backend/pipeline만 테스트 있음)
  - Vitest + React Testing Library 설정
  - CandidateTable, usePipelineStatus, RunSelector 우선

- [ ] **CI/CD 파이프라인**
  - GitHub Actions: lint + type-check + test
  - pre-commit hook으로 tsc --noEmit 강제

- [ ] **api_server_legacy.py 제거**
  - FastAPI 안정화 확인 후 레거시 서버 삭제
  - 현재 백업용으로 보존 중

---

## Architecture Notes

```
ai4sci-kaeri/
├── backend/
│   ├── main.py          ← FastAPI create_app() (H4)
│   ├── state.py         ← 공유 상태/경로
│   ├── routers/         ← 6개 라우터 모듈
│   ├── validation_facade.py  ← 통합 검증 (H5)
│   └── status_emitter.py     ← 파이프라인→대시보드 브릿지
├── frontend/src/
│   ├── hooks/           ← usePipelineStatus, useSelection, useAdmetBatch,
│   │                       useCandidateSort, useValidation
│   ├── contexts/        ← PipelineContext (M1)
│   └── components/      ← CandidateTable (250줄), 12개 컴포넌트
├── pyrosetta_flow/
│   ├── runner.py        ← 메인 파이프라인 실행
│   ├── schema.py        ← FlowConfig (Pydantic, M6)
│   └── tests/           ← 118 tests (H6)
└── runs/pyrosetta_flow/
    └── archives/        ← PDB 포함 아카이브 (L4)
```
