# Silo B - Human-in-the-Loop SST-14 Mutant Generation

## 개요
Silo B는 SST-14 (`AGCKNFFWKTFTSC`)을 기준으로 SSTR2 결합성을 개선한 돌연변이 후보를 생성하고, Human-in-the-Loop(HIL) 기반으로 점진적으로 정제하는 시스템이다.
핵심 설계는 `Approach B(15초/후보 Mutate→Dock)`로 대량 탐색한 뒤, 성능이 유망한 후보만 `Approach A(142초/후보 정밀)`로 최종 정교화한다.

## 디렉토리 구조
- `pipelines/silo_b/docs/`
  - `ARCHITECTURE.md`: 6-layer 아키텍처, 3-Phase 파이프라인, HIL Gate, 문제 대응 지도, 기술 스택
  - `METHODOLOGY.md`: 10단계 실행 흐름, 전략 의사결정 트리, 점수식, 재현성 규약
- `pipelines/silo_b/configs/`
  - `sst14_mutation_default.yaml`: 기본 실행 설정(즉시 사용 가능)
  - `schema.md`: YAML 스키마 정의, validation 규칙, 예제
- `pipelines/silo_b/src/`
  - `__init__.py`: 패키지 진입점
- `pipelines/silo_b/tests/`
  - `__init__.py`: 테스트 패키지 진입점

## Quick Start
1. 설정 파일 검토
   - `pipelines/silo_b/configs/sst14_mutation_default.yaml`
2. 스키마 확인
   - `pipelines/silo_b/configs/schema.md`
3. 아키텍처/메서드 사전 읽기
   - `pipelines/silo_b/docs/ARCHITECTURE.md`
   - `pipelines/silo_b/docs/METHODOLOGY.md`
4. 구현 단계에서의 실행 기본 순서
   - config 로드 → 제약 컴파일 → 후보 생성 → pre-dock 필터 → 도킹 → HIL Gate 통과 후보 정제

## 참조 문서
- [Architecture](docs/ARCHITECTURE.md)
- [Methodology](docs/METHODOLOGY.md)
- [Config Schema](configs/schema.md)
