import { useState, useEffect, useCallback, useRef } from 'react'
import type {
  PipelineStep,
  RosettaSubstep,
  StepStatus,
  ExecutionMode,
  Agent,
  Candidate,
  QCGate,
  ConvergencePoint,
  TimelineEvent,
  VisualizationImage,
} from '../types'

export interface LiveApiStatus {
  esmfold: string
  molmim: string
}

export interface MoleculeData {
  id: string
  smiles: string
  qed: number
}

export interface BestCandidate {
  id: string
  sequence: string
  plddt: number
  dockScore: number | null
}

export interface PipelineStatus {
  executionMode: ExecutionMode
  runId: string
  startedAt: string
  updatedAt: string
  iteration: number
  totalIterations: number
  llmModel: string
  target: string
  reference: string
  steps: PipelineStep[]
  rosettaSubsteps: RosettaSubstep[]
  timeline: TimelineEvent[]
  agents: Agent[]
  candidates: Candidate[]
  historicalCandidates: Candidate[]
  qcGates: QCGate[]
  convergence: ConvergencePoint[]
  liveApis: LiveApiStatus
  bestCandidate: BestCandidate | null
  molecules: MoleculeData[]
  visualizationImages: VisualizationImage[]
  completed: boolean
  connected: boolean
  error: string | null
}

const INITIAL_STATE: PipelineStatus = {
  executionMode: 'full',
  runId: '',
  startedAt: '',
  updatedAt: '',
  iteration: 0,
  totalIterations: 10,
  llmModel: '',
  target: '',
  reference: '',
  steps: [],
  rosettaSubsteps: [],
  timeline: [],
  agents: [],
  candidates: [],
  historicalCandidates: [],
  qcGates: [],
  convergence: [],
  liveApis: { esmfold: 'pending', molmim: 'pending' },
  bestCandidate: null,
  molecules: [],
  visualizationImages: [],
  completed: false,
  connected: false,
  error: null,
}

function normalizeStepStatus(rawStatus: unknown): StepStatus {
  if (rawStatus === 'completed') return 'completed'
  if (rawStatus === 'failed') return 'failed'
  if (rawStatus === 'running' || rawStatus === 'active') return 'running'
  return 'pending'
}

function detectExecutionMode(runId: string, steps: PipelineStep[]): ExecutionMode {
  if (runId.startsWith('sst14_mutdock_')) {
    return 'pyrosettaOnly'
  }

  const hasStep06ActiveOrCompleted = steps.some(
    step =>
      step.id === 'step06' &&
      (step.status === 'running' || step.status === 'completed')
  )
  const onlyStep06Relevant = steps.every(
    step =>
      step.id === 'step06' ||
      step.status === 'pending'
  )

  if (hasStep06ActiveOrCompleted && onlyStep06Relevant) {
    return 'pyrosettaOnly'
  }

  return 'full'
}

function filterStepsForMode(steps: PipelineStep[], mode: ExecutionMode): PipelineStep[] {
  if (mode !== 'pyrosettaOnly') return steps
  const filtered = steps.filter(
    step => step.id === 'step06' || (step.id === 'step07' && step.status !== 'pending')
  )
  return filtered.length > 0 ? filtered : steps
}

export function usePipelineStatus(pollInterval = 2000): PipelineStatus {
  const [status, setStatus] = useState<PipelineStatus>(INITIAL_STATE)
  const intervalRef = useRef<ReturnType<typeof setInterval> | null>(null)

  const fetchStatus = useCallback(async () => {
    try {
      const res = await fetch('/api/status')
      if (!res.ok) {
        setStatus(prev => ({ ...prev, connected: false, error: `HTTP ${res.status}` }))
        return
      }
      const data = await res.json()
      const runId = (data.run_id as string) ?? ''
      const mappedSteps: PipelineStep[] = (data.steps ?? []).map((s: Record<string, unknown>) => ({
        id: (s.id as string) ?? '',
        label: (s.label as string) ?? '',
        shortLabel: (s.shortLabel as string) ?? '',
        status: normalizeStepStatus(s.status),
        duration: (s.duration as string | undefined) ?? undefined,
      }))
      const executionMode = detectExecutionMode(runId, mappedSteps)

      setStatus({
        executionMode,
        runId,
        startedAt: data.started_at ?? '',
        updatedAt: data.updated_at ?? '',
        iteration: data.iteration ?? 1,
        totalIterations: data.total_iterations ?? 10,
        llmModel: data.llm_model ?? '',
        target: data.target ?? '',
        reference: data.reference ?? '',
        steps: filterStepsForMode(mappedSteps, executionMode),
        rosettaSubsteps: (data.rosetta_substeps ?? []).map((s: Record<string, unknown>) => ({
          id: (s.id as string) ?? '',
          label: (s.label as string) ?? '',
          status: normalizeStepStatus(s.status),
          duration: (s.duration as string | undefined) ?? undefined,
        })),
        timeline: (data.timeline ?? []).map((t: Record<string, unknown>) => ({
          iteration: (t.iteration as number) ?? 0,
          stage: (t.stage as string) ?? '',
          status: normalizeStepStatus(t.status),
          message: (t.message as string) ?? '',
          ts: (t.ts as string) ?? '',
        })),
        agents: (data.agents ?? []).map((a: Record<string, unknown>) => ({
          id: a.id,
          name: a.name,
          type: a.type as 'LLM' | 'Code',
          status: a.status as 'idle' | 'active' | 'error',
          lastMessage: a.lastMessage ?? '',
          taskCount: (a.taskCount as number) ?? 0,
          report: a.report as Agent['report'],
        })),
        candidates: (data.candidates ?? []).map((c: Record<string, unknown>) => ({
          ...c,
          source: 'live' as const,
        })),
        historicalCandidates: (data.historical_candidates ?? []).map((c: Record<string, unknown>) => ({
          ...c,
          source: 'historical' as const,
        })),
        qcGates: (data.qc_gates ?? []).map((g: Record<string, unknown>) => ({
          name: g.name,
          criterion: g.criterion,
          passed: g.passed,
          failed: g.failed,
          total: g.total,
        })),
        convergence: data.convergence ?? [],
        liveApis: data.live_apis ?? { esmfold: 'pending', molmim: 'pending' },
        bestCandidate: data.best_candidate ?? null,
        molecules: data.molecules ?? [],
        visualizationImages: (data.visualization_images ?? []).map((img: Record<string, unknown>) => ({
          label: img.label as string,
          url: img.url as string,
          type: img.type as 'overview' | 'closeup' | 'interface' | 'electrostatics',
        })),
        completed: data.completed ?? false,
        connected: true,
        error: null,
      })
    } catch {
      setStatus(prev => ({ ...prev, connected: false, error: 'Connection failed' }))
    }
  }, [])

  useEffect(() => {
    fetchStatus()
    intervalRef.current = setInterval(fetchStatus, pollInterval)
    return () => {
      if (intervalRef.current) clearInterval(intervalRef.current)
    }
  }, [fetchStatus, pollInterval])

  return status
}
