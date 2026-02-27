// Pipeline Step Types
export type StepStatus = 'pending' | 'running' | 'completed' | 'failed'

export interface PipelineStep {
  id: string
  label: string
  shortLabel: string
  status: StepStatus
  duration?: string
}

export interface RosettaSubstep {
  id: string
  label: string
  status: StepStatus
  duration?: string
}

export interface TimelineEvent {
  iteration: number
  stage: string
  status: StepStatus
  message: string
  ts: string
}

// Agent Types
export type AgentType = 'LLM' | 'Code'
export type AgentStatus = 'idle' | 'active' | 'error'

export interface AgentReport {
  type: 'plan' | 'critic' | 'reporter'
  iteration: number
  hypothesis?: string
  strategy?: string
  run_id?: string
  proposed_changes?: Array<{
    parameter: string
    old: string
    new: string
    rationale: string
  }>
  summary?: string
}

export interface Agent {
  id: string
  name: string
  type: AgentType
  status: AgentStatus
  lastMessage: string
  taskCount: number
  report?: AgentReport
  lastActiveTs?: string
  isRuntimeActive?: boolean
}

// Candidate Types
export type PassFail = 'PASS' | 'FAIL' | 'REF'

export interface Candidate {
  rank: number
  id: string
  sequence: string
  ddG: number
  totalScore: number
  clashScore: number
  finalScore: number
  result: PassFail
  failReason?: string
  runId?: string
  source?: 'live' | 'historical'
}

// QC Gate Types
export interface QCGate {
  name: string
  criterion: string
  passed: number
  failed: number
  total: number
}

// Convergence Data Types
export interface ConvergencePoint {
  iteration: number
  bestDdG: number
  topCandidates: number
  converged: boolean
}

// Risk Matrix Types
export type RiskPriority = 'P0' | 'P1' | 'P2' | 'P3'
export type RiskProbability = 'Low' | 'Medium' | 'High'
export type RiskImpact = 'Minor' | 'Severe' | 'Critical'

export interface RiskItem {
  id: string
  label: string
  probability: RiskProbability
  impact: RiskImpact
  priority: RiskPriority
  description: string
}

// Visualization Image Types
export interface VisualizationImage {
  label: string
  url: string
  type: 'overview' | 'closeup' | 'interface' | 'electrostatics'
}

export type ExecutionMode = 'full' | 'pyrosettaOnly'

// Validation Types
export interface ValidationCheck {
  rule: string
  value: number
  passed: boolean
}

export type ValidationStatus = 'pass' | 'fail' | 'not_found' | 'pending'

export interface ValidationResult {
  id: string
  validation: ValidationStatus
  checks: ValidationCheck[]
}
