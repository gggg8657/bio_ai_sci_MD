import { cn } from '../lib/utils'
import type { ExecutionMode, PipelineStep, RosettaSubstep, StepStatus } from '../types'
import { CheckCircle2, XCircle, Loader2, Circle } from 'lucide-react'

function StatusIcon({ status }: { status: StepStatus }) {
  if (status === 'completed') {
    return <CheckCircle2 className="w-5 h-5 text-green-400" aria-label="completed" />
  }
  if (status === 'running') {
    return <Loader2 className="w-5 h-5 text-blue-400 animate-spin" aria-label="running" />
  }
  if (status === 'failed') {
    return <XCircle className="w-5 h-5 text-red-400" aria-label="failed" />
  }
  return <Circle className="w-5 h-5 text-slate-600" aria-label="pending" />
}

function stepColor(status: StepStatus): string {
  switch (status) {
    case 'completed': return 'border-green-500 bg-green-500/10 text-green-300'
    case 'running':   return 'border-blue-500 bg-blue-500/10 text-blue-300'
    case 'failed':    return 'border-red-500 bg-red-500/10 text-red-300'
    default:          return 'border-slate-700 bg-slate-800/40 text-slate-500'
  }
}

function connectorColor(step: PipelineStep, next: PipelineStep | undefined): string {
  if (!next) return ''
  if (step.status === 'completed' && (next.status === 'completed' || next.status === 'running')) {
    return 'bg-green-500/60'
  }
  return 'bg-slate-700'
}

interface StepCardProps {
  step: PipelineStep
  isLast: boolean
  nextStep: PipelineStep | undefined
}

function StepCard({ step, isLast, nextStep }: StepCardProps) {
  return (
    <div className="flex items-center flex-1 min-w-0">
      <div className="flex flex-col items-center gap-1 min-w-0">
        <div
          className={cn(
            'flex flex-col items-center gap-1 px-3 py-2 rounded-lg border transition-all duration-300',
            stepColor(step.status)
          )}
          role="listitem"
          aria-label={`${step.label}: ${step.status}`}
        >
          <StatusIcon status={step.status} />
          <span className="text-xs font-mono font-semibold whitespace-nowrap">{step.shortLabel}</span>
          <span className="text-[10px] text-center leading-tight whitespace-nowrap opacity-80">{step.label}</span>
          {step.duration && (
            <span className="text-[10px] opacity-60">{step.duration}</span>
          )}
          {step.status === 'running' && (
            <span className="text-[10px] animate-pulse-glow text-blue-300">In Progress</span>
          )}
        </div>
      </div>

      {!isLast && (
        <div className="flex-1 flex items-center px-1 mt-0">
          <div
            className={cn(
              'h-px w-full transition-all duration-500',
              connectorColor(step, nextStep)
            )}
            aria-hidden="true"
          />
        </div>
      )}
    </div>
  )
}

interface PipelineStatusProps {
  steps: PipelineStep[]
  rosettaSubsteps?: RosettaSubstep[]
  iteration: number
  totalIterations: number
  completed?: boolean
  executionMode?: ExecutionMode
}

export function PipelineStatus({
  steps,
  rosettaSubsteps = [],
  iteration,
  totalIterations,
  completed,
  executionMode = 'full',
}: PipelineStatusProps) {
  const completedCount = steps.filter(s => s.status === 'completed').length
  const progress = steps.length > 0 ? Math.round((completedCount / steps.length) * 100) : 0

  return (
    <section className="card animate-slide-in" aria-label="Pipeline Status">
      <div className="flex items-center justify-between mb-4">
        <div>
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Pipeline Status
          </h2>
          <p className="text-lg font-bold text-slate-100 mt-0.5">
            Iteration{' '}
            <span className="text-blue-400">{iteration}</span>
            <span className="text-slate-500"> / {totalIterations}</span>
            {completed && (
              <span className="ml-2 text-sm text-green-400 font-medium">Complete</span>
            )}
          </p>
          {executionMode === 'pyrosettaOnly' && (
            <p className="text-[11px] text-cyan-300 mt-1">
              mutate→dock→QC→Critic→Reporter 루프만 표시 (비활성 단계 숨김)
            </p>
          )}
        </div>
        <div className="text-right">
          <div className="text-2xl font-bold text-slate-100">{progress}%</div>
          <div className="text-xs text-slate-500">
            {completedCount}/{steps.length} visible steps done
          </div>
        </div>
      </div>

      {/* Progress bar */}
      <div className="h-1 bg-slate-800 rounded-full mb-5 overflow-hidden">
        <div
          className={cn(
            'h-full rounded-full transition-all duration-700',
            completed
              ? 'bg-gradient-to-r from-green-500 to-emerald-400'
              : 'bg-gradient-to-r from-blue-500 to-green-500'
          )}
          style={{ width: `${progress}%` }}
          role="progressbar"
          aria-valuenow={progress}
          aria-valuemin={0}
          aria-valuemax={100}
        />
      </div>

      {/* Steps */}
      <div
        className="flex items-start overflow-x-auto pb-2"
        role="list"
        aria-label="Pipeline steps"
      >
        {steps.map((step, idx) => (
          <StepCard
            key={step.id}
            step={step}
            isLast={idx === steps.length - 1}
            nextStep={steps[idx + 1]}
          />
        ))}
      </div>

      {/* Legend */}
      <div className="flex gap-4 mt-3 flex-wrap">
        {(
          [
            { status: 'completed', label: 'Completed', color: 'bg-green-500' },
            { status: 'running',   label: 'Running',   color: 'bg-blue-500' },
            { status: 'pending',   label: 'Pending',   color: 'bg-slate-600' },
            { status: 'failed',    label: 'Failed',    color: 'bg-red-500' },
          ] as const
        ).map(({ label, color }) => (
          <div key={label} className="flex items-center gap-1.5">
            <div className={cn('w-2 h-2 rounded-full', color)} aria-hidden="true" />
            <span className="text-xs text-slate-500">{label}</span>
          </div>
        ))}
      </div>

      {executionMode === 'pyrosettaOnly' && rosettaSubsteps.length > 0 && (
        <div className="mt-4 border-t border-slate-800 pt-3">
          <div className="text-[11px] text-slate-400 mb-2 uppercase tracking-wider">Rosetta Internal Steps</div>
          <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-5 gap-2">
            {rosettaSubsteps.map(substep => (
              <div
                key={substep.id}
                className={cn(
                  'rounded-lg border px-2.5 py-2 text-xs',
                  stepColor(substep.status),
                )}
              >
                <div className="flex items-center justify-between gap-2">
                  <span className="font-semibold">{substep.label}</span>
                  <span className="uppercase text-[10px] opacity-80">{substep.status}</span>
                </div>
                {substep.duration && (
                  <div className="text-[10px] opacity-70 mt-1">{substep.duration}</div>
                )}
              </div>
            ))}
          </div>
        </div>
      )}
    </section>
  )
}
