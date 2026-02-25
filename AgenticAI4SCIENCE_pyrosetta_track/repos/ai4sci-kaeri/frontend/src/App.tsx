import { useEffect, useState } from 'react'
import { FlaskConical, Wifi, WifiOff, Cpu } from 'lucide-react'
import { PipelineStatus } from './components/PipelineStatus'
import { AgentMonitor } from './components/AgentMonitor'
import { CandidateTable } from './components/CandidateTable'
import { QCGateChart } from './components/QCGateChart'
import { ConvergenceGraph } from './components/ConvergenceGraph'
import { RiskMatrix } from './components/RiskMatrix'
import { VisualizationPanel } from './components/VisualizationPanel'
import type { TimelineEvent, VisualizationImage } from './types'
import { usePipelineStatus } from './hooks/usePipelineStatus'
import {
  PIPELINE_STEPS,
  AGENTS,
  CANDIDATES,
  QC_GATES,
  CONVERGENCE_DATA,
  CURRENT_ITERATION,
  TOTAL_ITERATIONS,
} from './data/mockData'
import './index.css'

interface RunControlStatus {
  running: boolean
  pid: number | null
  returncode?: number | null
  log?: string
}

function App() {
  const live = usePipelineStatus(2000)
  const [pipelineMode, setPipelineMode] = useState<'pyrosetta' | 'nim'>('pyrosetta')
  const [maxIterationsInput, setMaxIterationsInput] = useState(5)
  const [modelInput, setModelInput] = useState('gemma3:1b')
  const [providerInput, setProviderInput] = useState<'none' | 'ollama' | 'vllm'>('ollama')
  const [nCandidates, setNCandidates] = useState(8)
  const [seedBase, setSeedBase] = useState(1000)
  const [objectiveMode, setObjectiveMode] = useState<'auto' | 'ddg_only' | 'ddg_plus_constraints'>('auto')
  const [runStatus, setRunStatus] = useState<RunControlStatus>({ running: false, pid: null })
  const [runBusy, setRunBusy] = useState(false)
  const [runMessage, setRunMessage] = useState('')

  const isLive = live.connected && live.steps.length > 0
  const currentRunFailed =
    isLive &&
    (live.steps.some(step => step.status === 'failed') ||
      live.timeline.some(event => event.status === 'failed'))
  const showHistoricalFallback =
    isLive && currentRunFailed && live.candidates.length === 0 && live.historicalCandidates.length > 0

  const steps = isLive ? live.steps : PIPELINE_STEPS
  const agents = isLive ? live.agents : AGENTS
  const candidates = isLive
    ? showHistoricalFallback
      ? live.historicalCandidates
      : live.candidates
    : CANDIDATES
  const qcGates = isLive ? live.qcGates : QC_GATES
  const convergence = isLive ? live.convergence : CONVERGENCE_DATA
  const iteration = isLive ? live.iteration : CURRENT_ITERATION
  const totalIterations = isLive ? live.totalIterations : TOTAL_ITERATIONS
  const executionMode = isLive ? live.executionMode : 'full'
  const rosettaSubsteps = isLive ? live.rosettaSubsteps : []
  const timeline = isLive ? live.timeline : []

  const visualizationImages: VisualizationImage[] =
    isLive && live.visualizationImages ? live.visualizationImages : []

  const timeSince = isLive && live.updatedAt ? formatTimeSince(live.updatedAt) : '--'

  useEffect(() => {
    let mounted = true
    const fetchRunStatus = async () => {
      try {
        const res = await fetch('/api/run/status')
        if (!res.ok) return
        const data = await res.json()
        if (mounted) setRunStatus(data)
      } catch {
        // ignore control-plane errors
      }
    }

    fetchRunStatus()
    const id = setInterval(fetchRunStatus, 2000)
    return () => {
      mounted = false
      clearInterval(id)
    }
  }, [])

  const startRun = async () => {
    setRunBusy(true)
    setRunMessage('')
    try {
      const payload: Record<string, unknown> = {
        pipeline_mode: pipelineMode,
        max_iterations: maxIterationsInput,
        llm_provider: providerInput,
        llm_model: modelInput,
      }
      if (pipelineMode === 'pyrosetta') {
        payload.n_candidates = nCandidates
        payload.seed_base = seedBase
        payload.objective_mode = objectiveMode
      }
      const res = await fetch('/api/run/start', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload),
      })
      const data = await res.json()
      if (!res.ok || data.ok === false) {
        setRunMessage(data.error ? `Start failed: ${data.error}` : `Start failed (HTTP ${res.status})`)
      } else {
        setRunStatus(prev => ({ ...prev, running: true, pid: data.pid ?? null, log: data.log }))
        setRunMessage(`Started PID ${data.pid}`)
      }
    } catch {
      setRunMessage('Start failed: request error')
    } finally {
      setRunBusy(false)
    }
  }

  const stopRun = async () => {
    setRunBusy(true)
    setRunMessage('')
    try {
      const res = await fetch('/api/run/stop', { method: 'POST' })
      const data = await res.json()
      if (!res.ok || data.ok === false) {
        setRunMessage(data.error ? `Stop failed: ${data.error}` : `Stop failed (HTTP ${res.status})`)
      } else {
        setRunStatus(prev => ({ ...prev, running: false }))
        setRunMessage('Run stopped')
      }
    } catch {
      setRunMessage('Stop failed: request error')
    } finally {
      setRunBusy(false)
    }
  }

  return (
    <div className="min-h-screen bg-slate-950 text-slate-100">
      <header className="sticky top-0 z-40 border-b border-slate-800 bg-slate-950/90 backdrop-blur-md">
        <div className="max-w-[1800px] mx-auto px-5 py-3 flex items-center justify-between gap-4">
          <div className="flex items-center gap-3">
            <div className="w-9 h-9 rounded-xl bg-gradient-to-br from-blue-500 via-cyan-400 to-teal-400 flex items-center justify-center shadow-lg shadow-blue-500/20 flex-shrink-0">
              <FlaskConical className="w-5 h-5 text-white" aria-hidden="true" />
            </div>
            <div>
              <h1 className="text-sm font-bold text-slate-100 leading-tight tracking-tight">
                AI-Scientist: SSTR2 Peptide Binder Design Pipeline
              </h1>
              <p className="text-[11px] text-slate-500 leading-tight">
                Agentic Multi-Step Optimization · AG_src Monitor
              </p>
            </div>
          </div>

          <div className="flex items-center gap-5 text-xs flex-shrink-0">
            {isLive && live.llmModel && (
              <div className="hidden md:flex items-center gap-1.5 bg-slate-900 border border-slate-800 rounded-lg px-2.5 py-1.5">
                <Cpu className="w-3 h-3 text-purple-400" />
                <span className="text-[10px] text-purple-300 font-medium">
                  {live.llmModel.split('(')[0].trim()}
                </span>
              </div>
            )}

            {isLive && executionMode === 'pyrosettaOnly' && (
              <div className="hidden md:flex items-center gap-1.5 bg-amber-500/10 border border-amber-500/30 rounded-lg px-2.5 py-1.5">
                <span className="text-[10px] text-amber-300 font-semibold">PyRosetta-only</span>
              </div>
            )}

            {isLive && (
              <div className="hidden sm:flex gap-1.5">
                <ApiBadge name="ESMFold" status={live.liveApis.esmfold} />
                <ApiBadge name="MolMIM" status={live.liveApis.molmim} />
              </div>
            )}

            <div className="hidden sm:flex flex-col items-end">
              <span className="text-slate-500 text-[10px]">Last sync</span>
              <span className="text-slate-300 font-medium">{timeSince}</span>
            </div>
            <div className="hidden sm:flex flex-col items-end">
              <span className="text-slate-500 text-[10px]">Target</span>
              <span className="text-slate-300 font-mono font-medium">ddG &le; -8.5</span>
            </div>

            <div
              className={`flex items-center gap-2 border rounded-full px-3 py-1.5 ${
                isLive
                  ? 'bg-slate-900 border-green-500/30'
                  : live.connected
                    ? 'bg-slate-900 border-yellow-500/30'
                    : 'bg-slate-900 border-slate-700'
              }`}
            >
              {isLive ? (
                <>
                  <span className="relative flex h-2 w-2">
                    <span className="animate-ping absolute inline-flex h-full w-full rounded-full bg-green-400 opacity-75" />
                    <span className="relative inline-flex rounded-full h-2 w-2 bg-green-400" />
                  </span>
                  <Wifi className="w-3 h-3 text-green-400" />
                  <span className="text-green-400 font-semibold text-[11px]">Live</span>
                </>
              ) : (
                <>
                  <WifiOff className="w-3 h-3 text-slate-500" />
                  <span className="text-slate-500 font-semibold text-[11px]">Mock</span>
                </>
              )}
            </div>
          </div>
        </div>
      </header>

      <main className="max-w-[1800px] mx-auto px-5 py-5 space-y-4">
        <RunControlPanel
          running={runStatus.running}
          pid={runStatus.pid}
          busy={runBusy}
          pipelineMode={pipelineMode}
          maxIterations={maxIterationsInput}
          model={modelInput}
          provider={providerInput}
          nCandidates={nCandidates}
          seedBase={seedBase}
          objectiveMode={objectiveMode}
          message={runMessage}
          onPipelineModeChange={setPipelineMode}
          onMaxIterationsChange={setMaxIterationsInput}
          onModelChange={setModelInput}
          onProviderChange={setProviderInput}
          onNCandidatesChange={setNCandidates}
          onSeedBaseChange={setSeedBase}
          onObjectiveModeChange={setObjectiveMode}
          onStart={startRun}
          onStop={stopRun}
        />

        <section className="card border border-slate-800/80">
          <p className="text-xs text-slate-300">
            Iteration loop:{' '}
            <span className="font-mono text-blue-300">mutate -&gt; dock -&gt; QC -&gt; Critic -&gt; Reporter</span>
          </p>
          <p className="text-[11px] text-slate-500 mt-1">
            Each iteration records reporter output and critic hypotheses before advancing to the next cycle.
          </p>
        </section>

        <PipelineStatus
          steps={steps}
          rosettaSubsteps={rosettaSubsteps}
          iteration={iteration}
          totalIterations={totalIterations}
          completed={isLive ? live.completed : false}
          executionMode={isLive ? live.executionMode : 'full'}
        />

        {showHistoricalFallback && (
          <section className="card border border-amber-500/40 bg-amber-500/10">
            <p className="text-xs text-amber-200">Current run failed; showing historical ranking.</p>
          </section>
        )}

        {executionMode === 'pyrosettaOnly' && timeline.length > 0 && (
          <section className="card">
            <div className="flex items-center justify-between mb-3">
              <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">Loop Timeline</h2>
              <span className="text-[11px] text-slate-500">{timeline.length} events</span>
            </div>
            <LoopTimeline events={timeline} />
          </section>
        )}

        {visualizationImages.length > 0 && (
          <VisualizationPanel images={visualizationImages} iteration={iteration} />
        )}

        <div className="grid grid-cols-1 lg:grid-cols-[300px_1fr] gap-4 items-start">
          <AgentMonitor agents={agents} />
          <CandidateTable candidates={candidates} />
        </div>

        <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
          <QCGateChart gates={qcGates} />
          <ConvergenceGraph data={convergence} />
        </div>

        <RiskMatrix />
      </main>

      <footer className="border-t border-slate-800/60 mt-6">
        <div className="max-w-[1800px] mx-auto px-5 py-3 flex items-center justify-between text-[11px] text-slate-600">
          <span>AI4SCI KAERI · Agentic Pipeline Monitor v0.2</span>
          <span className="flex items-center gap-2">
            {isLive && live.runId && <span className="text-slate-500">Run: {live.runId}</span>}
            <span>SSTR2 Peptide Binder Design · 2026</span>
          </span>
        </div>
      </footer>
    </div>
  )
}

function RunControlPanel({
  running,
  pid,
  busy,
  pipelineMode,
  maxIterations,
  model,
  provider,
  nCandidates,
  seedBase,
  objectiveMode,
  message,
  onPipelineModeChange,
  onMaxIterationsChange,
  onModelChange,
  onProviderChange,
  onNCandidatesChange,
  onSeedBaseChange,
  onObjectiveModeChange,
  onStart,
  onStop,
}: {
  running: boolean
  pid: number | null
  busy: boolean
  pipelineMode: 'pyrosetta' | 'nim'
  maxIterations: number
  model: string
  provider: 'none' | 'ollama' | 'vllm'
  nCandidates: number
  seedBase: number
  objectiveMode: 'auto' | 'ddg_only' | 'ddg_plus_constraints'
  message: string
  onPipelineModeChange: (value: 'pyrosetta' | 'nim') => void
  onMaxIterationsChange: (value: number) => void
  onModelChange: (value: string) => void
  onProviderChange: (value: 'none' | 'ollama' | 'vllm') => void
  onNCandidatesChange: (value: number) => void
  onSeedBaseChange: (value: number) => void
  onObjectiveModeChange: (value: 'auto' | 'ddg_only' | 'ddg_plus_constraints') => void
  onStart: () => void
  onStop: () => void
}) {
  return (
    <section className="card border border-cyan-600/30 bg-cyan-500/5">
      <div className="flex flex-wrap items-end gap-3">
        <div className="flex flex-col gap-1">
          <label className="text-[11px] text-slate-400 uppercase tracking-wider">Pipeline Mode</label>
          <select
            value={pipelineMode}
            onChange={e => onPipelineModeChange(e.target.value as 'pyrosetta' | 'nim')}
            className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm"
          >
            <option value="pyrosetta">PyRosetta Flow</option>
            <option value="nim">NIM API Pipeline</option>
          </select>
        </div>

        <div className="flex flex-col gap-1">
          <label className="text-[11px] text-slate-400 uppercase tracking-wider">Iterations (N)</label>
          <input
            type="number"
            min={1}
            value={maxIterations}
            onChange={e => onMaxIterationsChange(Math.max(1, Number(e.target.value || 1)))}
            className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm w-20"
          />
        </div>

        <div className="flex flex-col gap-1">
          <label className="text-[11px] text-slate-400 uppercase tracking-wider">LLM Provider</label>
          <select
            value={provider}
            onChange={e => onProviderChange(e.target.value as 'none' | 'ollama' | 'vllm')}
            className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm"
          >
            <option value="ollama">ollama</option>
            <option value="vllm">vllm</option>
            <option value="none">none</option>
          </select>
        </div>

        <div className="flex flex-col gap-1 min-w-[160px]">
          <label className="text-[11px] text-slate-400 uppercase tracking-wider">LLM Model</label>
          <input
            type="text"
            value={model}
            onChange={e => onModelChange(e.target.value)}
            className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm"
            placeholder="gemma3:1b"
          />
        </div>

        {pipelineMode === 'pyrosetta' && (
          <>
            <div className="flex flex-col gap-1">
              <label className="text-[11px] text-slate-400 uppercase tracking-wider">Candidates/Iter</label>
              <input
                type="number"
                min={1}
                max={50}
                value={nCandidates}
                onChange={e => onNCandidatesChange(Math.max(1, Number(e.target.value || 1)))}
                className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm w-20"
              />
            </div>

            <div className="flex flex-col gap-1">
              <label className="text-[11px] text-slate-400 uppercase tracking-wider">Objective</label>
              <select
                value={objectiveMode}
                onChange={e => onObjectiveModeChange(e.target.value as 'auto' | 'ddg_only' | 'ddg_plus_constraints')}
                className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm"
              >
                <option value="auto">auto</option>
                <option value="ddg_only">ddG only</option>
                <option value="ddg_plus_constraints">ddG + constraints</option>
              </select>
            </div>

            <div className="flex flex-col gap-1">
              <label className="text-[11px] text-slate-400 uppercase tracking-wider">Seed</label>
              <input
                type="number"
                value={seedBase}
                onChange={e => onSeedBaseChange(Number(e.target.value || 1000))}
                className="bg-slate-900 border border-slate-700 rounded px-2 py-1 text-sm w-24"
              />
            </div>
          </>
        )}

        <button
          onClick={onStart}
          disabled={busy || running}
          className="bg-emerald-600 hover:bg-emerald-500 disabled:bg-slate-700 disabled:text-slate-400 rounded px-3 py-1.5 text-sm font-semibold"
        >
          Start Run
        </button>
        <button
          onClick={onStop}
          disabled={busy || !running}
          className="bg-rose-700 hover:bg-rose-600 disabled:bg-slate-700 disabled:text-slate-400 rounded px-3 py-1.5 text-sm font-semibold"
        >
          Stop
        </button>

        <div className="text-xs text-slate-400">
          Process: <span className="font-mono text-slate-200">{running ? `running (pid=${pid ?? '-'})` : 'idle'}</span>
        </div>
      </div>
      {message && <p className="text-xs text-cyan-200 mt-2">{message}</p>}
      <p className="text-[11px] text-slate-500 mt-1">
        {pipelineMode === 'pyrosetta'
          ? 'PyRosetta Flow: mutate → FlexPepDock → QC → Critic → Report (no NIM API needed)'
          : 'NIM API Pipeline: ESMFold + DiffDock + PyRosetta (requires NVIDIA_NIM_API_KEY)'}
      </p>
    </section>
  )
}

function ApiBadge({ name, status }: { name: string; status: string }) {
  const color =
    status === 'live'
      ? 'bg-green-500/15 text-green-400 border-green-500/30'
      : status === 'failed'
        ? 'bg-red-500/15 text-red-400 border-red-500/30'
        : 'bg-slate-800 text-slate-500 border-slate-700'

  return (
    <span className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-full text-[10px] font-semibold border ${color}`}>
      {status === 'live' && (
        <span className="relative flex h-1.5 w-1.5">
          <span className="animate-ping absolute inline-flex h-full w-full rounded-full bg-green-400 opacity-75" />
          <span className="relative inline-flex rounded-full h-1.5 w-1.5 bg-green-400" />
        </span>
      )}
      {name}
    </span>
  )
}

function formatTimeSince(isoString: string): string {
  const diff = Date.now() - new Date(isoString).getTime()
  const seconds = Math.floor(diff / 1000)
  if (seconds < 5) return 'just now'
  if (seconds < 60) return `${seconds}s ago`
  const minutes = Math.floor(seconds / 60)
  return `${minutes}m ago`
}

function eventPill(status: string): string {
  if (status === 'completed') return 'bg-green-500/15 text-green-300 border-green-500/40'
  if (status === 'running') return 'bg-blue-500/15 text-blue-300 border-blue-500/40'
  if (status === 'failed') return 'bg-red-500/15 text-red-300 border-red-500/40'
  return 'bg-slate-700/40 text-slate-400 border-slate-600/40'
}

function LoopTimeline({ events }: { events: TimelineEvent[] }) {
  const grouped = events.reduce<Record<number, TimelineEvent[]>>((acc, event) => {
    if (!acc[event.iteration]) acc[event.iteration] = []
    acc[event.iteration].push(event)
    return acc
  }, {})
  const iterations = Object.keys(grouped)
    .map(Number)
    .sort((a, b) => a - b)

  return (
    <div className="space-y-3">
      {iterations.map(iter => (
        <details key={iter} className="border border-slate-800 rounded-lg p-3" open={iter === iterations[iterations.length - 1]}>
          <summary className="cursor-pointer text-xs text-slate-300 font-semibold mb-2">Iteration {iter}</summary>
          <div className="space-y-1.5 mt-2">
            {grouped[iter].map((event, idx) => (
              <div key={`${event.ts}-${idx}`} className="flex items-center gap-2 text-xs">
                <span className={`px-2 py-0.5 rounded-full border font-semibold ${eventPill(event.status)}`}>
                  {event.status.toUpperCase()}
                </span>
                <span className="text-slate-300 font-mono">{event.stage}</span>
                {event.message && <span className="text-slate-500 truncate">{event.message}</span>}
              </div>
            ))}
          </div>
        </details>
      ))}
    </div>
  )
}

export default App
