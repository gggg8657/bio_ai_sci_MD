import { FlaskConical, Wifi, WifiOff, Cpu, History, ChevronDown } from 'lucide-react'
import { PipelineStatus } from './components/PipelineStatus'
import { AgentMonitor } from './components/AgentMonitor'
import { CandidateTable } from './components/CandidateTable'
import { PharmacologyPanel } from './components/PharmacologyPanel'
import { ValidationPanel } from './components/ValidationPanel'
import { QCGateChart } from './components/QCGateChart'
import { ConvergenceGraph } from './components/ConvergenceGraph'
import { RiskMatrix } from './components/RiskMatrix'
import { VisualizationPanel } from './components/VisualizationPanel'
import { AgentFlowDiagram } from './components/AgentFlowDiagram'
import { ExperimentControl } from './components/ExperimentControl'
import { MoleculeViewer } from './components/MoleculeViewer'
import { useState, useCallback } from 'react'
import type { TimelineEvent, VisualizationImage } from './types'
import { usePipelineStatus } from './hooks/usePipelineStatus'
import { PipelineProvider } from './contexts/PipelineContext'
import { useExperiment } from './hooks/useExperiment'
import { PIPELINE_STEPS, AGENTS, CANDIDATES, QC_GATES, CONVERGENCE_DATA, CURRENT_ITERATION, TOTAL_ITERATIONS } from './data/mockData'
import './index.css'

function App() {
  const live = usePipelineStatus(2000)
  const experiment = useExperiment(3000)
  const isArchive = !!live.viewingArchive
  const isLive = live.connected && (live.steps.length > 0 || isArchive)
  const currentRunFailed = isLive && (
    live.steps.some(step => step.status === 'failed') ||
    live.timeline.some(event => event.status === 'failed')
  )
  const showHistoricalFallback = isLive && currentRunFailed && live.candidates.length === 0 && live.historicalCandidates.length > 0

  // 3D Viewer state
  const [viewerPdb, setViewerPdb] = useState<{ url: string; id: string } | null>(null)

  // Shared selection state for CandidateTable → ValidationPanel
  const [selectedCandidateIds, setSelectedCandidateIds] = useState<Set<string>>(new Set())

  const handleView3D = useCallback((candidateId: string) => {
    // Check if candidate has a pdb_path from the backend (works for both live and archived runs)
    const allCands = [...live.candidates, ...live.historicalCandidates]
    const cand = allCands.find(c => c.id === candidateId)
    if (cand?.pdb_path) {
      setViewerPdb({ url: `/api/structures/${cand.pdb_path}`, id: candidateId })
      return
    }

    // Fallback: construct path from candidateId pattern (legacy runs without pdb_path)
    const base = 'pyrosetta_flow/sst14_agentic_mutdock'
    let pdbUrl: string

    const iterMatch = candidateId.match(/^iter(\d+)_cand(\d+)$/)
    if (iterMatch) {
      const iterNum = iterMatch[1].padStart(2, '0')
      const candNum = iterMatch[2].padStart(3, '0')
      pdbUrl = `/api/structures/${base}/iter_${iterNum}/cand_${candNum}.pdb`
    } else if (candidateId.startsWith('baseline')) {
      pdbUrl = `/api/structures/${base}/baseline_refined.pdb`
    } else {
      pdbUrl = `/api/structures/${base}/${candidateId}.pdb`
    }

    setViewerPdb({ url: pdbUrl, id: candidateId })
  }, [live.candidates, live.historicalCandidates])

  // Use live data when connected, fallback to mock
  const steps = isLive ? live.steps : PIPELINE_STEPS
  const agents = isLive ? live.agents : AGENTS
  const candidates = isLive
    ? (showHistoricalFallback ? live.historicalCandidates : live.candidates)
    : CANDIDATES
  const qcGates = isLive ? live.qcGates : QC_GATES
  const convergence = isLive ? live.convergence : CONVERGENCE_DATA
  const iteration = isLive ? live.iteration : CURRENT_ITERATION
  const totalIterations = isLive ? live.totalIterations : TOTAL_ITERATIONS
  const executionMode = isLive ? live.executionMode : 'full'
  const rosettaSubsteps = isLive ? live.rosettaSubsteps : []
  const timeline = isLive ? live.timeline : []

  const visualizationImages: VisualizationImage[] = isLive && live.visualizationImages
    ? live.visualizationImages
    : []

  const timeSince = isLive && live.updatedAt
    ? formatTimeSince(live.updatedAt)
    : '—'

  return (
    <PipelineProvider value={live}>
    <div className="min-h-screen bg-slate-950 text-slate-100">
      {/* ── Header ── */}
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
                Agentic Multi-Step Optimization &middot; AG_src Monitor
              </p>
            </div>
          </div>

          <div className="flex items-center gap-5 text-xs flex-shrink-0">
            {/* LLM Model Info */}
            {isLive && live.llmModel && (
              <div className="hidden md:flex items-center gap-1.5 bg-slate-900 border border-slate-800 rounded-lg px-2.5 py-1.5">
                <Cpu className="w-3 h-3 text-purple-400" />
                <span className="text-[10px] text-purple-300 font-medium">{live.llmModel.split('(')[0].trim()}</span>
              </div>
            )}

            {isLive && executionMode === 'pyrosettaOnly' && (
              <div className="hidden md:flex items-center gap-1.5 bg-amber-500/10 border border-amber-500/30 rounded-lg px-2.5 py-1.5">
                <span className="text-[10px] text-amber-300 font-semibold">PyRosetta-only</span>
              </div>
            )}

            {/* Live API badges */}
            {isLive && (
              <div className="hidden sm:flex gap-1.5">
                <ApiBadge name="ESMFold" status={live.liveApis.esmfold} />
                <ApiBadge name="MolMIM" status={live.liveApis.molmim} />
                {live.executionMode === 'pyrosettaOnly' && (
                  <span className="inline-flex items-center gap-1 px-2 py-0.5 rounded-full text-[10px] font-semibold border bg-cyan-500/15 text-cyan-300 border-cyan-500/30">
                    PyRosetta-only
                  </span>
                )}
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

            {/* Run history selector */}
            {live.archivedRuns.length > 0 && (
              <RunSelector
                runs={live.archivedRuns}
                currentRunId={live.viewingArchive ?? (isLive ? live.runId : null)}
                isViewingArchive={!!live.viewingArchive}
                onSwitch={live.switchRun}
              />
            )}

            {/* Connection status */}
            <div className={`flex items-center gap-2 border rounded-full px-3 py-1.5 ${
              live.viewingArchive
                ? 'bg-slate-900 border-amber-500/30'
                : isLive
                  ? 'bg-slate-900 border-green-500/30'
                  : live.connected
                    ? 'bg-slate-900 border-yellow-500/30'
                    : 'bg-slate-900 border-slate-700'
            }`}>
              {live.viewingArchive ? (
                <>
                  <History className="w-3 h-3 text-amber-400" />
                  <span className="text-amber-400 font-semibold text-[11px]">Archive</span>
                </>
              ) : isLive ? (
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

      {/* ── Main Dashboard ── */}
      <main className="max-w-[1800px] mx-auto px-5 py-5 space-y-4">

        {/* Row 0: Experiment Control Panel */}
        <ExperimentControl experiment={experiment} iteration={iteration} totalIterations={totalIterations} />

        {/* Row 1: Pipeline Status (full width) */}
        <section className="card border border-slate-800/80">
          <p className="text-xs text-slate-300">
            Iteration loop: <span className="font-mono text-blue-300">mutate -&gt; dock -&gt; QC -&gt; Critic -&gt; Reporter</span>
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
            <p className="text-xs text-amber-200">
              Current run failed; showing historical ranking.
            </p>
          </section>
        )}

        {executionMode === 'pyrosettaOnly' && timeline.length > 0 && (
          <section className="card">
            <div className="flex items-center justify-between mb-3">
              <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
                Loop Timeline
              </h2>
              <span className="text-[11px] text-slate-500">{timeline.length} events</span>
            </div>
            <LoopTimeline events={timeline} />
          </section>
        )}

        {/* Row 1.5: Visualization (shown when images available) */}
        {visualizationImages.length > 0 && (
          <VisualizationPanel images={visualizationImages} iteration={iteration} />
        )}

        {/* Row 2: Agent Monitor (left) + Candidate Table (right) */}
        <div className="grid grid-cols-1 lg:grid-cols-[300px_1fr] gap-4 items-start">
          <AgentMonitor agents={agents} iteration={iteration} executionMode={executionMode} />
          <CandidateTable candidates={candidates} historicalCandidates={isLive ? live.historicalCandidates : []} onView3D={handleView3D} onSelectionChange={setSelectedCandidateIds} archiveRunId={live.viewingArchive} />
        </div>

        {/* Row 2.5: Unified Validation (preset + custom criteria) */}
        <ValidationPanel candidates={candidates} selectedIds={selectedCandidateIds} />

        {/* Row 2.6: Pharmacology Panel */}
        <PharmacologyPanel candidates={candidates} />

        {/* Row 2.6: Agent Flow Diagram (Figure 1 from the paper) */}
        <AgentFlowDiagram agents={agents} rosettaSubsteps={rosettaSubsteps} iteration={iteration} totalIterations={totalIterations} />

        {/* Row 3: QC Gate Chart + Convergence Graph */}
        <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
          <QCGateChart gates={qcGates} />
          <ConvergenceGraph data={convergence} />
        </div>

        {/* Row 4: Risk Matrix (full width) */}
        <RiskMatrix />
      </main>

      {/* ── Footer ── */}
      <footer className="border-t border-slate-800/60 mt-6">
        <div className="max-w-[1800px] mx-auto px-5 py-3 flex items-center justify-between text-[11px] text-slate-600">
          <span>AI4SCI KAERI &middot; Agentic Pipeline Monitor v0.2</span>
          <span className="flex items-center gap-2">
            {isLive && live.runId && (
              <span className="text-slate-500">Run: {live.runId}</span>
            )}
            <span>SSTR2 Peptide Binder Design &middot; 2026</span>
          </span>
        </div>
      </footer>

      {/* 3D Molecule Viewer Modal */}
      {viewerPdb && (
        <MoleculeViewer
          pdbUrl={viewerPdb.url}
          candidateId={viewerPdb.id}
          onClose={() => setViewerPdb(null)}
        />
      )}
    </div>
    </PipelineProvider>
  )
}

function ApiBadge({ name, status }: { name: string; status: string }) {
  const color = status === 'live'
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
  const iterations = Object.keys(grouped).map(Number).sort((a, b) => a - b)

  return (
    <div className="space-y-3">
      {iterations.map(iter => {
        const iterEvents = grouped[iter]
        // Separate parent events from refine children (rosetta.refine.{cid})
        const parentEvents: TimelineEvent[] = []
        const refineChildren: TimelineEvent[] = []
        for (const ev of iterEvents) {
          if (ev.stage.startsWith('rosetta.refine.')) {
            refineChildren.push(ev)
          } else {
            parentEvents.push(ev)
          }
        }

        // Count refine child statuses for summary
        const nDone = refineChildren.filter(c => c.status === 'completed').length
        const nFailed = refineChildren.filter(c => c.status === 'failed').length
        const nRunning = refineChildren.filter(c => c.status === 'running').length
        const nTotal = refineChildren.length

        return (
          <details key={iter} className="border border-slate-800 rounded-lg p-3" open={iter === iterations[iterations.length - 1]}>
            <summary className="cursor-pointer text-xs text-slate-300 font-semibold mb-2">
              Iteration {iter}
              {nTotal > 0 && (
                <span className="ml-2 text-[10px] text-slate-500 font-normal">
                  ({nDone}/{nTotal} docked{nFailed > 0 ? `, ${nFailed} failed` : ''}{nRunning > 0 ? `, ${nRunning} running` : ''})
                </span>
              )}
            </summary>
            <div className="space-y-1 mt-2">
              {parentEvents.map((event, idx) => {
                const isRefineParent = event.stage === 'rosetta.refine'
                return (
                  <div key={`${event.ts}-${idx}`}>
                    <div className="flex items-center gap-2 text-xs">
                      <span className="text-slate-700 select-none">├─</span>
                      <span className={`px-2 py-0.5 rounded-full border font-semibold text-[10px] ${eventPill(event.status)}`}>
                        {event.status.toUpperCase()}
                      </span>
                      <span className="text-slate-300 font-mono">{event.stage}</span>
                      {event.message && <span className="text-slate-500 truncate max-w-[400px]">{event.message}</span>}
                    </div>
                    {/* Render refine children as tree branches */}
                    {isRefineParent && refineChildren.length > 0 && (
                      <div className="ml-6 mt-1 space-y-0.5">
                        {refineChildren.map((child, cidx) => {
                          const candId = child.stage.replace('rosetta.refine.', '')
                          const isLast = cidx === refineChildren.length - 1
                          return (
                            <div key={`${child.ts}-${cidx}`} className="flex items-center gap-2 text-xs">
                              <span className="text-slate-700 select-none">{isLast ? '└─' : '├─'}</span>
                              <span className={`px-1.5 py-0.5 rounded-full border font-semibold text-[9px] ${eventPill(child.status)}`}>
                                {child.status === 'completed' ? '✓' : child.status === 'failed' ? '✗' : child.status === 'running' ? '⟳' : '·'}
                              </span>
                              <span className="text-slate-400 font-mono text-[10px]">{candId}</span>
                              {child.message && (
                                <span className={`truncate max-w-[350px] text-[10px] ${
                                  child.status === 'failed' ? 'text-red-400' : child.status === 'completed' ? 'text-green-400/70' : 'text-slate-500'
                                }`}>
                                  {child.message.replace(`${candId}: `, '')}
                                </span>
                              )}
                            </div>
                          )
                        })}
                      </div>
                    )}
                  </div>
                )
              })}
            </div>
          </details>
        )
      })}
    </div>
  )
}

function RunSelector({
  runs,
  currentRunId,
  isViewingArchive,
  onSwitch,
}: {
  runs: { run_id: string; started_at: string; iteration: number; total_iterations: number; n_candidates: number; best_ddg: number | null; label?: string; llm_model?: string }[]
  currentRunId: string | null
  isViewingArchive: boolean
  onSwitch: (runId: string | null) => void
}) {
  const [open, setOpen] = useState(false)

  return (
    <div className="relative">
      <button
        onClick={() => setOpen(o => !o)}
        className="hidden md:flex items-center gap-1.5 bg-slate-900 border border-slate-700 hover:border-slate-600 rounded-lg px-2.5 py-1.5 text-[10px] text-slate-300 transition-colors"
      >
        <History className="w-3 h-3 text-slate-400" />
        <span className="font-medium">Runs ({runs.length})</span>
        <ChevronDown className="w-3 h-3 text-slate-500" />
      </button>
      {open && (
        <div className="absolute right-0 top-full mt-1 z-50 w-72 bg-slate-900 border border-slate-700 rounded-lg shadow-xl overflow-hidden">
          {/* Back to live */}
          <button
            onClick={() => { onSwitch(null); setOpen(false) }}
            className={`w-full text-left px-3 py-2 text-xs border-b border-slate-800 transition-colors ${
              !isViewingArchive
                ? 'bg-green-500/10 text-green-300'
                : 'text-slate-300 hover:bg-slate-800'
            }`}
          >
            <span className="font-semibold">Live Run</span>
            {!isViewingArchive && <span className="ml-2 text-green-400 text-[10px]">(viewing)</span>}
          </button>
          {/* Archived runs */}
          {runs.map(run => {
            const isCurrent = isViewingArchive && currentRunId === run.run_id
            return (
              <button
                key={run.run_id}
                onClick={() => { onSwitch(run.run_id); setOpen(false) }}
                className={`w-full text-left px-3 py-2 text-xs border-b border-slate-800/50 transition-colors ${
                  isCurrent ? 'bg-amber-500/10 text-amber-200' : 'text-slate-400 hover:bg-slate-800'
                }`}
              >
                <div className="flex justify-between items-center">
                  <span className="font-mono font-medium">{run.run_id}</span>
                  <span className="flex items-center gap-1">
                    {run.run_id.includes('4paper') && (
                      <span className="bg-blue-500/20 text-blue-300 border border-blue-500/30 rounded px-1 py-0.5 text-[9px] font-semibold">4paper</span>
                    )}
                    {isCurrent && <span className="text-amber-400 text-[10px]">(viewing)</span>}
                  </span>
                </div>
                <div className="flex gap-3 mt-0.5 text-[10px] text-slate-500">
                  <span>iter {run.iteration}/{run.total_iterations}</span>
                  <span>{run.n_candidates} candidates</span>
                  {run.best_ddg != null && <span>best: {run.best_ddg.toFixed(1)}</span>}
                </div>
              </button>
            )
          })}
        </div>
      )}
    </div>
  )
}

export default App
