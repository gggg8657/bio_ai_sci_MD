import { useState, useCallback } from 'react'
import { PipelineStatus } from '../components/PipelineStatus'
import { AgentMonitor } from '../components/AgentMonitor'
import { CandidateTable } from '../components/CandidateTable'
import { PharmacologyPanel } from '../components/PharmacologyPanel'
import { ValidationPanel } from '../components/ValidationPanel'
import { QCGateChart } from '../components/QCGateChart'
import { ConvergenceGraph } from '../components/ConvergenceGraph'
import { RiskMatrix } from '../components/RiskMatrix'
import { VisualizationPanel } from '../components/VisualizationPanel'
import { AgentFlowDiagram } from '../components/AgentFlowDiagram'
import { SequenceLogo } from '../components/SequenceLogo'
import { MutationAnalysis } from '../components/MutationAnalysis'
import { PositionEnrichment } from '../components/PositionEnrichment'
import { ExperimentControl } from '../components/ExperimentControl'
import { MoleculeViewer } from '../components/MoleculeViewer'
import { LoopTimeline } from '../components/LoopTimeline'
import { DdGDistribution } from '../components/DdGDistribution'
import { SARHeatmap } from '../components/SARHeatmap'
import { RunComparisonPanel } from '../components/RunComparisonPanel'
import type { VisualizationImage } from '../types'
import { usePipelineContext } from '../contexts/PipelineContext'
import { useExperiment } from '../hooks/useExperiment'
import { PIPELINE_STEPS, AGENTS, CANDIDATES, QC_GATES, CONVERGENCE_DATA, CURRENT_ITERATION, TOTAL_ITERATIONS } from '../data/mockData'

export function SiloBPage() {
  const live = usePipelineContext()
  const experiment = useExperiment(3000)
  const isArchive = !!live.viewingArchive
  const isLive = live.connected && (live.steps.length > 0 || isArchive)
  const currentRunFailed = isLive && (
    live.steps.some(step => step.status === 'failed') ||
    live.timeline.some(event => event.status === 'failed')
  )
  const showHistoricalFallback = isLive && currentRunFailed && live.candidates.length === 0 && live.historicalCandidates.length > 0

  const [viewerPdb, setViewerPdb] = useState<{ url: string; id: string } | null>(null)
  const [selectedCandidateIds, setSelectedCandidateIds] = useState<Set<string>>(new Set())

  const handleView3D = useCallback((candidateId: string) => {
    const allCands = [...live.candidates, ...live.historicalCandidates]
    const cand = allCands.find(c => c.id === candidateId)
    if (cand?.pdb_path) {
      setViewerPdb({ url: `/api/structures/${cand.pdb_path}`, id: candidateId })
      return
    }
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

  return (
    <>
      <ExperimentControl experiment={experiment} iteration={iteration} totalIterations={totalIterations} />

      <section className="card border border-slate-800/80">
        <p className="text-xs text-slate-300">
          Iteration loop: <span className="font-mono text-blue-300">mutate -&gt; dock -&gt; QC -&gt; Critic -&gt; Reporter</span>
        </p>
        <p className="text-xs text-slate-400 mt-1">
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
            <span className="text-xs text-slate-400">{timeline.length} events</span>
          </div>
          <LoopTimeline events={timeline} />
        </section>
      )}

      {visualizationImages.length > 0 && (
        <VisualizationPanel images={visualizationImages} iteration={iteration} />
      )}

      <div className="grid grid-cols-1 lg:grid-cols-[300px_1fr] gap-4 items-start">
        <AgentMonitor agents={agents} iteration={iteration} executionMode={executionMode} />
        <CandidateTable candidates={candidates} historicalCandidates={isLive ? live.historicalCandidates : []} onView3D={handleView3D} onSelectionChange={setSelectedCandidateIds} archiveRunId={live.viewingArchive} />
      </div>

      <DdGDistribution candidates={candidates} />

      <ValidationPanel candidates={candidates} selectedIds={selectedCandidateIds} />
      <PharmacologyPanel candidates={candidates} />
      <SARHeatmap candidates={candidates} />
      <AgentFlowDiagram agents={agents} rosettaSubsteps={rosettaSubsteps} iteration={iteration} totalIterations={totalIterations} />

      <SequenceLogo candidates={candidates} />
      <MutationAnalysis candidates={candidates} />
      <PositionEnrichment candidates={candidates} />

      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        <QCGateChart gates={qcGates} />
        <ConvergenceGraph data={convergence} />
      </div>

      <RunComparisonPanel runs={isLive ? live.archivedRuns : []} currentRunId={isLive ? live.runId : null} />

      <RiskMatrix />

      {viewerPdb && (
        <MoleculeViewer
          pdbUrl={viewerPdb.url}
          candidateId={viewerPdb.id}
          onClose={() => setViewerPdb(null)}
        />
      )}
    </>
  )
}
