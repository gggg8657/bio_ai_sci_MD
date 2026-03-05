import { GitCompareArrows, FlaskConical, Dna } from 'lucide-react'
import { PipelineStatus } from '../components/PipelineStatus'
import { CandidateTable } from '../components/CandidateTable'
import { ConvergenceGraph } from '../components/ConvergenceGraph'
import { PlaceholderState } from '../components/PlaceholderState'
import { usePipelineContext } from '../contexts/PipelineContext'
import type { PipelineStep, Candidate, ConvergencePoint } from '../types'
import { PIPELINE_STEPS, CANDIDATES, CONVERGENCE_DATA } from '../data/mockData'

const SILO_A_STEPS: PipelineStep[] = [
  { id: 'step01', label: 'Receptor Prep (OpenFold3)', shortLabel: 'Receptor', status: 'pending' },
  { id: 'step02', label: 'Backbone Design (RFdiffusion)', shortLabel: 'Backbone', status: 'pending' },
  { id: 'step03', label: 'Sequence Design (ProteinMPNN)', shortLabel: 'SeqDesign', status: 'pending' },
  { id: 'step04', label: 'Fast QC (ESMFold)', shortLabel: 'QC', status: 'pending' },
  { id: 'step05', label: 'Docking (DiffDock + Boltz-2)', shortLabel: 'Docking', status: 'pending' },
  { id: 'step06', label: 'Rosetta Refinement', shortLabel: 'Rosetta', status: 'pending' },
  { id: 'step07', label: 'Analysis', shortLabel: 'Analysis', status: 'pending' },
]

const UNIFIED_RANKING_WEIGHTS = [
  { metric: 'ddG (binding energy)', weight: 0.35, source: 'Both silos' },
  { metric: 'Selectivity margin', weight: 0.20, source: 'Silo A only' },
  { metric: 'Stability (half-life)', weight: 0.15, source: 'Silo A only' },
  { metric: 'Pharmacokinetics', weight: 0.15, source: 'Both silos' },
  { metric: 'Chelator compatibility', weight: 0.15, source: 'Both silos' },
]

const EMPTY_CANDIDATES: Candidate[] = []
const EMPTY_CONVERGENCE: ConvergencePoint[] = []

export function CombinedPage() {
  const live = usePipelineContext()
  const isLive = live.connected && live.steps.length > 0
  const siloBSteps = isLive ? live.steps : PIPELINE_STEPS
  const siloBCandidates = isLive ? live.candidates : CANDIDATES
  const siloBConvergence = isLive ? live.convergence : CONVERGENCE_DATA
  const siloBIteration = isLive ? live.iteration : 0
  const siloBTotal = isLive ? live.totalIterations : 5

  return (
    <div className="space-y-4">
      {/* Header */}
      <section className="card border border-teal-500/20">
        <div className="flex items-center gap-3">
          <div className="w-8 h-8 rounded-lg bg-teal-500/20 border border-teal-500/30 flex items-center justify-center">
            <GitCompareArrows className="w-4 h-4 text-teal-400" />
          </div>
          <div className="flex-1">
            <h2 className="text-sm font-bold text-slate-100">Combined: Cross-Silo Comparison</h2>
            <p className="text-xs text-slate-400">Unified candidate ranking across Silo A and Silo B</p>
          </div>
        </div>
      </section>

      {/* Dual Pipeline Progress */}
      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <div>
          <div className="flex items-center gap-2 mb-2">
            <Dna className="w-3.5 h-3.5 text-cyan-400" />
            <span className="text-xs font-semibold text-cyan-300">Silo B: PyRosetta</span>
            {isLive && (
              <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-green-500/15 text-green-300 border border-green-500/30">
                active
              </span>
            )}
          </div>
          <PipelineStatus
            steps={siloBSteps}
            rosettaSubsteps={isLive ? live.rosettaSubsteps : []}
            iteration={siloBIteration}
            totalIterations={siloBTotal}
            completed={isLive ? live.completed : false}
            executionMode={isLive ? live.executionMode : 'full'}
          />
        </div>
        <div>
          <div className="flex items-center gap-2 mb-2">
            <FlaskConical className="w-3.5 h-3.5 text-purple-400" />
            <span className="text-xs font-semibold text-purple-300">Silo A: 3-ARM NIM</span>
            <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-amber-500/15 text-amber-300 border border-amber-500/30">
              design phase
            </span>
          </div>
          <PipelineStatus
            steps={SILO_A_STEPS}
            rosettaSubsteps={[]}
            iteration={0}
            totalIterations={1}
            completed={false}
            executionMode="full"
          />
        </div>
      </div>

      {/* Side-by-side Silo Summary */}
      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        <section className="card border border-cyan-500/20">
          <div className="flex items-center gap-2 mb-3">
            <Dna className="w-4 h-4 text-cyan-400" />
            <h3 className="text-sm font-semibold text-cyan-300">Silo B Summary</h3>
          </div>
          <div className="space-y-2">
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Strategy</span>
              <span className="text-slate-200">SST-14 guided mutation + FlexPepDock</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">API Dependency</span>
              <span className="text-green-400 font-medium">None (local only)</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Status</span>
              <span className={isLive ? 'text-green-400 font-medium' : 'text-slate-400'}>
                {isLive ? 'Operational' : 'Disconnected'}
              </span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Candidates</span>
              <span className="text-slate-200 font-mono">{siloBCandidates.length || '—'}</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Best ddG</span>
              <span className="text-slate-200 font-mono">
                {siloBCandidates.length > 0
                  ? `${Math.min(...siloBCandidates.map(c => c.ddG)).toFixed(1)} kcal/mol`
                  : '—'}
              </span>
            </div>
          </div>
        </section>

        <section className="card border border-purple-500/20">
          <div className="flex items-center gap-2 mb-3">
            <FlaskConical className="w-4 h-4 text-purple-400" />
            <h3 className="text-sm font-semibold text-purple-300">Silo A Summary</h3>
          </div>
          <div className="space-y-2">
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Strategy</span>
              <span className="text-slate-200">De novo backbone + 8 NIM APIs</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">API Dependency</span>
              <span className="text-amber-400 font-medium">8 NVIDIA NIM APIs</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Status</span>
              <span className="text-amber-400 font-medium">Design Phase</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Candidates</span>
              <span className="text-slate-400 font-mono">—</span>
            </div>
            <div className="flex justify-between text-xs">
              <span className="text-slate-400">Best ddG</span>
              <span className="text-slate-400 font-mono">—</span>
            </div>
          </div>
        </section>
      </div>

      {/* Unified Ranking Formula */}
      <section className="card border border-slate-800/80">
        <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-3">
          Unified Ranking Formula
        </h3>
        <div className="space-y-2">
          {UNIFIED_RANKING_WEIGHTS.map(w => (
            <div key={w.metric} className="flex items-center gap-3">
              <div className="w-24 flex-shrink-0">
                <div className="h-2 bg-slate-800 rounded-full overflow-hidden">
                  <div
                    className="h-full rounded-full bg-gradient-to-r from-teal-500 to-cyan-400"
                    style={{ width: `${w.weight * 100 * 2.86}%` }}
                  />
                </div>
              </div>
              <span className="text-xs font-mono text-teal-300 w-10 flex-shrink-0">{(w.weight * 100).toFixed(0)}%</span>
              <span className="text-xs text-slate-200 flex-1">{w.metric}</span>
              <span className="text-[10px] text-slate-400">{w.source}</span>
            </div>
          ))}
        </div>
      </section>

      {/* Cross-Silo Candidate Table */}
      <div>
        <div className="flex items-center gap-2 mb-2">
          <GitCompareArrows className="w-3.5 h-3.5 text-teal-400" />
          <span className="text-xs font-semibold text-teal-300">Unified Candidate Ranking</span>
        </div>
        {siloBCandidates.length > 0 ? (
          <CandidateTable candidates={siloBCandidates} />
        ) : (
          <PlaceholderState message="Candidates will appear when both pipelines produce results">
            <CandidateTable candidates={EMPTY_CANDIDATES} />
          </PlaceholderState>
        )}
      </div>

      {/* Convergence Overlay */}
      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        <div>
          <div className="flex items-center gap-2 mb-2">
            <Dna className="w-3 h-3 text-cyan-400" />
            <span className="text-[10px] font-semibold text-cyan-300 uppercase tracking-wider">Silo B Convergence</span>
          </div>
          <ConvergenceGraph data={siloBConvergence} />
        </div>
        <div>
          <div className="flex items-center gap-2 mb-2">
            <FlaskConical className="w-3 h-3 text-purple-400" />
            <span className="text-[10px] font-semibold text-purple-300 uppercase tracking-wider">Silo A Convergence</span>
          </div>
          <PlaceholderState message="Awaiting Silo A data">
            <ConvergenceGraph data={EMPTY_CONVERGENCE} />
          </PlaceholderState>
        </div>
      </div>

      {/* Cross-silo Validation */}
      <section className="card border border-slate-800/80">
        <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-3">
          Cross-Silo Validation
        </h3>
        <div className="bg-slate-800/50 rounded-lg p-4">
          <div className="text-center space-y-3">
            <div className="flex items-center justify-center gap-6">
              <div className="text-center">
                <div className="w-12 h-12 rounded-full bg-cyan-500/20 border border-cyan-500/30 flex items-center justify-center mx-auto mb-1">
                  <Dna className="w-5 h-5 text-cyan-400" />
                </div>
                <span className="text-[10px] text-cyan-300 font-medium">Silo B</span>
                <p className="text-[10px] text-slate-400">{siloBCandidates.length} candidates</p>
              </div>
              <div className="flex flex-col items-center">
                <GitCompareArrows className="w-6 h-6 text-teal-400" />
                <span className="text-[10px] text-teal-300 mt-1">motif match?</span>
              </div>
              <div className="text-center">
                <div className="w-12 h-12 rounded-full bg-purple-500/20 border border-purple-500/30 flex items-center justify-center mx-auto mb-1">
                  <FlaskConical className="w-5 h-5 text-purple-400" />
                </div>
                <span className="text-[10px] text-purple-300 font-medium">Silo A</span>
                <p className="text-[10px] text-slate-400">0 candidates</p>
              </div>
            </div>
            <p className="text-xs text-slate-400 max-w-md mx-auto">
              Two independent approaches finding the same binding motif = dramatically higher confidence.
            </p>
          </div>
        </div>
      </section>
    </div>
  )
}
