import { FlaskConical, Cpu, Server } from 'lucide-react'
import { PipelineStatus } from '../components/PipelineStatus'
import { AgentMonitor } from '../components/AgentMonitor'
import { CandidateTable } from '../components/CandidateTable'
import { QCGateChart } from '../components/QCGateChart'
import { ConvergenceGraph } from '../components/ConvergenceGraph'
import { PlaceholderState } from '../components/PlaceholderState'
import type { PipelineStep, Agent, Candidate, QCGate, ConvergencePoint } from '../types'

const SILO_A_STEPS: PipelineStep[] = [
  { id: 'step01', label: 'Receptor Prep (OpenFold3)', shortLabel: 'Receptor', status: 'pending' },
  { id: 'step02', label: 'Backbone Design (RFdiffusion)', shortLabel: 'Backbone', status: 'pending' },
  { id: 'step03', label: 'Sequence Design (ProteinMPNN)', shortLabel: 'SeqDesign', status: 'pending' },
  { id: 'step03b', label: 'BLOSUM62 Mutation (Local)', shortLabel: 'BLOSUM', status: 'pending' },
  { id: 'step04', label: 'Fast QC (ESMFold)', shortLabel: 'QC', status: 'pending' },
  { id: 'step05', label: 'Docking (DiffDock + Boltz-2)', shortLabel: 'Docking', status: 'pending' },
  { id: 'step05b', label: 'Selectivity Screening', shortLabel: 'Select', status: 'pending' },
  { id: 'step06', label: 'Rosetta Refinement (PyRosetta)', shortLabel: 'Rosetta', status: 'pending' },
  { id: 'step07', label: 'Analysis (FoldMason + PyMOL)', shortLabel: 'Analysis', status: 'pending' },
  { id: 'step08', label: 'Stability Prediction', shortLabel: 'Stability', status: 'pending' },
]

const SILO_A_AGENTS: Agent[] = [
  { id: 'planner', name: 'Planner', type: 'LLM', status: 'idle', lastMessage: 'Awaiting pipeline start', taskCount: 0, isRuntimeActive: false },
  { id: 'critic', name: 'Scientist Critic', type: 'LLM', status: 'idle', lastMessage: 'Awaiting pipeline start', taskCount: 0, isRuntimeActive: false },
  { id: 'reporter', name: 'Reporter', type: 'LLM', status: 'idle', lastMessage: 'Awaiting pipeline start', taskCount: 0, isRuntimeActive: false },
  { id: 'qc-ranker', name: 'QC & Ranker', type: 'Code', status: 'idle', lastMessage: 'Multi-gate QC ready (pLDDT + dock + rosetta + selectivity)', taskCount: 0, isRuntimeActive: false },
  { id: 'diversity-mgr', name: 'Diversity Manager', type: 'Code', status: 'idle', lastMessage: 'FoldMason structural comparison ready', taskCount: 0, isRuntimeActive: false },
]

const EMPTY_CANDIDATES: Candidate[] = []
const EMPTY_QC: QCGate[] = [
  { name: 'pLDDT Gate', criterion: 'pLDDT > 70', passed: 0, failed: 0, total: 0 },
  { name: 'Dock Score', criterion: 'DiffDock score < -8.0', passed: 0, failed: 0, total: 0 },
  { name: 'Rosetta ddG', criterion: 'ddG < -5.0 kcal/mol', passed: 0, failed: 0, total: 0 },
  { name: 'Selectivity', criterion: 'SSTR2 margin > 2.0', passed: 0, failed: 0, total: 0 },
]
const EMPTY_CONVERGENCE: ConvergencePoint[] = []

const NIM_APIS = [
  { name: 'ESMFold', vram: '~8 GB', local: true, priority: 'High' },
  { name: 'ProteinMPNN', vram: '~8 GB', local: true, priority: 'High' },
  { name: 'RFdiffusion', vram: '~24 GB', local: false, priority: 'Medium' },
  { name: 'DiffDock', vram: '~16 GB', local: false, priority: 'Medium' },
  { name: 'Boltz-2', vram: '~24 GB', local: false, priority: 'Low' },
  { name: 'OpenFold3', vram: '~16 GB', local: false, priority: 'Low' },
  { name: 'ESM2', vram: '~4 GB', local: true, priority: 'Low' },
  { name: 'MolMIM', vram: '~8 GB', local: false, priority: 'Low' },
]

export function SiloAPage() {
  return (
    <div className="space-y-4">
      {/* Status Banner */}
      <section className="card border border-purple-500/20">
        <div className="flex items-center gap-3">
          <div className="w-8 h-8 rounded-lg bg-purple-500/20 border border-purple-500/30 flex items-center justify-center">
            <FlaskConical className="w-4 h-4 text-purple-400" />
          </div>
          <div className="flex-1">
            <h2 className="text-sm font-bold text-slate-100">Silo A: 3-ARM Full NIM Pipeline</h2>
            <p className="text-xs text-slate-400">De novo backbone design with 8 NVIDIA NIM APIs &middot; 10-step pipeline</p>
          </div>
          <span className="text-[10px] px-2 py-0.5 rounded-full bg-amber-500/15 text-amber-300 border border-amber-500/30 font-semibold">
            Design Phase
          </span>
        </div>
      </section>

      {/* Pipeline Progress — reusing PipelineStatus component */}
      <PipelineStatus
        steps={SILO_A_STEPS}
        rosettaSubsteps={[]}
        iteration={0}
        totalIterations={1}
        completed={false}
        executionMode="full"
      />

      {/* NIM API Services */}
      <section className="card border border-slate-800/80">
        <div className="flex items-center gap-2 mb-3">
          <Server className="w-4 h-4 text-cyan-400" />
          <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            NIM API Services
          </h3>
        </div>
        <div className="overflow-x-auto">
          <table className="w-full text-xs">
            <thead>
              <tr className="text-slate-400 text-left border-b border-slate-800">
                <th className="pb-2 font-semibold">Service</th>
                <th className="pb-2 font-semibold">GPU VRAM</th>
                <th className="pb-2 font-semibold">Deploy</th>
                <th className="pb-2 font-semibold">Priority</th>
                <th className="pb-2 font-semibold">Status</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-slate-800/50">
              {NIM_APIS.map(api => (
                <tr key={api.name}>
                  <td className="py-2">
                    <div className="flex items-center gap-1.5">
                      <Cpu className="w-3 h-3 text-purple-400" />
                      <span className="font-medium text-slate-200">{api.name}</span>
                    </div>
                  </td>
                  <td className="py-2 text-slate-400 font-mono">{api.vram}</td>
                  <td className="py-2">
                    <span className={`text-[10px] px-1.5 py-0.5 rounded-full border font-medium ${
                      api.local
                        ? 'bg-green-500/15 text-green-300 border-green-500/30'
                        : 'bg-blue-500/15 text-blue-300 border-blue-500/30'
                    }`}>
                      {api.local ? 'local' : 'cloud'}
                    </span>
                  </td>
                  <td className="py-2 text-slate-400">{api.priority}</td>
                  <td className="py-2">
                    <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-slate-700/60 text-slate-400 border border-slate-600/40">
                      not configured
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <p className="text-[10px] text-slate-400 mt-3">
          Recommended local deploy: ESMFold + ProteinMPNN + ESM2 (~20 GB VRAM). Rest via NGC cloud API.
        </p>
      </section>

      {/* Agent Monitor + Candidate Table — reused components with placeholder */}
      <div className="grid grid-cols-1 lg:grid-cols-[300px_1fr] gap-4 items-start">
        <AgentMonitor agents={SILO_A_AGENTS} iteration={0} executionMode="full" />
        <PlaceholderState message="Pipeline not started — candidates will appear here">
          <CandidateTable candidates={EMPTY_CANDIDATES} />
        </PlaceholderState>
      </div>

      {/* QC Gates + Convergence — reused with placeholder */}
      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        <PlaceholderState message="QC gates pending pipeline execution">
          <QCGateChart gates={EMPTY_QC} />
        </PlaceholderState>
        <PlaceholderState message="Convergence data pending">
          <ConvergenceGraph data={EMPTY_CONVERGENCE} />
        </PlaceholderState>
      </div>
    </div>
  )
}
