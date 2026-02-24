import type {
  PipelineStep,
  Agent,
  Candidate,
  QCGate,
  ConvergencePoint,
  RiskItem,
} from '../types'
import { generateSequence, randomInRange } from '../lib/utils'

// ─── Pipeline Steps ───────────────────────────────────────────────────────────
export const PIPELINE_STEPS: PipelineStep[] = [
  { id: 'step01', label: 'Receptor Prep', shortLabel: 'Step01', status: 'completed', duration: '12s' },
  { id: 'step02', label: 'RFdiffusion', shortLabel: 'Step02', status: 'completed', duration: '34m' },
  { id: 'step03', label: 'ProteinMPNN', shortLabel: 'Step03', status: 'completed', duration: '8m' },
  { id: 'step03b', label: 'BLOSUM Mutation', shortLabel: 'Step03b', status: 'completed', duration: '2s' },
  { id: 'step03b_qc', label: 'Stability QC', shortLabel: 'Step03b-QC', status: 'completed', duration: '1s' },
  { id: 'step04', label: 'ESMFold QC', shortLabel: 'Step04', status: 'running', duration: undefined },
  { id: 'step05', label: 'DiffDock', shortLabel: 'Step05', status: 'pending', duration: undefined },
  { id: 'step06', label: 'PyRosetta', shortLabel: 'Step06', status: 'pending', duration: undefined },
  { id: 'step05b', label: 'Selectivity', shortLabel: 'Step05b', status: 'pending', duration: undefined },
  { id: 'step07', label: 'Analysis', shortLabel: 'Step07', status: 'pending', duration: undefined },
  { id: 'step08', label: 'Stability', shortLabel: 'Step08', status: 'pending', duration: undefined },
  { id: 'step09', label: 'MolMIM', shortLabel: 'Step09', status: 'pending', duration: undefined },
]

export const CURRENT_ITERATION = 3
export const TOTAL_ITERATIONS = 5

// ─── Agents ───────────────────────────────────────────────────────────────────
export const AGENTS: Agent[] = [
  {
    id: 'planner',
    name: 'Planner',
    type: 'LLM',
    status: 'idle',
    lastMessage: 'Iteration 3 strategy finalized. Targeting SSTR2 binding loop.',
    taskCount: 12,
  },
  {
    id: 'builder',
    name: 'Builder',
    type: 'Code',
    status: 'active',
    lastMessage: 'Running ESMFold on 50 candidates... (23/50 complete)',
    taskCount: 47,
  },
  {
    id: 'qc-ranker',
    name: 'QC & Ranker',
    type: 'Code',
    status: 'idle',
    lastMessage: 'Gate1 passed: 38/50. Gate2 in queue.',
    taskCount: 9,
  },
  {
    id: 'diversity-mgr',
    name: 'DiversityMgr',
    type: 'Code',
    status: 'idle',
    lastMessage: 'Cluster analysis ready. 6 diverse clusters identified.',
    taskCount: 6,
  },
  {
    id: 'critic',
    name: 'Critic',
    type: 'LLM',
    status: 'idle',
    lastMessage: 'Iteration 2 review: ddG improvement +0.8 kcal/mol vs baseline.',
    taskCount: 4,
  },
  {
    id: 'reporter',
    name: 'Reporter',
    type: 'LLM',
    status: 'error',
    lastMessage: 'ERROR: Report generation failed — missing selectivity data.',
    taskCount: 2,
  },
]

// ─── Candidates ───────────────────────────────────────────────────────────────
function makeCandidates(): Candidate[] {
  const candidates: Candidate[] = []
  for (let i = 0; i < 50; i++) {
    const pLDDT = randomInRange(60, 95, 1)
    const dockScore = randomInRange(-12, -4, 2)
    const ddG = randomInRange(-9, -2, 2)
    const lDDT = randomInRange(0.55, 0.92, 3)
    const selectivity = randomInRange(-30, -5, 1)
    const finalScore = randomInRange(0.3, 0.95, 3)

    const gatePass =
      pLDDT >= 75 &&
      dockScore <= -7.5 &&
      ddG <= -5 &&
      selectivity <= -10.0

    let failReason: string | undefined
    if (!gatePass) {
      const reasons: string[] = []
      if (pLDDT < 75) reasons.push(`pLDDT ${pLDDT} < 75`)
      if (dockScore > -7.5) reasons.push(`Dock ${dockScore} > -7.5`)
      if (ddG > -5) reasons.push(`ddG ${ddG} > -5`)
      if (selectivity > -10.0) reasons.push(`Selectivity ${selectivity} > -10.0`)
      failReason = reasons.join('; ')
    }

    candidates.push({
      rank: i + 1,
      id: `SSTR2-P${String(i + 1).padStart(3, '0')}`,
      sequence: generateSequence(12 + Math.floor(Math.random() * 6)),
      pLDDT,
      dockScore,
      ddG,
      lDDT,
      selectivity,
      finalScore,
      result: gatePass ? 'PASS' : 'FAIL',
      failReason,
    })
  }
  return candidates
    .sort((a, b) => b.finalScore - a.finalScore)
    .map((c, idx) => ({ ...c, rank: idx + 1 }))
}

export const CANDIDATES: Candidate[] = makeCandidates()

// ─── QC Gates ─────────────────────────────────────────────────────────────────
export const QC_GATES: QCGate[] = [
  { name: 'Gate 1', criterion: 'pLDDT ≥ 75', passed: 38, failed: 12, total: 50 },
  { name: 'Gate 2', criterion: 'Top 20% Docking', passed: 28, failed: 10, total: 38 },
  { name: 'Gate 3', criterion: 'ddG ≤ -5', passed: 19, failed: 9, total: 28 },
  { name: 'Gate 4', criterion: 'Selectivity', passed: 14, failed: 5, total: 19 },
]

// ─── Convergence Data ─────────────────────────────────────────────────────────
export const CONVERGENCE_DATA: ConvergencePoint[] = [
  { iteration: 1, bestDdG: -5.2, topCandidates: 4, converged: false },
  { iteration: 2, bestDdG: -6.8, topCandidates: 7, converged: false },
  { iteration: 3, bestDdG: -7.9, topCandidates: 14, converged: false },
  { iteration: 4, bestDdG: -8.4, topCandidates: 18, converged: false },
  { iteration: 5, bestDdG: -8.6, topCandidates: 21, converged: true },
]

// ─── Risk Matrix ──────────────────────────────────────────────────────────────
export const RISK_ITEMS: RiskItem[] = [
  // P0 - Critical
  { id: 'r1', label: 'Off-target toxicity', probability: 'High', impact: 'Critical', priority: 'P0', description: 'Peptide binds non-SSTR2 receptors causing systemic effects' },
  { id: 'r2', label: 'Model hallucination', probability: 'Medium', impact: 'Critical', priority: 'P0', description: 'ESMFold/OpenFold generates physically impossible structures' },

  // P1 - Severe
  { id: 'r3', label: 'Low oral bioavailability', probability: 'High', impact: 'Severe', priority: 'P1', description: 'Peptide degraded in GI tract before absorption' },
  { id: 'r4', label: 'Pipeline divergence', probability: 'Medium', impact: 'Severe', priority: 'P1', description: 'Convergence criterion never met after 5 iterations' },
  { id: 'r5', label: 'Docking pose artifacts', probability: 'Medium', impact: 'Severe', priority: 'P1', description: 'DiffDock predicts non-physiological binding modes' },
  { id: 'r6', label: 'Protease instability', probability: 'High', impact: 'Severe', priority: 'P1', description: 'Peptide cleaved by serum proteases within minutes' },

  // P2 - Minor + High prob / Severe + Low prob
  { id: 'r7', label: 'Slow ESMFold runtime', probability: 'High', impact: 'Minor', priority: 'P2', description: 'Folding >2h per iteration exceeds time budget' },
  { id: 'r8', label: 'Low sequence diversity', probability: 'Medium', impact: 'Minor', priority: 'P2', description: 'Generator collapses to single motif family' },
  { id: 'r9', label: 'Selectivity data gap', probability: 'Low', impact: 'Severe', priority: 'P2', description: 'SSTR1/SSTR3 counter-screen data unavailable' },
  { id: 'r10', label: 'API rate limits', probability: 'Medium', impact: 'Minor', priority: 'P2', description: 'LLM API quota exceeded during critic cycle' },
  { id: 'r11', label: 'Force field inaccuracy', probability: 'Low', impact: 'Severe', priority: 'P2', description: 'PyRosetta ddG calculation systematic bias > 1 kcal/mol' },

  // P3 - Low risk
  { id: 'r12', label: 'Report formatting error', probability: 'Low', impact: 'Minor', priority: 'P3', description: 'Reporter agent output malformed JSON' },
  { id: 'r13', label: 'Version mismatch', probability: 'Low', impact: 'Minor', priority: 'P3', description: 'Docker image dependency version conflicts' },
  { id: 'r14', label: 'Log file overflow', probability: 'Medium', impact: 'Minor', priority: 'P3', description: 'Disk space consumed by verbose pipeline logs' },
  { id: 'r15', label: 'UI rendering lag', probability: 'Low', impact: 'Minor', priority: 'P3', description: 'Dashboard slow with 500+ candidates' },
]
