// ============================================================
// Mock Data for AI-Scientist SSTR2 Peptide Binder Dashboard
// ============================================================

const AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY';

function randomSeq(minLen: number, maxLen: number): string {
  const len = minLen + Math.floor(Math.random() * (maxLen - minLen + 1));
  return Array.from({ length: len }, () =>
    AMINO_ACIDS[Math.floor(Math.random() * AMINO_ACIDS.length)]
  ).join('');
}

function round2(v: number): number {
  return Math.round(v * 100) / 100;
}

// --------------------------------------------------
// 1. Pipeline Steps
// --------------------------------------------------
export type StepStatus = 'waiting' | 'running' | 'completed' | 'failed';

export interface PipelineStep {
  name: string;
  status: StepStatus;
}

export const pipelineSteps: PipelineStep[] = [
  { name: 'OpenFold3', status: 'completed' },
  { name: 'RFdiffusion', status: 'completed' },
  { name: 'ProteinMPNN', status: 'completed' },
  { name: 'ESMFold', status: 'completed' },
  { name: 'DiffDock', status: 'running' },
  { name: 'Selectivity', status: 'waiting' },
  { name: 'PyRosetta', status: 'waiting' },
  { name: 'Analysis', status: 'waiting' },
];

export const currentIteration = 3;

// --------------------------------------------------
// 2. Agent Monitor
// --------------------------------------------------
export type AgentType = 'LLM' | 'Code';
export type AgentStatus = 'idle' | 'active' | 'error';

export interface Agent {
  name: string;
  type: AgentType;
  status: AgentStatus;
  description: string;
}

export const agents: Agent[] = [
  { name: 'Planner', type: 'LLM', status: 'active', description: 'Strategy & iteration planning' },
  { name: 'Builder', type: 'Code', status: 'active', description: 'Pipeline execution & orchestration' },
  { name: 'QC & Ranker', type: 'Code', status: 'idle', description: 'Quality control & candidate scoring' },
  { name: 'DiversityMgr', type: 'Code', status: 'idle', description: 'Sequence diversity management' },
  { name: 'Critic', type: 'LLM', status: 'idle', description: 'Result evaluation & feedback' },
  { name: 'Reporter', type: 'LLM', status: 'error', description: 'Report generation & logging' },
];

// --------------------------------------------------
// 3. Candidate Peptides (50 entries)
// --------------------------------------------------
export interface Candidate {
  rank: number;
  id: string;
  sequence: string;
  pLDDT: number;
  dockScore: number;
  ddG: number;
  selectivity: number;
  finalScore: number;
  status: 'Pass' | 'Fail';
}

function generateCandidates(count: number): Candidate[] {
  const raw = Array.from({ length: count }, (_, i) => {
    const pLDDT = round2(50 + Math.random() * 48);
    const dockScore = round2(-12 + Math.random() * 10);
    const ddG = round2(-10 + Math.random() * 12);
    const selectivity = round2(0.2 + Math.random() * 0.8);
    const finalScore = round2(
      pLDDT * 0.25 + Math.abs(dockScore) * 5 + Math.abs(ddG) * 3 + selectivity * 20
    );
    const pass = pLDDT >= 75 && dockScore <= -5 && ddG <= -5 && selectivity >= 0.6;

    return {
      rank: 0,
      id: `PEP-${String(i + 1).padStart(3, '0')}`,
      sequence: randomSeq(10, 25),
      pLDDT,
      dockScore,
      ddG,
      selectivity,
      finalScore,
      status: pass ? ('Pass' as const) : ('Fail' as const),
    };
  });

  raw.sort((a, b) => b.finalScore - a.finalScore);
  return raw.map((c, i) => ({ ...c, rank: i + 1 }));
}

export const candidates: Candidate[] = generateCandidates(50);

// --------------------------------------------------
// 4. QC Gate Pass Rates
// --------------------------------------------------
export interface QCGate {
  gate: string;
  label: string;
  passRate: number;
}

export const qcGates: QCGate[] = [
  { gate: 'Gate 1', label: 'pLDDT >= 75', passRate: 72 },
  { gate: 'Gate 2', label: 'Top 20% Dock', passRate: 45 },
  { gate: 'Gate 3', label: 'ddG <= -5', passRate: 38 },
  { gate: 'Gate 4', label: 'Selectivity', passRate: 24 },
];

// --------------------------------------------------
// 5. Convergence Data (5 iterations)
// --------------------------------------------------
export interface ConvergencePoint {
  iteration: number;
  bestDdG: number;
}

export const convergenceData: ConvergencePoint[] = [
  { iteration: 1, bestDdG: -3.2 },
  { iteration: 2, bestDdG: -5.8 },
  { iteration: 3, bestDdG: -7.1 },
  { iteration: 4, bestDdG: -8.4 },
  { iteration: 5, bestDdG: -8.9 },
];

// --------------------------------------------------
// 6. Risk Matrix (15 items)
// --------------------------------------------------
export type RiskPriority = 'P0' | 'P1' | 'P2';

export interface RiskItem {
  id: number;
  label: string;
  probability: 'Low' | 'Medium' | 'High';
  impact: 'Low' | 'Medium' | 'High';
  priority: RiskPriority;
}

export const riskItems: RiskItem[] = [
  { id: 1, label: 'pLDDT < 70 cluster', probability: 'High', impact: 'High', priority: 'P0' },
  { id: 2, label: 'DiffDock timeout', probability: 'Medium', impact: 'High', priority: 'P0' },
  { id: 3, label: 'Sequence collapse', probability: 'High', impact: 'Medium', priority: 'P0' },
  { id: 4, label: 'GPU OOM', probability: 'Medium', impact: 'High', priority: 'P0' },
  { id: 5, label: 'Low diversity', probability: 'High', impact: 'Medium', priority: 'P1' },
  { id: 6, label: 'Scoring drift', probability: 'Medium', impact: 'Medium', priority: 'P1' },
  { id: 7, label: 'Dock false positive', probability: 'Medium', impact: 'Medium', priority: 'P1' },
  { id: 8, label: 'ESMFold misfold', probability: 'Low', impact: 'High', priority: 'P1' },
  { id: 9, label: 'SSTR1 cross-bind', probability: 'Medium', impact: 'Low', priority: 'P1' },
  { id: 10, label: 'Slow convergence', probability: 'Low', impact: 'Medium', priority: 'P2' },
  { id: 11, label: 'Data format error', probability: 'Low', impact: 'Low', priority: 'P2' },
  { id: 12, label: 'Cache invalidation', probability: 'Low', impact: 'Low', priority: 'P2' },
  { id: 13, label: 'Report gen failure', probability: 'Low', impact: 'Low', priority: 'P2' },
  { id: 14, label: 'Config mismatch', probability: 'Medium', impact: 'Low', priority: 'P2' },
  { id: 15, label: 'Logging overflow', probability: 'Low', impact: 'Low', priority: 'P2' },
];
