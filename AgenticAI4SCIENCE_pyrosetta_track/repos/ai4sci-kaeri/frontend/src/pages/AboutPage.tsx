import { useState } from 'react'
import { FlaskConical, Dna, Bot, Activity, BarChart3, Shield, Microscope, Atom, Cpu, GitBranch, Layers, Beaker, ChevronDown, ChevronUp, Mail } from 'lucide-react'

interface FeatureDetail {
  icon: typeof FlaskConical
  title: string
  color: string
  desc: string
  details: string[]
  formulas?: string[]
  refs?: string[]
}

const FEATURES: FeatureDetail[] = [
  {
    icon: Dna,
    title: 'Dual-Silo Pipeline Architecture',
    color: 'text-cyan-400 bg-cyan-500/15 border-cyan-500/30',
    desc: 'Two independent computational strategies target SSTR2: Silo B uses SST-14 guided mutation with local PyRosetta, while Silo A employs de novo backbone design through 8 NVIDIA NIM APIs.',
    details: [
      'Silo B (pyrosetta_flow): SST-14 native peptide (AGCKNFFWKTFTSC) as seed sequence. Guided mutation at 12 mutable positions (excluding Cys3/Cys13 disulfide anchor). FlexPepDock refinement with ddG scoring. Fully operational, local-only execution.',
      'Silo A (AG_src/pipeline): De novo backbone generation via RFdiffusion, inverse folding via ProteinMPNN, fast QC via ESMFold, docking via DiffDock/Boltz-2, selectivity screening against SSTR1/3/4/5 off-targets. Requires NVIDIA NIM API access.',
      'Cross-silo validation: When both silos independently converge on the same binding motif, confidence is dramatically higher than either alone. This is the key advantage of the dual approach.',
      'Error isolation: Each silo runs as an independent subprocess (ProcessManager). A crash in Silo A never affects Silo B, and vice versa.',
    ],
    refs: [
      'Lamberts et al. (1996) — Somatostatin receptor subtypes and disease. Eur J Clin Invest 26(6):435-459',
      'Reubi et al. (2001) — Somatostatin receptors in human tumors. J Steroid Biochem Mol Biol 76(1-5):25-35',
    ],
  },
  {
    icon: Bot,
    title: '5-Agent Agentic System',
    color: 'text-blue-400 bg-blue-500/15 border-blue-500/30',
    desc: 'Planner, Critic, Reporter (LLM), QC & Ranker, Diversity Manager (Code). LLM agents use Ollama (qwen3:8b default).',
    details: [
      'Planner Agent (LLM): Generates scientific hypotheses for each iteration. Outputs focus_positions (which residues to mutate) and suggested_mutations (specific amino acid substitutions). Uses structured JSON output parsing.',
      'Scientist Critic Agent (LLM): Analyzes iteration results and proposes max 2 parameter changes per cycle. Evaluates ddG trends, identifies failure patterns, and suggests strategic adjustments (e.g., shift focus positions, adjust mutation aggressiveness).',
      'Reporter Agent (LLM): Documents each iteration in lab notebook format. Generates human-readable summaries of hypotheses, results, and proposed next steps.',
      'QC & Ranker Agent (Code): Applies multi-gate quality control (ddG threshold, clash score limit). Ranks surviving candidates by composite score. Deterministic, no LLM involved.',
      'Diversity Manager Agent (Code): Enforces structural diversity via FoldMason alignment. Prevents convergence to a single motif family. Active only in Silo A (Silo B uses sequence-level dedup instead).',
    ],
    refs: [
      'Lu et al. (2024) — The AI Scientist: Towards Fully Automated Open-Ended Scientific Discovery. arXiv:2408.06292',
    ],
  },
  {
    icon: Activity,
    title: 'FlexPepDock Refinement',
    color: 'text-green-400 bg-green-500/15 border-green-500/30',
    desc: 'PyRosetta FlexPepDock high-resolution refinement with ddG scoring. Stochastic Monte Carlo introduces variance addressed by multi-trial validation.',
    details: [
      'FlexPepDock ab-initio protocol: Full-atom refinement of peptide-protein complexes. Uses Monte Carlo minimization with backbone and side-chain flexibility. The stochastic nature means each run produces slightly different results.',
      'Binding energy calculation: ddG = Score(complex) - Score(receptor_alone) - Score(peptide_alone). More negative ddG indicates stronger binding. Typical therapeutic peptide range: -8 to -15 kcal/mol.',
      'Observed variance: Standard deviation of 3.5-15.0 kcal/mol per candidate across 10 independent trials. This variance is inherent to the Monte Carlo sampling and is not a bug.',
      'Parallel execution: ThreadPoolExecutor with configurable max_parallel_workers (default: 4). Each FlexPepDock refinement runs as a subprocess with timeout protection (default: 300s).',
    ],
    formulas: [
      'ddG = E_complex - E_receptor - E_peptide',
      'E_total = E_vdw + E_hbond + E_elec + E_solvation + E_entropy',
      'Variance: sigma = sqrt(1/N * sum((x_i - x_mean)^2))',
    ],
    refs: [
      'Raveh et al. (2011) — Sub-angstrom modeling of complexes between flexible peptides and globular proteins. Proteins 78(9):2029-2040',
      'London et al. (2011) — Rosetta FlexPepDock web server. Nucleic Acids Res 39:W249-W253',
    ],
  },
  {
    icon: Beaker,
    title: 'Multi-Trial Validation',
    color: 'text-amber-400 bg-amber-500/15 border-amber-500/30',
    desc: '2-stage strategy: fast 1-trial screening followed by configurable N-trial validation (3/5/10 trials). Top-3 mean aggregation with early stopping.',
    details: [
      'Stage 1 — Screening: Single FlexPepDock trial per candidate. Fast (~2 min/candidate). Used to eliminate clearly unfavorable candidates via QC gates (ddG, clash score).',
      'Stage 2 — Validation: N independent FlexPepDock trials for final selected candidates. Each trial uses different random seed. Results aggregated via top-3 mean (discard outliers, average 3 best ddG values).',
      'Early stopping: After 5 trials, if coefficient of variation (CV) drops below threshold (default: 0.15), remaining trials are skipped. Saves ~50% compute on well-converged candidates.',
      'Catastrophic failure filtering: Trials producing ddG > 0 (physically unreasonable repulsion) are excluded from aggregation. These represent failed MC sampling, not real binding predictions.',
      'Paper-quality protocol: 10 trials per candidate, top-3 mean of N=10, reported with standard deviation. Expected overhead: ~30 minutes for 5 final candidates.',
    ],
    formulas: [
      'top3_mean = mean(sorted(ddG_trials)[:3])',
      'CV = stdev(ddG_trials) / |mean(ddG_trials)|',
      'Early stop condition: CV < 0.15 AND n_trials >= 5',
    ],
  },
  {
    icon: BarChart3,
    title: 'QC Gate System',
    color: 'text-purple-400 bg-purple-500/15 border-purple-500/30',
    desc: 'Multi-gate quality control pipeline. Candidates must pass all gates to advance. Real-time visualization of pass/fail ratios.',
    details: [
      'Gate 1 — ddG Threshold: ddG < rosetta_ddg_max (default: -5.0 kcal/mol). Filters candidates with insufficient binding affinity. Adjustable per experiment.',
      'Gate 2 — Clash Score: clash_score < rosetta_clash_max (default: 10 REU). Detects steric clashes between peptide and receptor atoms. High clash indicates physically unrealistic poses.',
      'Gate 3 — Structural Integrity: Verified via Cys3-Cys14 disulfide bond distance (< 2.5 A) and backbone RMSD to reference (< 5.0 A). Ensures structural validity of the refined complex.',
      'Silo A additional gates: pLDDT gate (ESMFold confidence > 70), docking score gate (DiffDock), selectivity margin gate (SSTR2 vs off-targets).',
      'Fail reasons are tracked per candidate and displayed in the dashboard CandidateTable for debugging.',
    ],
    formulas: [
      'PASS = (ddG < ddG_max) AND (clash < clash_max)',
      'pass_rate = n_passed / n_total',
    ],
  },
  {
    icon: Shield,
    title: 'Pharmacological Validation',
    color: 'text-rose-400 bg-rose-500/15 border-rose-500/30',
    desc: '13 literature-based property calculations plus 5 structural rules. No subjective weights — pure physicochemical values only.',
    details: [
      'Hydropathy (GRAVY): Grand Average of Hydropathy using Kyte-Doolittle scale. GRAVY = sum(H_i) / N. Negative = hydrophilic (good for injectable peptides).',
      'Boman Index: Protein-protein interaction potential. BI = sum(S_i) / N. Values > 2.48 indicate strong protein binding tendency.',
      'Instability Index: Dipeptide-based stability predictor. II = (10/N) * sum(DIWV[x_i][x_{i+1}]). Stable if II < 40.',
      'Hydrophobic Moment: Amphipathicity measure. mu_H = sqrt((sum(H_i*sin(i*delta))^2 + (sum(H_i*cos(i*delta))^2)) / N. High mu_H = good membrane interaction.',
      'Wimley-White Interface Scale: Membrane interface partitioning free energy. Predicts membrane-active regions.',
      'Structural Rules (PASS/FAIL): (1) FWKT motif conservation at pos 7-10, (2) K9-D122 salt bridge distance < 4.0 A, (3) Cys3-Cys14 disulfide bond intact, (4) Phe6-Phe11 aromatic stacking, (5) N-terminal chelator accessibility (DOTA/NOTA conjugation site).',
    ],
    formulas: [
      'GRAVY = (1/N) * sum(H_i), H_i from Kyte-Doolittle scale',
      'Boman Index = (1/N) * sum(S_i), S_i from Radzicka-Wolfenden scale',
      'Instability Index = (10/N) * sum(DIWV[x_i][x_{i+1}])',
      'mu_H = sqrt(A^2 + B^2) / N, where A = sum(H_i*sin(i*delta)), B = sum(H_i*cos(i*delta))',
      'Net Charge = sum(+1 for K,R at pH 7) + sum(-1 for D,E at pH 7)',
    ],
    refs: [
      'Kyte & Doolittle (1982) — A simple method for displaying the hydropathic character of a protein. J Mol Biol 157(1):105-132',
      'Boman (2003) — Antibacterial peptides: basic facts and emerging concepts. J Intern Med 254(3):197-215',
      'Guruprasad et al. (1990) — Correlation between stability of a protein and its dipeptide composition. Protein Eng 4(2):155-161',
      'Eisenberg et al. (1982) — The hydrophobic moment detects periodicity in protein hydrophobicity. PNAS 81:140-144',
      'Wimley & White (1996) — Experimentally determined hydrophobicity scale for proteins at membrane interfaces. Nat Struct Biol 3:842-848',
    ],
  },
  {
    icon: Microscope,
    title: 'Convergence Detection',
    color: 'text-teal-400 bg-teal-500/15 border-teal-500/30',
    desc: 'Statistical convergence using Mann-Whitney U test (no scipy dependency). Monitors ddG plateau across iterations.',
    details: [
      'Mann-Whitney U test: Non-parametric test comparing ddG distributions of consecutive iteration windows. Tests H0: "the two windows have the same ddG distribution" vs H1: "the later window is significantly different".',
      'Window-based comparison: Compares a sliding window of W iterations (default: 3). If the U-test fails to reject H0 (p > significance), the pipeline has converged.',
      'Custom implementation: Pure Python Mann-Whitney U without scipy dependency. Uses normal approximation for n > 20, exact computation for small samples.',
      'Additional CV check: Coefficient of variation of the best ddG across the window. If CV < 0.05, convergence is declared regardless of U-test result.',
      'Early termination: Pipeline stops iterating when convergence is detected, saving compute. The remaining iteration budget is reported but not consumed.',
    ],
    formulas: [
      'U = n1*n2 + n1*(n1+1)/2 - R1',
      'z = (U - n1*n2/2) / sqrt(n1*n2*(n1+n2+1)/12)',
      'Converged if p > alpha (default alpha = 0.05)',
      'CV = stdev(best_ddG_per_iter) / |mean(best_ddG_per_iter)|',
    ],
    refs: [
      'Mann & Whitney (1947) — On a Test of Whether one of Two Random Variables is Stochastically Larger than the Other. Ann Math Stat 18(1):50-60',
    ],
  },
  {
    icon: GitBranch,
    title: 'Thompson Sampling Bandit',
    color: 'text-violet-400 bg-violet-500/15 border-violet-500/30',
    desc: 'Data-driven mutation position selection. Learns which positions yield better ddG improvements using Beta distribution posteriors.',
    details: [
      'Multi-armed bandit formulation: Each mutable position (12 positions in SST-14) is an "arm". Pulling an arm = mutating that position. Reward = ddG improvement vs parent.',
      'Thompson Sampling: For each position, maintain Beta(alpha, beta) posterior. Sample from each posterior, select top-K positions with highest sampled values. Balances exploration (try under-sampled positions) vs exploitation (focus on known-good positions).',
      'Update rule: After each candidate is scored, update the selected positions. If ddG improved: alpha += 1 (success). If ddG worsened: beta += 1 (failure).',
      'Focus positions: bandit_n_focus (default: 3) positions are selected per iteration via Thompson Sampling. The Planner agent receives these as suggested focus areas.',
      'Prior: Uniform prior Beta(1, 1) for all positions. After ~20 candidates, the posterior reliably identifies productive mutation sites.',
    ],
    formulas: [
      'Prior: Beta(alpha=1, beta=1) for each position',
      'Sampling: theta_i ~ Beta(alpha_i, beta_i) for i in positions',
      'Select: top_K = argsort(theta)[-K:]',
      'Update (success): alpha_i += 1',
      'Update (failure): beta_i += 1',
      'E[theta_i] = alpha_i / (alpha_i + beta_i)',
    ],
    refs: [
      'Thompson (1933) — On the Likelihood that One Unknown Probability Exceeds Another. Biometrika 25(3-4):285-294',
      'Chapelle & Li (2011) — An Empirical Evaluation of Thompson Sampling. NeurIPS 2011',
    ],
  },
  {
    icon: Layers,
    title: 'Cross-Run Deduplication',
    color: 'text-emerald-400 bg-emerald-500/15 border-emerald-500/30',
    desc: 'Sequences from prior runs are tracked via JSONL experiment log. Automatic skip of previously tested sequences.',
    details: [
      'JSONL experiment log: Each candidate result is appended to experiment_log.jsonl with sequence, ddG, run_id, timestamp. Append-only format ensures no data loss.',
      'Dedup mechanism: At mutation generation time, the adapter checks new sequences against a seen_sequences set loaded from the JSONL log. Duplicates are rejected and re-generated.',
      'Max retry: max_dedup_trials (default: 50) attempts before accepting a duplicate. This prevents infinite loops when the sequence space is nearly exhausted.',
      'Cross-run benefit: A 5-iteration run testing 40 candidates (8/iter) populates the dedup set. The next run automatically avoids those 40 sequences, ensuring fresh exploration.',
    ],
  },
  {
    icon: Atom,
    title: 'Radiopharmaceutical Context',
    color: 'text-orange-400 bg-orange-500/15 border-orange-500/30',
    desc: 'SSTR2-targeting peptides for radiopharmaceutical applications: 68Ga PET imaging, 177Lu/225Ac PRRT therapy.',
    details: [
      'Theranostic approach: Same peptide vector conjugated with diagnostic (68Ga, PET) or therapeutic (177Lu beta, 225Ac alpha) radionuclides via chelator (DOTA/NOTA).',
      'SSTR2 target: Somatostatin receptor type 2, overexpressed in neuroendocrine tumors (NETs), small cell lung cancer, and other malignancies. UniProt P30874, 369aa GPCR.',
      'Clinical precedent: 68Ga-DOTATATE (Netspot) for PET imaging, 177Lu-DOTATATE (Lutathera) for PRRT. Both FDA-approved, based on octreotide SST analog.',
      'Design constraints for PRRT: (1) N-terminal chelator accessibility for DOTA conjugation, (2) Metabolic stability (protease resistance), (3) Renal clearance profile (nephrotoxicity risk), (4) SSTR2 selectivity over SSTR1/3/4/5.',
      'ADMET gate: Druglikeness scoring includes molecular weight, charge, hydrophobicity. Nephrotoxicity risk prediction based on cationic charge density and renal tubular reabsorption potential.',
    ],
    refs: [
      'Strosberg et al. (2017) — Phase 3 Trial of 177Lu-DOTATATE for Midgut Neuroendocrine Tumors. NEJM 376(2):125-135',
      'Reubi (2003) — Peptide receptors as molecular targets for cancer diagnosis and therapy. Endocrine Rev 24(4):389-427',
      'Bodei et al. (2015) — Peptide receptor radionuclide therapy with 177Lu-DOTATATE. Eur J Nucl Med 42(1):5-11',
    ],
  },
  {
    icon: Cpu,
    title: 'NVIDIA NIM APIs (Silo A)',
    color: 'text-lime-400 bg-lime-500/15 border-lime-500/30',
    desc: '8 NIM cloud APIs for the full 3-ARM pipeline. Hybrid local/cloud deployment strategy.',
    details: [
      'ESMFold: Fast protein structure prediction for QC. pLDDT confidence score as quality gate. ~8 GB VRAM for local deployment.',
      'RFdiffusion: De novo protein backbone generation conditioned on target binding site. Generates diverse binder scaffolds. ~24 GB VRAM (cloud recommended).',
      'ProteinMPNN: Inverse folding — designs amino acid sequences that fold into a given backbone structure. ~8 GB VRAM for local.',
      'DiffDock: Molecular docking via diffusion model. Predicts binding poses and confidence scores. ~16 GB VRAM.',
      'Boltz-2: Biomolecular structure prediction for complex assembly. Provides binding affinity estimates. ~24 GB VRAM (cloud recommended).',
      'OpenFold3: High-accuracy protein structure prediction. Used for receptor structure when no experimental PDB available. ~16 GB VRAM.',
      'ESM2: Protein language model embeddings. Used for sequence similarity and functional annotation. ~4 GB VRAM (lightweight, local recommended).',
      'MolMIM: Small molecule generation and optimization. Used for chelator-peptide linker design. ~8 GB VRAM.',
      'Hybrid deployment: ESMFold + ProteinMPNN + ESM2 local (~20 GB total, fits RTX 3090/4090). RFdiffusion, Boltz-2, DiffDock via NGC cloud API.',
    ],
    refs: [
      'Lin et al. (2023) — Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 379(6637):1123-1130',
      'Watson et al. (2023) — De novo design of protein structure and function with RFdiffusion. Nature 620:1089-1100',
      'Dauparas et al. (2022) — Robust deep learning–based protein sequence design using ProteinMPNN. Science 378(6615):49-56',
      'Corso et al. (2023) — DiffDock: Diffusion Steps, Twists, and Turns for Molecular Docking. ICLR 2023',
    ],
  },
  {
    icon: FlaskConical,
    title: 'Real-Time Dashboard',
    color: 'text-sky-400 bg-sky-500/15 border-sky-500/30',
    desc: 'Live monitoring via StatusEmitter with 2-second polling. Pipeline progress, agent status, candidate ranking, 3D structure viewer.',
    details: [
      'StatusEmitter: JSON file-based bridge between Python pipeline and React frontend. Uses fcntl.flock() for safe concurrent writes. File-based approach avoids WebSocket complexity while providing near-real-time updates.',
      'Polling: Frontend polls /api/status every 2 seconds. Minimal overhead (~1KB JSON per poll). AbortController cancels stale requests on new polls.',
      'Pipeline progress: Step-level status (pending/running/completed/failed) with duration tracking. Rosetta sub-step tracking (7 phases: prepare, mutate, refine, score, qc, critic, reporter).',
      'Candidate ranking: Sortable table with ddG, total score, clash score, final score. Color-coded PASS/FAIL/REF badges. Click-to-view 3D structure via Mol* viewer.',
      '3D Structure Viewer: Mol* (Molstar) v5.6.1 embedded viewer. Supports 4 presets: default, polymer-id, polymer-chain-instance, and empty. Loads PDB files from /api/structures/ endpoint.',
      'Run history: Archived runs stored as JSON snapshots. Browse past experiments, compare results. Archive includes PDB files for structural analysis.',
      'Convergence graph: Real-time best-ddG per iteration chart. Visual convergence indicator (plateau detection highlighted).',
    ],
  },
]

export function AboutPage() {
  const [expandAll, setExpandAll] = useState(false)

  return (
    <div className="space-y-4">
      {/* Hero */}
      <section className="card border border-slate-800/80">
        <div className="text-center py-4">
          <div className="w-14 h-14 rounded-2xl bg-gradient-to-br from-blue-500 via-cyan-400 to-teal-400 flex items-center justify-center shadow-lg shadow-blue-500/20 mx-auto mb-4">
            <FlaskConical className="w-7 h-7 text-white" />
          </div>
          <h1 className="text-lg font-bold text-slate-100 mb-1">
            AI-Scientist: SSTR2 Peptide Binder Design Pipeline
          </h1>
          <p className="text-sm text-slate-400 max-w-2xl mx-auto">
            Agentic multi-step optimization system for designing SSTR2-targeting peptide binders
            for radiopharmaceutical applications. Built with a 5-agent AI Co-Scientist architecture
            and dual-silo computational strategy.
          </p>
          <div className="flex items-center justify-center gap-4 mt-4 text-[10px] text-slate-400">
            <span>AI4SCI KAERI</span>
            <span className="text-slate-600">&middot;</span>
            <span>Target: SSTR2 (UniProt P30874)</span>
            <span className="text-slate-600">&middot;</span>
            <span>Reference: SST-14 (AGCKNFFWKTFTSC)</span>
          </div>
        </div>
      </section>

      {/* Feature Grid */}
      <section className="card border border-slate-800/80">
        <div className="flex items-center justify-between mb-4">
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            System Features
          </h2>
          <button
            onClick={() => setExpandAll(prev => !prev)}
            className="text-[10px] bg-slate-800 text-slate-300 border border-slate-700 px-2 py-0.5 rounded-full hover:border-slate-500 transition-colors"
          >
            {expandAll ? 'Collapse All' : 'Expand All'}
          </button>
        </div>
        <div className="grid grid-cols-1 md:grid-cols-2 gap-3">
          {FEATURES.map(feat => (
            <FeatureCardControlled key={feat.title} feat={feat} forceExpand={expandAll} />
          ))}
        </div>
      </section>

      {/* Architecture Overview */}
      <section className="card border border-slate-800/80">
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-3">
          Architecture Overview
        </h2>
        <pre className="text-[10px] text-slate-400 font-mono leading-relaxed overflow-x-auto bg-slate-800/50 rounded-lg p-4">
{`┌──────────────────────────────────────────────────────────────┐
│                  SSTR2 AI Co-Scientist System                  │
├───────────────────────────┬──────────────────────────────────┤
│  Silo A: 3-ARM Pipeline   │  Silo B: Mutation Simulation      │
│  (AG_src/pipeline)         │  (pyrosetta_flow)                 │
│                            │                                    │
│  De novo backbone design   │  SST-14 guided mutation            │
│  8 NVIDIA NIM APIs         │  Local PyRosetta only              │
│  10-step pipeline          │  2-step: mutate → dock             │
├───────────────────────────┴──────────────────────────────────┤
│                     Shared Components                          │
│  Agents: Planner, Critic, Reporter, QC&Ranker, DiversityMgr   │
│  LLM: Ollama (qwen3:8b) · FlexPepDock · StatusEmitter         │
│  Backend: FastAPI · Frontend: React/Vite + Mol*                │
└──────────────────────────────────────────────────────────────┘`}
        </pre>
      </section>

      {/* Tech Stack */}
      <section className="card border border-slate-800/80">
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-3">
          Technology Stack
        </h2>
        <div className="grid grid-cols-2 md:grid-cols-4 gap-2">
          {[
            { label: 'Frontend', items: ['React 19', 'Vite 7', 'TypeScript', 'Tailwind CSS', 'Mol* 5.6.1', 'Lucide Icons', 'react-router v6'] },
            { label: 'Backend', items: ['FastAPI', 'Python 3.12', 'PyRosetta', 'Ollama LLM', 'StatusEmitter', 'fcntl.flock'] },
            { label: 'Computation', items: ['FlexPepDock', 'FoldMason', 'PyMOL', 'Thompson Sampling', 'Mann-Whitney U', 'Multi-trial validation'] },
            { label: 'NIM APIs', items: ['ESMFold', 'RFdiffusion', 'ProteinMPNN', 'DiffDock', 'Boltz-2', 'OpenFold3', 'ESM2', 'MolMIM'] },
          ].map(group => (
            <div key={group.label} className="bg-slate-800/40 rounded-lg p-2.5 border border-slate-700/40">
              <h4 className="text-[10px] font-semibold text-slate-300 uppercase tracking-wider mb-1.5">{group.label}</h4>
              <div className="space-y-0.5">
                {group.items.map(item => (
                  <p key={item} className="text-[10px] text-slate-400">{item}</p>
                ))}
              </div>
            </div>
          ))}
        </div>
      </section>

      {/* Contact */}
      <section className="card border border-slate-800/80">
        <div className="flex items-center justify-center gap-3 py-2">
          <Mail className="w-4 h-4 text-slate-400" />
          <div className="text-center">
            <p className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold mb-0.5">Contact</p>
            <a
              href="mailto:dongjukim.dev@gmail.com"
              className="text-xs text-cyan-400 hover:text-cyan-300 transition-colors font-mono"
            >
              dongjukim.dev@gmail.com
            </a>
          </div>
        </div>
      </section>
    </div>
  )
}

/** FeatureCard with external expand control */
function FeatureCardControlled({ feat, forceExpand }: { feat: FeatureDetail; forceExpand: boolean }) {
  const [localExpand, setLocalExpand] = useState(false)
  const expanded = forceExpand || localExpand
  const Icon = feat.icon

  return (
    <div className="bg-slate-800/40 rounded-lg border border-slate-700/40 overflow-hidden">
      <div className="p-3">
        <div className="flex items-start gap-2.5">
          <div className={`w-8 h-8 rounded-lg flex items-center justify-center flex-shrink-0 border ${feat.color}`}>
            <Icon className="w-4 h-4" />
          </div>
          <div className="min-w-0 flex-1">
            <h3 className="text-xs font-semibold text-slate-200 mb-1">{feat.title}</h3>
            <p className="text-[10px] text-slate-400 leading-relaxed">{feat.desc}</p>
          </div>
        </div>
        {!forceExpand && (
          <button
            onClick={() => setLocalExpand(prev => !prev)}
            className="flex items-center gap-1 mt-2 text-[10px] text-slate-400 hover:text-slate-300 transition-colors"
          >
            {localExpand ? <ChevronUp className="w-3 h-3" /> : <ChevronDown className="w-3 h-3" />}
            {localExpand ? 'Hide details' : 'Show details'}
          </button>
        )}
      </div>

      {expanded && (
        <div className="border-t border-slate-700/40 px-3 py-3 space-y-3 bg-slate-900/30">
          <div className="space-y-1.5">
            {feat.details.map((d, i) => (
              <div key={i} className="flex gap-2 text-[10px] text-slate-300 leading-relaxed">
                <span className="text-slate-600 flex-shrink-0 mt-0.5">-</span>
                <span>{d}</span>
              </div>
            ))}
          </div>

          {feat.formulas && feat.formulas.length > 0 && (
            <div>
              <h4 className="text-[10px] font-semibold text-slate-400 uppercase tracking-wider mb-1.5">Formulas</h4>
              <div className="bg-slate-800/80 rounded-lg p-2.5 space-y-1">
                {feat.formulas.map((f, i) => (
                  <p key={i} className="text-[10px] font-mono text-cyan-300/80">{f}</p>
                ))}
              </div>
            </div>
          )}

          {feat.refs && feat.refs.length > 0 && (
            <div>
              <h4 className="text-[10px] font-semibold text-slate-400 uppercase tracking-wider mb-1.5">References</h4>
              <div className="space-y-1">
                {feat.refs.map((r, i) => (
                  <p key={i} className="text-[10px] text-slate-400 leading-relaxed pl-3 border-l-2 border-slate-700">
                    [{i + 1}] {r}
                  </p>
                ))}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  )
}
