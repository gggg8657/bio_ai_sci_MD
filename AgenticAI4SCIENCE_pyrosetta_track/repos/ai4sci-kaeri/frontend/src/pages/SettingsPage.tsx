import { useState } from 'react'
import { Settings2, Play, Cpu, Key, Dna, FlaskConical, ArrowRight, ArrowLeftRight, Save, RotateCcw } from 'lucide-react'
import { cn } from '../lib/utils'

type ExecutionStrategy = 'silo_b_only' | 'silo_a_only' | 'parallel' | 'silo_b_then_a' | 'silo_a_then_b'

interface PipelineSettings {
  executionStrategy: ExecutionStrategy
  nimApiKey: string
  nimMode: 'auto' | 'local' | 'cloud'
  // Silo B
  siloBIterations: number
  siloBCandidates: number
  siloBTopK: number
  siloBLlmModel: string
  siloBValidationTrials: number
  // Silo A
  siloABackbones: number
  siloASeqPerBackbone: number
  siloAPlddt: number
  siloADockThreshold: number
}

const DEFAULT_SETTINGS: PipelineSettings = {
  executionStrategy: 'silo_b_only',
  nimApiKey: '',
  nimMode: 'auto',
  siloBIterations: 5,
  siloBCandidates: 8,
  siloBTopK: 5,
  siloBLlmModel: 'qwen3:8b',
  siloBValidationTrials: 1,
  siloABackbones: 10,
  siloASeqPerBackbone: 8,
  siloAPlddt: 70,
  siloADockThreshold: -8.0,
}

const EXECUTION_STRATEGIES: { value: ExecutionStrategy; label: string; icon: React.ReactNode; desc: string }[] = [
  {
    value: 'silo_b_only',
    label: 'Silo B Only',
    icon: <Dna className="w-4 h-4 text-cyan-400" />,
    desc: 'PyRosetta mutation pipeline only. No NIM API required. Fast local execution.',
  },
  {
    value: 'silo_a_only',
    label: 'Silo A Only',
    icon: <FlaskConical className="w-4 h-4 text-purple-400" />,
    desc: 'Full 3-ARM NIM pipeline only. Requires NGC API key. De novo backbone design.',
  },
  {
    value: 'parallel',
    label: 'Parallel (A + B)',
    icon: <ArrowLeftRight className="w-4 h-4 text-teal-400" />,
    desc: 'Both silos run simultaneously. Independent processes, shared StatusEmitter. Best for cross-silo validation.',
  },
  {
    value: 'silo_b_then_a',
    label: 'Silo B → Silo A',
    icon: <ArrowRight className="w-4 h-4 text-amber-400" />,
    desc: 'Run Silo B first, then feed top candidates to Silo A for NIM-based refinement.',
  },
  {
    value: 'silo_a_then_b',
    label: 'Silo A → Silo B',
    icon: <ArrowRight className="w-4 h-4 text-amber-400 rotate-180" />,
    desc: 'Run Silo A first (de novo design), then refine top hits with Silo B PyRosetta.',
  },
]

const NIM_SERVICES = [
  { name: 'ESMFold', vram: '~8 GB', localFeasible: true },
  { name: 'ProteinMPNN', vram: '~8 GB', localFeasible: true },
  { name: 'RFdiffusion', vram: '~24 GB', localFeasible: false },
  { name: 'DiffDock', vram: '~16 GB', localFeasible: false },
  { name: 'Boltz-2', vram: '~24 GB', localFeasible: false },
  { name: 'OpenFold3', vram: '~16 GB', localFeasible: false },
  { name: 'ESM2', vram: '~4 GB', localFeasible: true },
  { name: 'MolMIM', vram: '~8 GB', localFeasible: false },
]

const VALIDATION_PRESETS = [
  { value: 1,  label: 'Off' },
  { value: 3,  label: '3 Quick' },
  { value: 5,  label: '5 Std' },
  { value: 10, label: '10 Paper' },
]

export function SettingsPage() {
  const [settings, setSettings] = useState<PipelineSettings>(DEFAULT_SETTINGS)
  const [saveState, setSaveState] = useState<'idle' | 'saving' | 'saved' | 'error'>('idle')
  const [saveError, setSaveError] = useState<string | null>(null)

  const update = <K extends keyof PipelineSettings>(key: K, value: PipelineSettings[K]) => {
    setSettings(prev => ({ ...prev, [key]: value }))
    setSaveState('idle')
    setSaveError(null)
  }

  const toExecutionStrategy = (strategy: ExecutionStrategy): 'sequential' | 'parallel' => {
    if (strategy === 'parallel') return 'parallel'
    return 'sequential'
  }

  const handleSave = async () => {
    setSaveState('saving')
    setSaveError(null)
    try {
      const payload: Record<string, string | number> = {
        execution_strategy: toExecutionStrategy(settings.executionStrategy),
        max_iterations: settings.siloBIterations,
        n_candidates: settings.siloBCandidates,
        top_k: settings.siloBTopK,
        llm_model: settings.siloBLlmModel,
        validation_n_trials: settings.siloBValidationTrials,
      }

      if (settings.nimApiKey.trim()) {
        payload.nim_api_key = settings.nimApiKey.trim()
      }
      if (settings.nimMode === 'local' || settings.nimMode === 'cloud') {
        payload.nim_endpoint_mode = settings.nimMode
      }

      const res = await fetch('/api/settings', {
        method: 'PUT',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload),
      })

      if (!res.ok) {
        throw new Error(`HTTP ${res.status}`)
      }

      setSaveState('saved')
      setTimeout(() => setSaveState('idle'), 2000)
    } catch (err) {
      setSaveState('error')
      setSaveError(err instanceof Error ? err.message : 'Failed to save settings')
    }
  }

  const handleReset = () => {
    setSettings(DEFAULT_SETTINGS)
    setSaveState('idle')
    setSaveError(null)
  }

  const needsNimKey = settings.executionStrategy !== 'silo_b_only'

  return (
    <div className="space-y-4">
      {/* Header */}
      <section className="card border border-slate-800/80">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-3">
            <div className="w-8 h-8 rounded-lg bg-slate-700/50 border border-slate-600/50 flex items-center justify-center">
              <Settings2 className="w-4 h-4 text-slate-300" />
            </div>
            <div>
              <h2 className="text-sm font-bold text-slate-100">Pipeline Settings</h2>
              <p className="text-xs text-slate-400">Execution strategy, NIM API, and pipeline parameters</p>
            </div>
          </div>
          <div className="flex gap-2">
            <button
              onClick={handleReset}
              className="flex items-center gap-1 px-3 py-1.5 text-xs text-slate-400 border border-slate-700 rounded-lg hover:border-slate-500 transition-colors"
            >
              <RotateCcw className="w-3 h-3" />
              Reset
            </button>
            <button
              onClick={handleSave}
              disabled={saveState === 'saving'}
              className={cn(
                'flex items-center gap-1 px-3 py-1.5 text-xs font-semibold rounded-lg transition-all',
                saveState === 'saved'
                  ? 'bg-green-500/20 text-green-300 border border-green-500/40'
                  : saveState === 'error'
                    ? 'bg-red-500/20 text-red-300 border border-red-500/40'
                    : 'bg-cyan-500/20 text-cyan-300 border border-cyan-500/40 hover:bg-cyan-500/30',
                saveState === 'saving' && 'opacity-70 cursor-not-allowed'
              )}
            >
              <Save className="w-3 h-3" />
              {saveState === 'saving'
                ? 'Saving...'
                : saveState === 'saved'
                  ? 'Saved!'
                  : saveState === 'error'
                    ? 'Save failed'
                    : 'Save Settings'}
            </button>
          </div>
        </div>
        {saveError && (
          <p className="mt-2 text-[11px] text-red-300">Save error: {saveError}</p>
        )}
      </section>

      {/* Execution Strategy */}
      <section className="card border border-slate-800/80">
        <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-3">
          Execution Strategy
        </h3>
        <div className="grid grid-cols-1 md:grid-cols-2 lg:grid-cols-3 gap-2">
          {EXECUTION_STRATEGIES.map(strat => (
            <button
              key={strat.value}
              onClick={() => update('executionStrategy', strat.value)}
              className={cn(
                'flex items-start gap-2.5 p-3 rounded-lg border text-left transition-all',
                settings.executionStrategy === strat.value
                  ? 'bg-cyan-500/10 border-cyan-500/40'
                  : 'bg-slate-800/30 border-slate-700/50 hover:border-slate-600'
              )}
            >
              <div className="flex-shrink-0 mt-0.5">{strat.icon}</div>
              <div>
                <div className="flex items-center gap-2">
                  <span className="text-xs font-semibold text-slate-200">{strat.label}</span>
                  {settings.executionStrategy === strat.value && (
                    <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-cyan-500/20 text-cyan-300 border border-cyan-500/30">
                      selected
                    </span>
                  )}
                </div>
                <p className="text-[10px] text-slate-400 mt-0.5 leading-relaxed">{strat.desc}</p>
              </div>
            </button>
          ))}
        </div>
      </section>

      {/* NIM API Configuration */}
      {needsNimKey && (
        <section className="card border border-purple-500/20">
          <div className="flex items-center gap-2 mb-3">
            <Key className="w-4 h-4 text-purple-400" />
            <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
              NIM API Configuration
            </h3>
          </div>

          {/* API Key */}
          <div className="space-y-3">
            <div className="space-y-1">
              <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">NGC API Key</label>
              <input
                type="password"
                value={settings.nimApiKey}
                onChange={e => update('nimApiKey', e.target.value)}
                placeholder="nvapi-..."
                className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-3 py-2 text-slate-300 focus:border-purple-500 focus:outline-none placeholder:text-slate-600"
              />
              <p className="text-[10px] text-slate-400">Required for Silo A NIM API calls. Get your key from NGC catalog.</p>
            </div>

            {/* NIM Mode */}
            <div className="space-y-1">
              <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Endpoint Mode</label>
              <div className="flex gap-2">
                {(['auto', 'local', 'cloud'] as const).map(mode => (
                  <button
                    key={mode}
                    onClick={() => update('nimMode', mode)}
                    className={cn(
                      'px-3 py-1.5 rounded-lg text-xs font-medium border transition-all',
                      settings.nimMode === mode
                        ? 'bg-purple-500/20 text-purple-300 border-purple-500/40'
                        : 'bg-slate-800 text-slate-400 border-slate-700 hover:border-slate-600'
                    )}
                  >
                    {mode === 'auto' ? 'Auto-detect' : mode === 'local' ? 'Local Only' : 'Cloud Only'}
                  </button>
                ))}
              </div>
              <p className="text-[10px] text-slate-400">
                Auto: check for local Docker containers first, fallback to cloud. Local: GPU required (~20GB VRAM min).
              </p>
            </div>

            {/* NIM Service Status */}
            <div className="overflow-x-auto">
              <table className="w-full text-xs">
                <thead>
                  <tr className="text-slate-400 text-left border-b border-slate-800">
                    <th className="pb-2 font-semibold">Service</th>
                    <th className="pb-2 font-semibold">VRAM</th>
                    <th className="pb-2 font-semibold">Local Deploy</th>
                    <th className="pb-2 font-semibold">Status</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-800/50">
                  {NIM_SERVICES.map(svc => (
                    <tr key={svc.name}>
                      <td className="py-1.5">
                        <div className="flex items-center gap-1.5">
                          <Cpu className="w-3 h-3 text-purple-400" />
                          <span className="text-slate-200">{svc.name}</span>
                        </div>
                      </td>
                      <td className="py-1.5 text-slate-400 font-mono">{svc.vram}</td>
                      <td className="py-1.5">
                        <span className={`text-[10px] px-1.5 py-0.5 rounded-full border ${
                          svc.localFeasible
                            ? 'bg-green-500/15 text-green-300 border-green-500/30'
                            : 'bg-slate-700/60 text-slate-400 border-slate-600/40'
                        }`}>
                          {svc.localFeasible ? 'feasible' : 'cloud only'}
                        </span>
                      </td>
                      <td className="py-1.5">
                        <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-slate-700/60 text-slate-400 border border-slate-600/40">
                          {settings.nimApiKey ? 'ready' : 'no key'}
                        </span>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </section>
      )}

      {/* Silo B Parameters */}
      <section className="card border border-cyan-500/20">
        <div className="flex items-center gap-2 mb-3">
          <Dna className="w-4 h-4 text-cyan-400" />
          <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Silo B: PyRosetta Parameters
          </h3>
          {settings.executionStrategy === 'silo_a_only' && (
            <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-slate-700/60 text-slate-400 border border-slate-600/40">
              disabled in current strategy
            </span>
          )}
        </div>
        <div className={cn(
          'grid grid-cols-2 md:grid-cols-3 lg:grid-cols-5 gap-4',
          settings.executionStrategy === 'silo_a_only' && 'opacity-40 pointer-events-none'
        )}>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Iterations</label>
            <input
              type="number" min={1} max={999}
              value={settings.siloBIterations}
              onChange={e => update('siloBIterations', Math.max(1, Number(e.target.value) || 1))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-cyan-300 focus:border-cyan-500 focus:outline-none text-center"
            />
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Candidates/iter</label>
            <input
              type="number" min={2} max={32}
              value={settings.siloBCandidates}
              onChange={e => update('siloBCandidates', Math.max(2, Number(e.target.value) || 8))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-cyan-300 focus:border-cyan-500 focus:outline-none text-center"
            />
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Top-K</label>
            <input
              type="number" min={1} max={20}
              value={settings.siloBTopK}
              onChange={e => update('siloBTopK', Math.max(1, Number(e.target.value) || 5))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-cyan-300 focus:border-cyan-500 focus:outline-none text-center"
            />
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">LLM Model</label>
            <input
              type="text"
              value={settings.siloBLlmModel}
              onChange={e => update('siloBLlmModel', e.target.value)}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-cyan-300 focus:border-cyan-500 focus:outline-none"
            />
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Validation Trials</label>
            <div className="flex gap-1">
              {VALIDATION_PRESETS.map(p => (
                <button
                  key={p.value}
                  onClick={() => update('siloBValidationTrials', p.value)}
                  className={cn(
                    'flex-1 py-1.5 rounded text-[10px] font-medium border transition-all',
                    settings.siloBValidationTrials === p.value
                      ? 'bg-cyan-500/20 text-cyan-300 border-cyan-500/40'
                      : 'bg-slate-800 text-slate-400 border-slate-700 hover:border-slate-600'
                  )}
                >
                  {p.label}
                </button>
              ))}
            </div>
          </div>
        </div>
      </section>

      {/* Silo A Parameters */}
      <section className="card border border-purple-500/20">
        <div className="flex items-center gap-2 mb-3">
          <FlaskConical className="w-4 h-4 text-purple-400" />
          <h3 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Silo A: 3-ARM NIM Parameters
          </h3>
          {settings.executionStrategy === 'silo_b_only' && (
            <span className="text-[10px] px-1.5 py-0.5 rounded-full bg-slate-700/60 text-slate-400 border border-slate-600/40">
              disabled in current strategy
            </span>
          )}
        </div>
        <div className={cn(
          'grid grid-cols-2 md:grid-cols-4 gap-4',
          settings.executionStrategy === 'silo_b_only' && 'opacity-40 pointer-events-none'
        )}>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Backbones</label>
            <input
              type="number" min={1} max={100}
              value={settings.siloABackbones}
              onChange={e => update('siloABackbones', Math.max(1, Number(e.target.value) || 10))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-purple-300 focus:border-purple-500 focus:outline-none text-center"
            />
            <p className="text-[10px] text-slate-400">RFdiffusion backbone count</p>
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Seq/Backbone</label>
            <input
              type="number" min={1} max={32}
              value={settings.siloASeqPerBackbone}
              onChange={e => update('siloASeqPerBackbone', Math.max(1, Number(e.target.value) || 8))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-purple-300 focus:border-purple-500 focus:outline-none text-center"
            />
            <p className="text-[10px] text-slate-400">ProteinMPNN designs per backbone</p>
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">pLDDT Gate</label>
            <input
              type="number" min={50} max={95}
              value={settings.siloAPlddt}
              onChange={e => update('siloAPlddt', Math.max(50, Number(e.target.value) || 70))}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-purple-300 focus:border-purple-500 focus:outline-none text-center"
            />
            <p className="text-[10px] text-slate-400">ESMFold confidence threshold</p>
          </div>
          <div className="space-y-1">
            <label className="text-[10px] text-slate-400 uppercase tracking-wider font-semibold">Dock Threshold</label>
            <input
              type="number" step={0.5}
              value={settings.siloADockThreshold}
              onChange={e => update('siloADockThreshold', Number(e.target.value) || -8.0)}
              className="w-full text-xs font-mono bg-slate-800 border border-slate-700 rounded-lg px-2 py-1.5 text-purple-300 focus:border-purple-500 focus:outline-none text-center"
            />
            <p className="text-[10px] text-slate-400">DiffDock score cutoff</p>
          </div>
        </div>
      </section>

      {/* Run Pipeline */}
      <section className="card border border-slate-800/80">
        <div className="flex items-center justify-between">
          <div>
            <h3 className="text-sm font-semibold text-slate-200">Run Pipeline</h3>
            <p className="text-xs text-slate-400 mt-0.5">
              Strategy: <span className="text-cyan-300 font-medium">
                {EXECUTION_STRATEGIES.find(s => s.value === settings.executionStrategy)?.label}
              </span>
              {needsNimKey && !settings.nimApiKey && (
                <span className="text-red-400 ml-2">NGC API key required</span>
              )}
            </p>
          </div>
          <button
            disabled={needsNimKey && !settings.nimApiKey}
            className={cn(
              'flex items-center gap-2 px-5 py-2 rounded-lg text-sm font-semibold transition-all',
              needsNimKey && !settings.nimApiKey
                ? 'bg-slate-800 text-slate-500 border border-slate-700 cursor-not-allowed'
                : 'bg-green-500/20 text-green-300 border border-green-500/40 hover:bg-green-500/30'
            )}
          >
            <Play className="w-4 h-4" />
            Start Pipeline
          </button>
        </div>
      </section>
    </div>
  )
}
