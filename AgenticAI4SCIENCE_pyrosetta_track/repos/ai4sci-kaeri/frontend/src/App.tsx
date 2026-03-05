import React, { Suspense, lazy, useState } from 'react'
import { BrowserRouter, Routes, Route, Navigate, NavLink } from 'react-router-dom'
import { FlaskConical, Wifi, WifiOff, Cpu, History, ChevronDown, Dna, GitCompareArrows, Info, Loader2, Settings2 } from 'lucide-react'
import { usePipelineStatus } from './hooks/usePipelineStatus'
import { PipelineProvider } from './contexts/PipelineContext'
import './index.css'

// Lazy-loaded pages with ErrorBoundary isolation
const SiloBPage = lazy(() => import('./pages/SiloBPage').then(m => ({ default: m.SiloBPage })))
const SiloAPage = lazy(() => import('./pages/SiloAPage').then(m => ({ default: m.SiloAPage })))
const CombinedPage = lazy(() => import('./pages/CombinedPage').then(m => ({ default: m.CombinedPage })))
const AboutPage = lazy(() => import('./pages/AboutPage').then(m => ({ default: m.AboutPage })))
const SettingsPage = lazy(() => import('./pages/SettingsPage').then(m => ({ default: m.SettingsPage })))

function PageLoader() {
  return (
    <div className="flex items-center justify-center py-20">
      <Loader2 className="w-6 h-6 text-blue-400 animate-spin" />
    </div>
  )
}

class PageErrorBoundary extends React.Component<
  { children: React.ReactNode; pageName: string },
  { error: Error | null }
> {
  state = { error: null as Error | null }
  static getDerivedStateFromError(error: Error) { return { error } }
  render() {
    if (this.state.error) {
      return (
        <section className="card border border-red-500/40 bg-red-500/10 mt-4">
          <h2 className="text-sm font-semibold text-red-300 mb-2">
            {this.props.pageName} crashed
          </h2>
          <pre className="text-xs text-red-400 font-mono whitespace-pre-wrap">
            {this.state.error.message}
          </pre>
          <button
            onClick={() => this.setState({ error: null })}
            className="mt-2 px-3 py-1 text-xs bg-red-500/20 text-red-300 border border-red-500/40 rounded-lg hover:bg-red-500/30"
          >
            Retry
          </button>
        </section>
      )
    }
    return this.props.children
  }
}

const NAV_ITEMS = [
  { to: '/silo-b', label: 'Silo B: PyRosetta', icon: Dna, color: 'text-cyan-400' },
  { to: '/silo-a', label: 'Silo A: 3-ARM', icon: FlaskConical, color: 'text-purple-400' },
  { to: '/combined', label: 'Combined', icon: GitCompareArrows, color: 'text-teal-400' },
  { to: '/settings', label: 'Settings', icon: Settings2, color: 'text-slate-400' },
  { to: '/about', label: 'About', icon: Info, color: 'text-slate-400' },
]

function AppLayout() {
  const live = usePipelineStatus(2000)
  const isArchive = !!live.viewingArchive
  const isLive = live.connected && (live.steps.length > 0 || isArchive)

  const timeSince = isLive && live.updatedAt
    ? formatTimeSince(live.updatedAt)
    : '—'

  return (
    <PipelineProvider value={live}>
    <div className="min-h-screen bg-slate-950 text-slate-100">
      {/* Header */}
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
              <p className="text-xs text-slate-400 leading-tight">
                Agentic Multi-Step Optimization &middot; AG_src Monitor
              </p>
            </div>
          </div>

          <div className="flex items-center gap-5 text-xs flex-shrink-0">
            {isLive && live.llmModel && (
              <div className="hidden md:flex items-center gap-1.5 bg-slate-900 border border-slate-800 rounded-lg px-2.5 py-1.5">
                <Cpu className="w-3 h-3 text-purple-400" />
                <span className="text-[10px] text-purple-300 font-medium">{live.llmModel.split('(')[0].trim()}</span>
              </div>
            )}

            {isLive && live.executionMode === 'pyrosettaOnly' && (
              <div className="hidden md:flex items-center gap-1.5 bg-amber-500/10 border border-amber-500/30 rounded-lg px-2.5 py-1.5">
                <span className="text-[10px] text-amber-300 font-semibold">PyRosetta-only</span>
              </div>
            )}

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
              <span className="text-slate-400 text-[10px]">Last sync</span>
              <span className="text-slate-300 font-medium">{timeSince}</span>
            </div>
            <div className="hidden sm:flex flex-col items-end">
              <span className="text-slate-400 text-[10px]">Target</span>
              <span className="text-slate-300 font-mono font-medium">ddG &le; -8.5</span>
            </div>

            {live.archivedRuns.length > 0 && (
              <RunSelector
                runs={live.archivedRuns}
                currentRunId={live.viewingArchive ?? (isLive ? live.runId : null)}
                isViewingArchive={!!live.viewingArchive}
                onSwitch={live.switchRun}
              />
            )}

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
                  <span className="text-amber-400 font-semibold text-xs">Archive</span>
                </>
              ) : isLive ? (
                <>
                  <span className="relative flex h-2 w-2">
                    <span className="animate-ping absolute inline-flex h-full w-full rounded-full bg-green-400 opacity-75" />
                    <span className="relative inline-flex rounded-full h-2 w-2 bg-green-400" />
                  </span>
                  <Wifi className="w-3 h-3 text-green-400" />
                  <span className="text-green-400 font-semibold text-xs">Live</span>
                </>
              ) : (
                <>
                  <WifiOff className="w-3 h-3 text-slate-400" />
                  <span className="text-slate-400 font-semibold text-xs">Mock</span>
                </>
              )}
            </div>
          </div>
        </div>

        {/* Tab Navigation */}
        <nav className="max-w-[1800px] mx-auto px-5 flex gap-1 -mb-px">
          {NAV_ITEMS.map(item => {
            const Icon = item.icon
            return (
              <NavLink
                key={item.to}
                to={item.to}
                className={({ isActive }) =>
                  `flex items-center gap-1.5 px-3 py-2 text-xs font-medium border-b-2 transition-colors ${
                    isActive
                      ? 'border-cyan-400 text-cyan-300'
                      : 'border-transparent text-slate-400 hover:text-slate-300 hover:border-slate-600'
                  }`
                }
              >
                <Icon className={`w-3.5 h-3.5`} />
                {item.label}
              </NavLink>
            )
          })}
        </nav>
      </header>

      {/* Main Content */}
      <main className="max-w-[1800px] mx-auto px-5 py-5 space-y-4">
        <Suspense fallback={<PageLoader />}>
          <Routes>
            <Route path="/" element={<Navigate to="/silo-b" replace />} />
            <Route path="/silo-b" element={
              <PageErrorBoundary pageName="Silo B">
                <SiloBPage />
              </PageErrorBoundary>
            } />
            <Route path="/silo-a" element={
              <PageErrorBoundary pageName="Silo A">
                <SiloAPage />
              </PageErrorBoundary>
            } />
            <Route path="/combined" element={
              <PageErrorBoundary pageName="Combined">
                <CombinedPage />
              </PageErrorBoundary>
            } />
            <Route path="/settings" element={
              <PageErrorBoundary pageName="Settings">
                <SettingsPage />
              </PageErrorBoundary>
            } />
            <Route path="/about" element={
              <PageErrorBoundary pageName="About">
                <AboutPage />
              </PageErrorBoundary>
            } />
          </Routes>
        </Suspense>
      </main>

      {/* Footer */}
      <footer className="border-t border-slate-800/60 mt-6">
        <div className="max-w-[1800px] mx-auto px-5 py-3 flex items-center justify-between text-xs text-slate-400">
          <span>AI4SCI KAERI &middot; Agentic Pipeline Monitor v0.3</span>
          <span className="flex items-center gap-2">
            {isLive && live.runId && (
              <span className="text-slate-400">Run: {live.runId}</span>
            )}
            <span>SSTR2 Peptide Binder Design &middot; 2026</span>
          </span>
        </div>
      </footer>
    </div>
    </PipelineProvider>
  )
}

function ApiBadge({ name, status }: { name: string; status: string }) {
  const color = status === 'live'
    ? 'bg-green-500/15 text-green-400 border-green-500/30'
    : status === 'failed'
      ? 'bg-red-500/15 text-red-400 border-red-500/30'
      : 'bg-slate-800 text-slate-400 border-slate-700'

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
        <ChevronDown className="w-3 h-3 text-slate-400" />
      </button>
      {open && (
        <div className="absolute right-0 top-full mt-1 z-50 w-72 bg-slate-900 border border-slate-700 rounded-lg shadow-xl overflow-hidden">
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
                      <span className="bg-blue-500/20 text-blue-300 border border-blue-500/30 rounded px-1 py-0.5 text-[10px] font-semibold">4paper</span>
                    )}
                    {isCurrent && <span className="text-amber-400 text-[10px]">(viewing)</span>}
                  </span>
                </div>
                <div className="flex gap-3 mt-0.5 text-[10px] text-slate-400">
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

function App() {
  return (
    <BrowserRouter>
      <AppLayout />
    </BrowserRouter>
  )
}

export default App
