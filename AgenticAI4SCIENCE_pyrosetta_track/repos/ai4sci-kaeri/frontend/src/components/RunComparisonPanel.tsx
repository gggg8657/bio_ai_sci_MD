import { useMemo } from 'react'
import { LineChart, Line, ResponsiveContainer } from 'recharts'
import { GitCompareArrows } from 'lucide-react'
import type { ArchivedRun } from '../hooks/usePipelineStatus'
import { cn } from '../lib/utils'

interface RunComparisonPanelProps {
  runs: ArchivedRun[]
  currentRunId: string | null
}

function MiniSparkline({ value }: { value: number | null }) {
  if (value === null) return <span className="text-[10px] text-slate-400">--</span>

  // Simple sparkline showing a single-point trend vs zero
  const data = [
    { v: 0 },
    { v: value * 0.3 },
    { v: value * 0.7 },
    { v: value },
  ]

  return (
    <div className="w-16 h-5">
      <ResponsiveContainer width="100%" height="100%">
        <LineChart data={data}>
          <Line
            type="monotone"
            dataKey="v"
            stroke={value <= -5 ? '#4ade80' : '#f87171'}
            strokeWidth={1.5}
            dot={false}
          />
        </LineChart>
      </ResponsiveContainer>
    </div>
  )
}

export function RunComparisonPanel({ runs, currentRunId }: RunComparisonPanelProps) {
  const sortedRuns = useMemo(
    () => [...runs].sort((a, b) => new Date(b.started_at).getTime() - new Date(a.started_at).getTime()),
    [runs]
  )

  if (sortedRuns.length === 0) return null

  return (
    <section className="card flex flex-col gap-3" aria-label="Run Comparison Panel">
      <div>
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest flex items-center gap-2">
          <GitCompareArrows className="w-4 h-4" />
          Run Comparison
        </h2>
        <p className="text-xs text-slate-400 mt-0.5">
          Archived experiment runs &middot; {sortedRuns.length} runs
        </p>
      </div>

      <div className="overflow-x-auto rounded-lg border border-slate-800">
        <table className="w-full text-xs" role="table" aria-label="Archived run comparison">
          <thead>
            <tr className="border-b border-slate-800 bg-slate-900/80">
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Run ID</th>
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Started</th>
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Status</th>
              <th className="px-3 py-2.5 text-right font-semibold text-slate-400">Iterations</th>
              <th className="px-3 py-2.5 text-right font-semibold text-slate-400">Candidates</th>
              <th className="px-3 py-2.5 text-right font-semibold text-slate-400">Best ddG</th>
              <th className="px-3 py-2.5 text-center font-semibold text-slate-400">Trend</th>
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Model</th>
            </tr>
          </thead>
          <tbody>
            {sortedRuns.map((run, idx) => {
              const isCurrent = run.run_id === currentRunId
              return (
                <tr
                  key={run.run_id}
                  className={cn(
                    'border-b border-slate-800/50 transition-colors duration-100',
                    isCurrent
                      ? 'bg-cyan-500/10 border-l-2 border-l-cyan-500'
                      : idx % 2 === 0
                        ? 'bg-slate-900/20'
                        : 'bg-transparent',
                    'hover:bg-slate-800/40'
                  )}
                >
                  <td className="px-3 py-2 font-mono text-slate-300 whitespace-nowrap">
                    {run.run_id.slice(0, 12)}
                    {isCurrent && (
                      <span className="ml-1.5 inline-flex items-center px-1.5 py-0.5 rounded-full text-[10px] font-bold bg-cyan-500/15 text-cyan-400 border border-cyan-500/30">
                        current
                      </span>
                    )}
                  </td>
                  <td className="px-3 py-2 text-slate-400 whitespace-nowrap">
                    {new Date(run.started_at).toLocaleDateString('ko-KR', {
                      month: '2-digit',
                      day: '2-digit',
                      hour: '2-digit',
                      minute: '2-digit',
                    })}
                  </td>
                  <td className="px-3 py-2">
                    <span
                      className={cn(
                        'inline-flex items-center px-2 py-0.5 rounded-full text-[10px] font-bold',
                        run.completed
                          ? 'bg-green-500/15 text-green-400 border border-green-500/30'
                          : 'bg-amber-500/15 text-amber-400 border border-amber-500/30'
                      )}
                    >
                      {run.completed ? 'DONE' : 'RUNNING'}
                    </span>
                  </td>
                  <td className="px-3 py-2 text-right font-mono text-slate-300 tabular-nums">
                    {run.iteration}/{run.total_iterations}
                  </td>
                  <td className="px-3 py-2 text-right font-mono text-slate-300 tabular-nums">
                    {run.n_candidates}
                  </td>
                  <td className="px-3 py-2 text-right">
                    {run.best_ddg !== null ? (
                      <span
                        className={cn(
                          'font-mono tabular-nums font-bold',
                          run.best_ddg <= -5 ? 'text-green-400' : 'text-red-400'
                        )}
                      >
                        {run.best_ddg.toFixed(2)}
                      </span>
                    ) : (
                      <span className="text-slate-400">--</span>
                    )}
                  </td>
                  <td className="px-3 py-2 flex justify-center">
                    <MiniSparkline value={run.best_ddg} />
                  </td>
                  <td className="px-3 py-2 text-slate-400 font-mono text-[10px] whitespace-nowrap">
                    {run.llm_model ?? '--'}
                  </td>
                </tr>
              )
            })}
          </tbody>
        </table>
      </div>
    </section>
  )
}
