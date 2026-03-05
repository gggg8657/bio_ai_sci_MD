import {
  ComposedChart,
  Line,
  Bar,
  XAxis,
  YAxis,
  CartesianGrid,
  Tooltip,
  Legend,
  ReferenceLine,
  ResponsiveContainer,
} from 'recharts'
import type { ConvergencePoint } from '../types'
import { TrendingDown, CheckCircle2 } from 'lucide-react'

interface CustomTooltipProps {
  active?: boolean
  payload?: Array<{ name?: string; value?: number; color?: string }>
  label?: string | number
  convergenceData: ConvergencePoint[]
}

function CustomTooltip({ active, payload, label, convergenceData }: CustomTooltipProps) {
  if (!active || !payload || !payload.length) return null

  const point = convergenceData.find(d => d.iteration === Number(label))

  return (
    <div className="bg-slate-800 border border-slate-700 rounded-lg p-3 shadow-xl text-xs">
      <p className="font-semibold text-slate-200 mb-2">Iteration {label}</p>
      {payload.map((entry: { name?: string; value?: number; color?: string }) => (
        <div key={entry.name} className="flex justify-between gap-4 mb-1">
          <span style={{ color: entry.color }}>{entry.name}</span>
          <span className="font-bold text-slate-200">
            {entry.name === 'Best ddG'
              ? `${Number(entry.value).toFixed(1)} kcal/mol`
              : entry.value}
          </span>
        </div>
      ))}
      {point?.converged && (
        <div className="mt-2 flex items-center gap-1 text-green-400 border-t border-slate-700 pt-2">
          <CheckCircle2 className="w-3 h-3" />
          <span className="font-semibold">Converged</span>
        </div>
      )}
    </div>
  )
}

interface ConvergenceGraphProps {
  data: ConvergencePoint[]
}

export function ConvergenceGraph({ data }: ConvergenceGraphProps) {
  if (data.length === 0) {
    return (
      <section className="card flex flex-col gap-3 items-center justify-center h-64" aria-label="Convergence Graph">
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
          Convergence Graph
        </h2>
        <p className="text-xs text-slate-400">Waiting for iteration data...</p>
      </section>
    )
  }

  const lastDelta = data.length >= 2
    ? Math.abs(data[data.length - 1].bestDdG - data[data.length - 2].bestDdG)
    : 999
  const isConverged = lastDelta < 0.5
  const bestDdG = Math.min(...data.map(d => d.bestDdG))
  const currentIteration = data[data.length - 1]?.iteration ?? 1

  return (
    <section className="card flex flex-col gap-3" aria-label="Convergence Graph">
      <div className="flex items-center justify-between">
        <div>
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Convergence Graph
          </h2>
          <p className="text-xs text-slate-400 mt-0.5">
            Best ddG per iteration &middot; threshold &Delta; &lt; 0.5 kcal/mol
          </p>
        </div>
        <div className="flex gap-2 items-center">
          {isConverged ? (
            <span className="flex items-center gap-1 text-[10px] bg-green-500/15 text-green-400 border border-green-500/30 px-2 py-0.5 rounded-full font-semibold">
              <CheckCircle2 className="w-3 h-3" />
              Converged
            </span>
          ) : (
            <span className="flex items-center gap-1 text-[10px] bg-blue-500/15 text-blue-400 border border-blue-500/30 px-2 py-0.5 rounded-full font-semibold">
              <TrendingDown className="w-3 h-3" />
              Optimizing
            </span>
          )}
        </div>
      </div>

      {/* Stats row */}
      <div className="grid grid-cols-3 gap-2">
        <div className="bg-slate-800/60 border border-slate-700/50 rounded-lg p-2 text-center">
          <div className="text-[10px] text-slate-400">Best ddG</div>
          <div className="text-base font-bold text-cyan-400 font-mono">{bestDdG.toFixed(1)}</div>
          <div className="text-[10px] text-slate-400">kcal/mol</div>
        </div>
        <div className="bg-slate-800/60 border border-slate-700/50 rounded-lg p-2 text-center">
          <div className="text-[10px] text-slate-400">Last &Delta;ddG</div>
          <div className={`text-base font-bold font-mono ${lastDelta < 0.5 ? 'text-green-400' : 'text-orange-400'}`}>
            {lastDelta < 100 ? lastDelta.toFixed(2) : '—'}
          </div>
          <div className="text-[10px] text-slate-400">kcal/mol</div>
        </div>
        <div className="bg-slate-800/60 border border-slate-700/50 rounded-lg p-2 text-center">
          <div className="text-[10px] text-slate-400">Top Candidates</div>
          <div className="text-base font-bold text-purple-400 font-mono">
            {data[data.length - 1]?.topCandidates ?? 0}
          </div>
          <div className="text-[10px] text-slate-400">iter {currentIteration}</div>
        </div>
      </div>

      {/* Chart */}
      <div className="h-52" role="img" aria-label="Convergence line chart">
        <ResponsiveContainer width="100%" height="100%">
          <ComposedChart data={data} margin={{ top: 4, right: 8, bottom: 0, left: -8 }}>
            <CartesianGrid strokeDasharray="3 3" stroke="#1e293b" />
            <XAxis
              dataKey="iteration"
              tick={{ fill: '#64748b', fontSize: 11 }}
              axisLine={{ stroke: '#1e293b' }}
              tickLine={false}
              label={{ value: 'Iteration', position: 'insideBottom', fill: '#475569', fontSize: 10, offset: -2 }}
            />
            <YAxis
              yAxisId="ddg"
              dataKey="bestDdG"
              orientation="left"
              tick={{ fill: '#64748b', fontSize: 11 }}
              axisLine={false}
              tickLine={false}
              domain={['auto', 'auto']}
              tickFormatter={(v: number) => `${v}`}
              label={{ value: 'ddG', angle: -90, position: 'insideLeft', fill: '#475569', fontSize: 10, dx: 12 }}
            />
            <YAxis
              yAxisId="top"
              dataKey="topCandidates"
              orientation="right"
              tick={{ fill: '#64748b', fontSize: 11 }}
              axisLine={false}
              tickLine={false}
              width={28}
              label={{ value: 'Top N', angle: 90, position: 'insideRight', fill: '#475569', fontSize: 10, dx: -4 }}
            />
            <Tooltip content={<CustomTooltip convergenceData={data} />} cursor={{ stroke: '#334155', strokeWidth: 1 }} />
            <Legend
              wrapperStyle={{ fontSize: '11px', color: '#64748b', paddingTop: '4px' }}
            />

            <ReferenceLine
              yAxisId="ddg"
              y={-8.1}
              stroke="#22d3ee"
              strokeDasharray="5 3"
              strokeOpacity={0.5}
              label={{ value: 'Conv. threshold', fill: '#22d3ee', fontSize: 9, position: 'right' }}
            />

            <ReferenceLine
              yAxisId="ddg"
              x={currentIteration}
              stroke="#3b82f6"
              strokeDasharray="4 2"
              strokeOpacity={0.6}
              label={{ value: 'Current', fill: '#3b82f6', fontSize: 9, position: 'top' }}
            />

            <Bar
              yAxisId="top"
              dataKey="topCandidates"
              name="Top Candidates"
              fill="#7c3aed"
              fillOpacity={0.3}
              radius={[3, 3, 0, 0]}
            />
            <Line
              yAxisId="ddg"
              type="monotone"
              dataKey="bestDdG"
              name="Best ddG"
              stroke="#22d3ee"
              strokeWidth={2.5}
              dot={(props) => {
                const { cx, cy, payload } = props
                return (
                  <circle
                    key={`dot-${payload.iteration}`}
                    cx={cx}
                    cy={cy}
                    r={payload.converged ? 6 : 4}
                    fill={payload.converged ? '#4ade80' : '#22d3ee'}
                    stroke={payload.converged ? '#4ade80' : '#22d3ee'}
                    strokeWidth={2}
                    fillOpacity={0.9}
                  />
                )
              }}
              activeDot={{ r: 6, fill: '#22d3ee', strokeWidth: 0 }}
            />
          </ComposedChart>
        </ResponsiveContainer>
      </div>
    </section>
  )
}
