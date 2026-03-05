import { useMemo, useState } from 'react'
import {
  BarChart,
  Bar,
  XAxis,
  YAxis,
  CartesianGrid,
  Tooltip,
  Legend,
  ResponsiveContainer,
  Cell,
} from 'recharts'
import type { QCGate } from '../types'

const PASS_COLOR = '#4ade80'
const FAIL_COLOR = '#f87171'

interface TooltipEntry {
  name?: string
  value?: number
  color?: string
}

interface CustomTooltipProps {
  active?: boolean
  payload?: TooltipEntry[]
  label?: string | number
  gates: QCGate[]
}

function CustomTooltip({ active, payload, label, gates }: CustomTooltipProps) {
  if (!active || !payload || !payload.length) return null

  const gate = gates.find(g => g.name === label)
  const passed = payload.find((p: TooltipEntry) => p.name === 'Passed')?.value ?? 0
  const failed = payload.find((p: TooltipEntry) => p.name === 'Failed')?.value ?? 0
  const total = (passed as number) + (failed as number)
  const rate = total > 0 ? Math.round(((passed as number) / total) * 100) : 0

  return (
    <div className="bg-slate-800 border border-slate-700 rounded-lg p-3 shadow-xl text-xs">
      <p className="font-semibold text-slate-200 mb-1">{label}</p>
      {gate && (
        <p className="text-slate-400 mb-2 font-mono">{gate.criterion}</p>
      )}
      <div className="flex flex-col gap-1">
        <div className="flex justify-between gap-4">
          <span className="text-green-400">Passed</span>
          <span className="font-bold text-green-300">{passed}</span>
        </div>
        <div className="flex justify-between gap-4">
          <span className="text-red-400">Failed</span>
          <span className="font-bold text-red-300">{failed}</span>
        </div>
        <div className="border-t border-slate-700 mt-1 pt-1 flex justify-between gap-4">
          <span className="text-slate-400">Pass Rate</span>
          <span className="font-bold text-slate-200">{rate}%</span>
        </div>
      </div>
    </div>
  )
}

interface QCGateChartProps {
  gates: QCGate[]
}

export function QCGateChart({ gates }: QCGateChartProps) {
  const [selectedGate, setSelectedGate] = useState<string>('all')

  const visibleGates = useMemo(
    () => (selectedGate === 'all' ? gates : gates.filter(g => g.name === selectedGate)),
    [gates, selectedGate]
  )

  const chartData = visibleGates.map(g => ({
    name: g.name,
    criterion: g.criterion,
    Passed: g.passed,
    Failed: g.failed,
    total: g.total,
    passRate: g.total > 0 ? Math.round((g.passed / g.total) * 100) : 0,
  }))

  return (
    <section className="card flex flex-col gap-3" aria-label="QC Gate Chart">
      <div>
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
          QC Gate Funnel
        </h2>
        <p className="text-xs text-slate-400 mt-0.5">
          Candidate pass-through per quality gate
        </p>
      </div>

      {/* Gate summary badges */}
      <div className="grid grid-cols-4 gap-2">
        <button
          onClick={() => setSelectedGate('all')}
          className={`rounded-lg p-2 text-center border transition-colors ${
            selectedGate === 'all'
              ? 'bg-blue-500/20 border-blue-500/40 text-blue-200'
              : 'bg-slate-800/60 border-slate-700/50 text-slate-400 hover:border-slate-500'
          }`}
        >
          <div className="text-[10px] font-medium">All</div>
          <div className="text-[10px] mt-0.5">Reset</div>
        </button>
        {gates.map(gate => {
          const rate = gate.total > 0 ? Math.round((gate.passed / gate.total) * 100) : 0
          return (
            <button
              key={gate.name}
              onClick={() => setSelectedGate(gate.name)}
              className={`rounded-lg p-2 text-center border transition-colors ${
                selectedGate === gate.name
                  ? 'bg-cyan-500/20 border-cyan-500/40 text-cyan-200'
                  : 'bg-slate-800/60 border-slate-700/50 text-slate-300 hover:border-slate-500'
              }`}
            >
              <div className="text-[10px] text-slate-400 font-medium">{gate.name}</div>
              <div className="text-lg font-bold text-slate-100 my-0.5">{rate}%</div>
              <div className="text-[10px] text-green-400">{gate.passed}/{gate.total}</div>
              <div className="mt-1.5 h-1 bg-slate-700 rounded-full overflow-hidden">
                <div
                  className="h-full bg-green-500 rounded-full transition-all duration-700"
                  style={{ width: `${rate}%` }}
                />
              </div>
            </button>
          )
        })}
      </div>

      {/* Bar Chart */}
      <div className="h-48" role="img" aria-label="QC gate bar chart">
        <ResponsiveContainer width="100%" height="100%">
          <BarChart
            data={chartData}
            barCategoryGap="30%"
            barGap={2}
          >
            <CartesianGrid
              strokeDasharray="3 3"
              stroke="#1e293b"
              vertical={false}
            />
            <XAxis
              dataKey="name"
              tick={{ fill: '#64748b', fontSize: 11 }}
              axisLine={{ stroke: '#1e293b' }}
              tickLine={false}
            />
            <YAxis
              tick={{ fill: '#64748b', fontSize: 11 }}
              axisLine={false}
              tickLine={false}
              width={28}
            />
            <Tooltip content={<CustomTooltip gates={visibleGates} />} cursor={{ fill: '#1e293b' }} />
            <Legend
              wrapperStyle={{ fontSize: '11px', color: '#64748b', paddingTop: '8px' }}
            />
            <Bar dataKey="Passed" stackId="a" fill={PASS_COLOR} radius={[0, 0, 0, 0]}>
              {chartData.map((_, i) => (
                <Cell key={i} fill={PASS_COLOR} fillOpacity={0.75} />
              ))}
            </Bar>
            <Bar dataKey="Failed" stackId="a" fill={FAIL_COLOR} radius={[4, 4, 0, 0]}>
              {chartData.map((_, i) => (
                <Cell key={i} fill={FAIL_COLOR} fillOpacity={0.75} />
              ))}
            </Bar>
          </BarChart>
        </ResponsiveContainer>
      </div>

      {/* Criterion labels */}
      <div className="grid grid-cols-2 gap-1.5">
        {visibleGates.map(gate => (
          <div key={gate.name} className="flex items-center gap-1.5 text-[10px]">
            <span className="text-slate-400 font-semibold w-12 shrink-0">{gate.name}:</span>
            <span className="text-slate-400 font-mono">{gate.criterion}</span>
          </div>
        ))}
      </div>
    </section>
  )
}
