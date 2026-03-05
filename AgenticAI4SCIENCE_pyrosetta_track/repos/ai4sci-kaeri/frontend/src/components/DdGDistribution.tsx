import { useMemo } from 'react'
import {
  BarChart,
  Bar,
  XAxis,
  YAxis,
  CartesianGrid,
  Tooltip,
  ResponsiveContainer,
  ReferenceLine,
} from 'recharts'
import { BarChart3 } from 'lucide-react'
import type { Candidate } from '../types'

const BIN_WIDTH = 2.5
const BIN_MIN = -50
const BIN_MAX = 0
const QC_THRESHOLD = -5.0

interface BinDatum {
  label: string
  midpoint: number
  count: number
  passing: boolean
}

function computeStats(values: number[]) {
  if (values.length === 0) return { mean: 0, median: 0, std: 0, passPct: 0 }
  const sorted = [...values].sort((a, b) => a - b)
  const n = sorted.length
  const mean = sorted.reduce((s, v) => s + v, 0) / n
  const mid = Math.floor(n / 2)
  const median = n % 2 === 0 ? (sorted[mid - 1] + sorted[mid]) / 2 : sorted[mid]
  const variance = sorted.reduce((s, v) => s + (v - mean) ** 2, 0) / n
  const std = Math.sqrt(variance)
  const passPct = (sorted.filter(v => v <= QC_THRESHOLD).length / n) * 100
  return { mean, median, std, passPct }
}

interface TooltipPayloadEntry {
  value?: number
}

function BinTooltip({ active, payload, label }: {
  active?: boolean
  payload?: TooltipPayloadEntry[]
  label?: string
}) {
  if (!active || !payload?.length) return null
  return (
    <div className="bg-slate-800 border border-slate-700 rounded-lg p-2.5 shadow-xl text-xs">
      <p className="font-semibold text-slate-200 mb-1">ddG: {label} kcal/mol</p>
      <p className="text-slate-300">Count: <span className="font-bold text-cyan-300">{payload[0].value}</span></p>
    </div>
  )
}

interface DdGDistributionProps {
  candidates: Candidate[]
}

export function DdGDistribution({ candidates }: DdGDistributionProps) {
  const { bins, stats } = useMemo(() => {
    const ddgValues = candidates.map(c => c.ddG)
    const s = computeStats(ddgValues)

    const numBins = Math.ceil((BIN_MAX - BIN_MIN) / BIN_WIDTH)
    const b: BinDatum[] = Array.from({ length: numBins }, (_, i) => {
      const lo = BIN_MIN + i * BIN_WIDTH
      const hi = lo + BIN_WIDTH
      const mid = lo + BIN_WIDTH / 2
      return {
        label: `${lo.toFixed(1)}`,
        midpoint: mid,
        count: 0,
        passing: hi <= QC_THRESHOLD,
      }
    })

    for (const v of ddgValues) {
      const idx = Math.floor((v - BIN_MIN) / BIN_WIDTH)
      if (idx >= 0 && idx < b.length) b[idx].count++
    }

    return { bins: b, stats: s }
  }, [candidates])

  if (candidates.length === 0) return null

  return (
    <section className="card flex flex-col gap-3" aria-label="ddG Distribution Histogram">
      <div className="flex items-center justify-between">
        <div>
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest flex items-center gap-2">
            <BarChart3 className="w-4 h-4" />
            ddG Distribution
          </h2>
          <p className="text-xs text-slate-400 mt-0.5">
            Binding energy distribution across {candidates.length} candidates
          </p>
        </div>
      </div>

      {/* Stats summary */}
      <div className="grid grid-cols-4 gap-2">
        {[
          { label: 'Mean', value: `${stats.mean.toFixed(2)}`, unit: 'kcal/mol' },
          { label: 'Median', value: `${stats.median.toFixed(2)}`, unit: 'kcal/mol' },
          { label: 'Std Dev', value: `${stats.std.toFixed(2)}`, unit: 'kcal/mol' },
          { label: 'Pass Gate', value: `${stats.passPct.toFixed(1)}%`, unit: `<= ${QC_THRESHOLD}` },
        ].map(item => (
          <div key={item.label} className="rounded-lg p-2 bg-slate-800/60 border border-slate-700/50 text-center">
            <div className="text-[10px] text-slate-400 font-medium">{item.label}</div>
            <div className="text-sm font-bold text-slate-100 mt-0.5 font-mono tabular-nums">{item.value}</div>
            <div className="text-[10px] text-slate-400">{item.unit}</div>
          </div>
        ))}
      </div>

      {/* Histogram */}
      <div className="h-52" role="img" aria-label="ddG histogram">
        <ResponsiveContainer width="100%" height="100%">
          <BarChart data={bins} barCategoryGap="5%">
            <CartesianGrid strokeDasharray="3 3" stroke="#1e293b" vertical={false} />
            <XAxis
              dataKey="label"
              tick={{ fill: '#64748b', fontSize: 10 }}
              axisLine={{ stroke: '#1e293b' }}
              tickLine={false}
              interval={3}
              label={{ value: 'ddG (kcal/mol)', position: 'insideBottom', offset: -5, fill: '#64748b', fontSize: 10 }}
            />
            <YAxis
              tick={{ fill: '#64748b', fontSize: 10 }}
              axisLine={false}
              tickLine={false}
              width={30}
              label={{ value: 'Count', angle: -90, position: 'insideLeft', fill: '#64748b', fontSize: 10 }}
            />
            <Tooltip content={<BinTooltip />} cursor={{ fill: '#1e293b' }} />
            <ReferenceLine
              x={`${QC_THRESHOLD.toFixed(1)}`}
              stroke="#ef4444"
              strokeWidth={2}
              strokeDasharray="6 3"
              label={{ value: `Gate: ${QC_THRESHOLD}`, fill: '#ef4444', fontSize: 10, position: 'top' }}
            />
            <Bar dataKey="count" fill="#22d3ee" fillOpacity={0.7} radius={[2, 2, 0, 0]} />
          </BarChart>
        </ResponsiveContainer>
      </div>
    </section>
  )
}
