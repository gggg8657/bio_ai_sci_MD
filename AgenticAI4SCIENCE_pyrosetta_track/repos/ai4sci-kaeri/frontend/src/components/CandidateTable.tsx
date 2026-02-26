import { useState, useMemo } from 'react'
import { cn } from '../lib/utils'
import type { Candidate, PassFail } from '../types'
import { ChevronUp, ChevronDown, ChevronsUpDown, Info } from 'lucide-react'

type SortKey = keyof Pick<Candidate, 'rank' | 'ddG' | 'totalScore' | 'clashScore' | 'finalScore'>
type SortDir = 'asc' | 'desc'

function ResultBadge({
  result,
  failReason,
  failedRun,
}: {
  result: PassFail
  failReason?: string
  failedRun?: boolean
}) {
  const [show, setShow] = useState(false)

  return (
    <div className="relative inline-flex items-center gap-1">
      <span
        className={cn(
          'inline-flex items-center px-2 py-0.5 rounded-full text-[10px] font-bold tracking-wide',
          result === 'PASS'
            ? 'bg-green-500/15 text-green-400 border border-green-500/30'
            : result === 'REF'
              ? 'bg-cyan-500/15 text-cyan-400 border border-cyan-500/30'
              : 'bg-red-500/15 text-red-400 border border-red-500/30'
        )}
      >
        {result}
      </span>
      {failedRun && (
        <span className="inline-flex items-center px-2 py-0.5 rounded-full text-[10px] font-bold tracking-wide bg-amber-500/15 text-amber-300 border border-amber-500/30">
          FAILED RUN
        </span>
      )}
      {result === 'FAIL' && failReason && (
        <button
          className="text-slate-500 hover:text-slate-300 transition-colors"
          onMouseEnter={() => setShow(true)}
          onMouseLeave={() => setShow(false)}
          aria-label={`Fail reason: ${failReason}`}
        >
          <Info className="w-3 h-3" />
        </button>
      )}
      {show && failReason && (
        <div className="absolute left-0 top-6 z-50 w-56 bg-slate-800 border border-slate-700 rounded-lg p-2.5 shadow-xl text-[10px] text-slate-300 leading-relaxed">
          <span className="font-semibold text-red-400 block mb-1">Fail Reason:</span>
          {failReason}
        </div>
      )}
    </div>
  )
}

function SortIcon({ col, sortKey, sortDir }: { col: SortKey; sortKey: SortKey; sortDir: SortDir }) {
  if (col !== sortKey) return <ChevronsUpDown className="w-3 h-3 text-slate-600" />
  return sortDir === 'asc'
    ? <ChevronUp className="w-3 h-3 text-blue-400" />
    : <ChevronDown className="w-3 h-3 text-blue-400" />
}

const METRIC_DESCRIPTIONS: Record<string, string> = {
  rank: 'Composite ranking by ddG (lower = better binding)',
  ddG: 'PyRosetta interface binding energy (InterfaceAnalyzerMover). More negative = stronger binding. Gate: <= -5.0 kcal/mol',
  totalScore: 'PyRosetta total Rosetta score after FlexPepDock refinement. More negative = more favorable overall energy',
  clashScore: 'Steric clash score (fa_rep). Lower = fewer atomic clashes. Gate: <= 10',
  finalScore: 'Ranking metric derived from ddG. More positive = stronger binding',
}

const COLUMNS: { key: SortKey; label: string; unit?: string; description: string }[] = [
  { key: 'rank',       label: 'Rank',         description: METRIC_DESCRIPTIONS.rank },
  { key: 'ddG',        label: 'ddG',          unit: 'kcal/mol', description: METRIC_DESCRIPTIONS.ddG },
  { key: 'totalScore', label: 'Total Score',  unit: 'REU',      description: METRIC_DESCRIPTIONS.totalScore },
  { key: 'clashScore', label: 'Clash',        unit: 'REU',      description: METRIC_DESCRIPTIONS.clashScore },
  { key: 'finalScore', label: 'Final Score',  description: METRIC_DESCRIPTIONS.finalScore },
]

function ScoreCell({ value, min, max, invert = false }: { value: number; min: number; max: number; invert?: boolean }) {
  const range = max - min
  const normalized = range === 0 ? 0.5 : (value - min) / range
  const good = invert ? 1 - normalized : normalized
  const hue = good * 120 // 0=red, 120=green
  return (
    <span style={{ color: `hsl(${hue}, 70%, 65%)` }} className="font-mono text-xs tabular-nums">
      {value.toFixed(2)}
    </span>
  )
}

/** ddG cell: no fixed range — lower (more negative) is always greener. */
function DdGCell({ value }: { value: number }) {
  // sigmoid-like mapping: -40 → deep green, 0 → red, unbounded
  const t = Math.max(0, Math.min(1, -value / 40))
  const hue = t * 120
  return (
    <span style={{ color: `hsl(${hue}, 70%, 65%)` }} className="font-mono text-xs tabular-nums">
      {value.toFixed(2)}
    </span>
  )
}

interface CandidateTableProps {
  candidates: Candidate[]
}

export function CandidateTable({ candidates }: CandidateTableProps) {
  const [sortKey, setSortKey] = useState<SortKey>('rank')
  const [sortDir, setSortDir] = useState<SortDir>('asc')
  const [filter, setFilter] = useState<'all' | 'PASS' | 'FAIL' | 'REF'>('all')
  const [page, setPage] = useState(0)
  const PAGE_SIZE = 12

  const handleSort = (key: SortKey) => {
    if (key === sortKey) {
      setSortDir(d => d === 'asc' ? 'desc' : 'asc')
    } else {
      setSortKey(key)
      setSortDir('asc')
    }
    setPage(0)
  }

  const sorted = useMemo(() => {
    const filtered = filter === 'all' ? candidates : candidates.filter(c => c.result === filter)
    return [...filtered].sort((a, b) => {
      const av = a[sortKey] as number
      const bv = b[sortKey] as number
      return sortDir === 'asc' ? av - bv : bv - av
    })
  }, [sortKey, sortDir, filter, candidates])

  const paged = sorted.slice(page * PAGE_SIZE, (page + 1) * PAGE_SIZE)
  const totalPages = Math.ceil(sorted.length / PAGE_SIZE)
  const passCount = candidates.filter(c => c.result === 'PASS').length
  const failCount = candidates.filter(c => c.result === 'FAIL').length
  const refCount = candidates.filter(c => c.result === 'REF').length

  return (
    <section className="card flex flex-col gap-3" aria-label="Candidate Ranking Table">
      {/* Header */}
      <div className="flex items-center justify-between flex-wrap gap-2">
        <div>
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Candidate Ranking
          </h2>
          <p className="text-xs text-slate-500 mt-0.5">
            {candidates.length} candidates &middot;
            <span className="text-green-400 ml-1">{passCount} pass</span>
            <span className="text-slate-500 mx-1">/</span>
            <span className="text-red-400">{failCount} fail</span>
            {refCount > 0 && (
              <>
                <span className="text-slate-500 mx-1">/</span>
                <span className="text-cyan-400">{refCount} ref</span>
              </>
            )}
          </p>
        </div>
        <div className="flex gap-1.5" role="group" aria-label="Filter results">
          {(['all', 'PASS', 'FAIL', 'REF'] as const).map(f => (
            <button
              key={f}
              onClick={() => { setFilter(f); setPage(0) }}
              className={cn(
                'px-3 py-1 rounded-lg text-xs font-medium transition-all duration-150',
                filter === f
                  ? f === 'PASS' ? 'bg-green-500/20 text-green-300 border border-green-500/40'
                    : f === 'FAIL' ? 'bg-red-500/20 text-red-300 border border-red-500/40'
                    : f === 'REF' ? 'bg-cyan-500/20 text-cyan-300 border border-cyan-500/40'
                    : 'bg-blue-500/20 text-blue-300 border border-blue-500/40'
                  : 'bg-slate-800 text-slate-400 border border-slate-700 hover:border-slate-600'
              )}
            >
              {f === 'all' ? 'All' : f}
            </button>
          ))}
        </div>
      </div>

      {/* Table */}
      <div className="overflow-x-auto rounded-lg border border-slate-800">
        <table className="w-full text-xs" role="table" aria-label="Candidate scores">
          <thead>
            <tr className="border-b border-slate-800 bg-slate-900/80">
              {COLUMNS.map(col => (
                <th
                  key={col.key}
                  className="px-3 py-2.5 text-left font-semibold text-slate-400 cursor-pointer select-none hover:text-slate-200 transition-colors whitespace-nowrap group/th relative"
                  onClick={() => handleSort(col.key)}
                  aria-sort={sortKey === col.key ? (sortDir === 'asc' ? 'ascending' : 'descending') : 'none'}
                >
                  <div className="flex items-center gap-1">
                    <span>{col.label}</span>
                    {col.unit && <span className="text-slate-600 text-[9px]">({col.unit})</span>}
                    <SortIcon col={col.key} sortKey={sortKey} sortDir={sortDir} />
                  </div>
                  <div className="absolute left-0 top-full mt-1 z-50 w-64 bg-slate-800 border border-slate-700 rounded-lg p-2.5 shadow-xl text-[10px] text-slate-300 leading-relaxed font-normal hidden group-hover/th:block">
                    {col.description}
                  </div>
                </th>
              ))}
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400 whitespace-nowrap">ID</th>
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Sequence</th>
              <th className="px-3 py-2.5 text-left font-semibold text-slate-400">Result</th>
            </tr>
          </thead>
          <tbody>
            {paged.map((c, idx) => (
              <tr
                key={c.id}
                className={cn(
                  'border-b border-slate-800/50 transition-colors duration-100',
                  idx % 2 === 0 ? 'bg-slate-900/20' : 'bg-transparent',
                  'hover:bg-slate-800/40'
                )}
              >
                <td className="px-3 py-2 font-bold text-slate-300 tabular-nums">
                  {c.rank <= 3 ? (
                    <span className={cn(
                      'inline-flex items-center justify-center w-5 h-5 rounded-full text-[10px] font-bold',
                      c.rank === 1 ? 'bg-yellow-400/20 text-yellow-300' :
                      c.rank === 2 ? 'bg-slate-400/20 text-slate-300' :
                      'bg-orange-400/20 text-orange-300'
                    )}>
                      {c.rank}
                    </span>
                  ) : (
                    <span className="text-slate-500">{c.rank}</span>
                  )}
                </td>
                <td className="px-3 py-2">
                  <DdGCell value={c.ddG} />
                </td>
                <td className="px-3 py-2">
                  <ScoreCell value={c.totalScore} min={-800} max={-200} invert />
                </td>
                <td className="px-3 py-2">
                  <ScoreCell value={c.clashScore} min={0} max={20} invert />
                </td>
                <td className="px-3 py-2">
                  <ScoreCell value={c.finalScore} min={0} max={50} />
                </td>
                <td className="px-3 py-2 font-mono text-slate-400 whitespace-nowrap">{c.id}</td>
                <td className="px-3 py-2 font-mono text-slate-300 tracking-wider whitespace-nowrap">
                  {c.sequence}
                </td>
                <td className="px-3 py-2">
                  <ResultBadge
                    result={c.result}
                    failReason={c.failReason}
                    failedRun={c.result === 'FAIL' && c.source === 'historical'}
                  />
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      {/* Pagination */}
      <div className="flex items-center justify-between text-xs text-slate-500">
        <span>
          Showing {sorted.length === 0 ? 0 : page * PAGE_SIZE + 1}–{Math.min((page + 1) * PAGE_SIZE, sorted.length)} of {sorted.length}
        </span>
        <div className="flex gap-1">
          <button
            onClick={() => setPage(p => Math.max(0, p - 1))}
            disabled={page === 0}
            className="px-2.5 py-1 rounded-md bg-slate-800 border border-slate-700 hover:border-slate-600 disabled:opacity-30 disabled:cursor-not-allowed transition-all"
            aria-label="Previous page"
          >
            ←
          </button>
          {Array.from({ length: totalPages }, (_, i) => (
            <button
              key={i}
              onClick={() => setPage(i)}
              className={cn(
                'px-2.5 py-1 rounded-md border transition-all',
                i === page
                  ? 'bg-blue-500/20 border-blue-500/40 text-blue-300'
                  : 'bg-slate-800 border-slate-700 hover:border-slate-600'
              )}
              aria-label={`Page ${i + 1}`}
              aria-current={i === page ? 'page' : undefined}
            >
              {i + 1}
            </button>
          ))}
          <button
            onClick={() => setPage(p => Math.min(totalPages - 1, p + 1))}
            disabled={page >= totalPages - 1 || totalPages === 0}
            className="px-2.5 py-1 rounded-md bg-slate-800 border border-slate-700 hover:border-slate-600 disabled:opacity-30 disabled:cursor-not-allowed transition-all"
            aria-label="Next page"
          >
            →
          </button>
        </div>
      </div>
    </section>
  )
}
