import { useMemo } from 'react'
import { TableProperties } from 'lucide-react'
import type { Candidate } from '../types'

const SST14 = 'AGCKNFFWKTFTSC'

interface TopAA {
  aa: string
  freq: number     // fraction
  avgDdG: number
}

interface PositionRow {
  position: number
  original: string
  top: TopAA[]
  avgDdG: number   // average ddG across all candidates at this position
}

interface PositionEnrichmentProps {
  candidates: Candidate[]
  referenceSequence?: string
}

export function PositionEnrichment({ candidates, referenceSequence = SST14 }: PositionEnrichmentProps) {
  const seqLen = referenceSequence.length

  const validCandidates = useMemo(() =>
    candidates.filter(c => c.sequence && c.sequence.length === seqLen),
    [candidates, seqLen]
  )

  const rows = useMemo<PositionRow[]>(() => {
    if (validCandidates.length === 0) return []
    const n = validCandidates.length

    return Array.from({ length: seqLen }, (_, pos) => {
      // Count AA frequency and collect ddG values per AA
      const aaCounts: Record<string, number> = {}
      const aaDdGs: Record<string, number[]> = {}

      for (const c of validCandidates) {
        const aa = c.sequence[pos]
        aaCounts[aa] = (aaCounts[aa] ?? 0) + 1
        if (!aaDdGs[aa]) aaDdGs[aa] = []
        aaDdGs[aa].push(c.ddG)
      }

      // Sort by frequency descending, take top 3
      const sorted = Object.entries(aaCounts)
        .sort(([, a], [, b]) => b - a)
        .slice(0, 3)

      const top: TopAA[] = sorted.map(([aa, count]) => ({
        aa,
        freq: count / n,
        avgDdG: aaDdGs[aa].reduce((s, v) => s + v, 0) / aaDdGs[aa].length,
      }))

      const allDdGs = validCandidates.map(c => c.ddG)
      const avgDdG = allDdGs.reduce((s, v) => s + v, 0) / allDdGs.length

      return { position: pos + 1, original: referenceSequence[pos], top, avgDdG }
    })
  }, [validCandidates, referenceSequence, seqLen])

  if (rows.length === 0) {
    return (
      <section className="card" aria-label="Position Enrichment">
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest mb-2">Position Enrichment</h2>
        <p className="text-xs text-slate-500">No valid sequences to analyze.</p>
      </section>
    )
  }

  // Find ddG range for color scaling
  const allDdGs = rows.flatMap(r => r.top.map(t => t.avgDdG))
  const minDdG = Math.min(...allDdGs)
  const maxDdG = Math.max(...allDdGs)

  function ddGColor(value: number): string {
    if (maxDdG === minDdG) return 'text-slate-300'
    const norm = (value - minDdG) / (maxDdG - minDdG) // 0=best(min), 1=worst(max)
    // Lower ddG = better = green, higher = red
    if (norm < 0.33) return 'text-green-400'
    if (norm < 0.66) return 'text-amber-400'
    return 'text-red-400'
  }

  function ddGBg(value: number): string {
    if (maxDdG === minDdG) return ''
    const norm = (value - minDdG) / (maxDdG - minDdG)
    if (norm < 0.33) return 'bg-green-500/10'
    if (norm < 0.66) return 'bg-amber-500/10'
    return 'bg-red-500/10'
  }

  return (
    <section className="card" aria-label="Position Enrichment">
      <div className="flex items-center gap-2 mb-3">
        <TableProperties className="w-4 h-4 text-slate-400" />
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
          Position Enrichment
        </h2>
      </div>

      <div className="overflow-x-auto">
        <table className="w-full text-xs">
          <thead>
            <tr className="border-b border-slate-700 text-slate-400 text-left">
              <th className="px-2 py-1.5 font-semibold">Pos</th>
              <th className="px-2 py-1.5 font-semibold">Ref</th>
              <th className="px-2 py-1.5 font-semibold">Top-1 (freq%)</th>
              <th className="px-2 py-1.5 font-semibold">Top-2</th>
              <th className="px-2 py-1.5 font-semibold">Top-3</th>
              <th className="px-2 py-1.5 font-semibold text-right">Avg ddG</th>
            </tr>
          </thead>
          <tbody>
            {rows.map(row => {
              const isFWKT = row.position >= 7 && row.position <= 10
              return (
                <tr key={row.position} className={`border-b border-slate-800/50 ${isFWKT ? 'bg-amber-500/5' : ''}`}>
                  <td className={`px-2 py-1.5 font-mono ${isFWKT ? 'text-amber-400 font-bold' : 'text-slate-400'}`}>
                    {row.position}
                  </td>
                  <td className="px-2 py-1.5 font-mono font-bold text-slate-300">
                    {row.original}
                  </td>
                  {[0, 1, 2].map(i => {
                    const t = row.top[i]
                    if (!t) return <td key={i} className="px-2 py-1.5 text-slate-600">-</td>
                    const isMutant = t.aa !== row.original
                    return (
                      <td key={i} className={`px-2 py-1.5 ${ddGBg(t.avgDdG)}`}>
                        <span className={`font-mono font-bold ${isMutant ? 'text-cyan-400' : 'text-slate-300'}`}>
                          {t.aa}
                        </span>
                        <span className="text-slate-500 ml-1">
                          {(t.freq * 100).toFixed(0)}%
                        </span>
                        <span className={`ml-1 font-mono ${ddGColor(t.avgDdG)}`}>
                          {t.avgDdG.toFixed(1)}
                        </span>
                      </td>
                    )
                  })}
                  <td className={`px-2 py-1.5 text-right font-mono ${ddGColor(row.avgDdG)}`}>
                    {row.avgDdG.toFixed(2)}
                  </td>
                </tr>
              )
            })}
          </tbody>
        </table>
      </div>

      <p className="text-[10px] text-slate-500 mt-2">
        Colors: <span className="text-green-400">green</span> = favorable ddG, <span className="text-amber-400">amber</span> = moderate, <span className="text-red-400">red</span> = unfavorable. FWKT pharmacophore positions highlighted.
      </p>
    </section>
  )
}
