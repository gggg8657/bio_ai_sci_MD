import { useEffect, useState } from 'react'
import { cn } from '../lib/utils'
import type { RiskItem, RiskPriority, RiskProbability, RiskImpact } from '../types'
import { RISK_ITEMS } from '../data/mockData'
import { Shield, AlertTriangle, X } from 'lucide-react'

const PROBABILITIES: RiskProbability[] = ['Low', 'Medium', 'High']
const IMPACTS: RiskImpact[] = ['Critical', 'Severe', 'Minor']

const PRIORITY_STYLES: Record<RiskPriority, { bg: string; text: string; border: string; badge: string }> = {
  P0: {
    bg: 'bg-red-500/10',
    text: 'text-red-300',
    border: 'border-red-500/30',
    badge: 'bg-red-500/20 text-red-300 border-red-500/40',
  },
  P1: {
    bg: 'bg-orange-500/10',
    text: 'text-orange-300',
    border: 'border-orange-500/30',
    badge: 'bg-orange-500/20 text-orange-300 border-orange-500/40',
  },
  P2: {
    bg: 'bg-yellow-500/10',
    text: 'text-yellow-300',
    border: 'border-yellow-500/30',
    badge: 'bg-yellow-500/20 text-yellow-300 border-yellow-500/40',
  },
  P3: {
    bg: 'bg-green-500/10',
    text: 'text-green-300',
    border: 'border-green-500/30',
    badge: 'bg-green-500/20 text-green-300 border-green-500/40',
  },
}

const CELL_BG: Record<string, string> = {
  'High-Critical':   'bg-red-950/60 border-red-500/20',
  'High-Severe':     'bg-orange-950/50 border-orange-500/20',
  'High-Minor':      'bg-yellow-950/40 border-yellow-600/20',
  'Medium-Critical': 'bg-orange-950/50 border-orange-500/20',
  'Medium-Severe':   'bg-yellow-950/40 border-yellow-600/20',
  'Medium-Minor':    'bg-slate-800/60 border-slate-700/40',
  'Low-Critical':    'bg-yellow-950/40 border-yellow-600/20',
  'Low-Severe':      'bg-slate-800/60 border-slate-700/40',
  'Low-Minor':       'bg-slate-900/60 border-slate-800/40',
}

interface RiskDetailModalProps {
  item: RiskItem
  onClose: () => void
}

function RiskDetailModal({ item, onClose }: RiskDetailModalProps) {
  const styles = PRIORITY_STYLES[item.priority]
  return (
    <div
      className="fixed inset-0 z-50 flex items-center justify-center p-4"
      role="dialog"
      aria-modal="true"
      aria-label={`Risk detail: ${item.label}`}
    >
      <div
        className="absolute inset-0 bg-slate-950/70 backdrop-blur-sm"
        onClick={onClose}
        aria-hidden="true"
      />
      <div className="relative bg-slate-900 border border-slate-700 rounded-xl p-5 max-w-sm w-full shadow-2xl animate-slide-in">
        <button
          onClick={onClose}
          className="absolute top-3 right-3 text-slate-500 hover:text-slate-300 transition-colors"
          aria-label="Close"
        >
          <X className="w-4 h-4" />
        </button>

        <div className="flex items-start gap-3 mb-3">
          <div className={cn('p-2 rounded-lg border', styles.bg, styles.border)}>
            <AlertTriangle className={cn('w-4 h-4', styles.text)} />
          </div>
          <div>
            <span className={cn('text-[10px] font-bold px-2 py-0.5 rounded-full border', styles.badge)}>
              {item.priority}
            </span>
            <h3 className="text-sm font-semibold text-slate-100 mt-1">{item.label}</h3>
          </div>
        </div>

        <p className="text-xs text-slate-400 leading-relaxed mb-3">{item.description}</p>

        <div className="grid grid-cols-2 gap-2 text-xs">
          <div className="bg-slate-800 rounded-lg p-2">
            <div className="text-slate-500 text-[10px] mb-0.5">Probability</div>
            <div className="font-semibold text-slate-200">{item.probability}</div>
          </div>
          <div className="bg-slate-800 rounded-lg p-2">
            <div className="text-slate-500 text-[10px] mb-0.5">Impact</div>
            <div className="font-semibold text-slate-200">{item.impact}</div>
          </div>
        </div>
      </div>
    </div>
  )
}

interface RiskBadgeProps {
  item: RiskItem
  onClick: () => void
}

function RiskBadge({ item, onClick }: RiskBadgeProps) {
  const styles = PRIORITY_STYLES[item.priority]
  return (
    <button
      onClick={onClick}
      className={cn(
        'inline-flex items-center px-1.5 py-0.5 rounded text-[10px] font-semibold border cursor-pointer transition-all duration-150 hover:scale-105 hover:shadow-lg text-left leading-tight',
        styles.badge
      )}
      aria-label={`${item.priority}: ${item.label}`}
      title={item.description}
    >
      {item.label}
    </button>
  )
}

export function RiskMatrix() {
  const [selectedRisk, setSelectedRisk] = useState<RiskItem | null>(null)

  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setSelectedRisk(null)
    }
    window.addEventListener('keydown', onKeyDown)
    return () => window.removeEventListener('keydown', onKeyDown)
  }, [])

  const getItems = (prob: RiskProbability, impact: RiskImpact): RiskItem[] =>
    RISK_ITEMS.filter(r => r.probability === prob && r.impact === impact)

  const counts: Record<RiskPriority, number> = {
    P0: RISK_ITEMS.filter(r => r.priority === 'P0').length,
    P1: RISK_ITEMS.filter(r => r.priority === 'P1').length,
    P2: RISK_ITEMS.filter(r => r.priority === 'P2').length,
    P3: RISK_ITEMS.filter(r => r.priority === 'P3').length,
  }

  return (
    <section className="card flex flex-col gap-3" aria-label="Risk Matrix">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
            Risk Matrix
          </h2>
          <p className="text-xs text-slate-500 mt-0.5">
            {RISK_ITEMS.length} risk scenarios &middot; click to view details
          </p>
        </div>
        <div className="flex gap-2">
          {(Object.entries(counts) as [RiskPriority, number][]).map(([p, count]) => (
            <div key={p} className="flex items-center gap-1">
              <span
                className={cn(
                  'text-[10px] font-bold px-1.5 py-0.5 rounded border',
                  PRIORITY_STYLES[p].badge
                )}
              >
                {p}
              </span>
              <span className="text-[10px] text-slate-500">{count}</span>
            </div>
          ))}
        </div>
      </div>

      {/* Matrix grid */}
      <div className="overflow-x-auto">
        <div className="min-w-[480px]">
          {/* Column headers (Probability) */}
          <div className="grid grid-cols-[80px_1fr_1fr_1fr] gap-1 mb-1">
            <div />
            {PROBABILITIES.map(prob => (
              <div key={prob} className="text-center text-[10px] font-semibold text-slate-500 py-1">
                {prob}
              </div>
            ))}
          </div>

          {/* Rows (Impact descending: Critical → Minor) */}
          <div className="flex gap-1">
            {/* Row labels */}
            <div className="flex flex-col gap-1 w-20 shrink-0">
              <div className="text-[10px] text-slate-600 text-center mb-1">
                Impact →<br />Prob ↓
              </div>
              {IMPACTS.map(impact => (
                <div
                  key={impact}
                  className="flex items-center justify-end pr-2 text-[10px] font-semibold text-slate-500"
                  style={{ minHeight: '80px' }}
                >
                  {impact}
                </div>
              ))}
            </div>

            {/* Cells */}
            <div className="flex-1 grid grid-cols-3 gap-1">
              {IMPACTS.map(impact =>
                PROBABILITIES.map(prob => {
                  const items = getItems(prob, impact)
                  const cellKey = `${prob}-${impact}`
                  return (
                    <div
                      key={cellKey}
                      className={cn(
                        'rounded-lg border p-2 min-h-[80px] flex flex-col gap-1',
                        CELL_BG[cellKey] ?? 'bg-slate-900 border-slate-800'
                      )}
                    >
                      {items.length === 0 ? (
                        <div className="flex-1 flex items-center justify-center">
                          <div className="w-1.5 h-1.5 rounded-full bg-slate-800" />
                        </div>
                      ) : (
                        <div className="flex flex-wrap gap-1">
                          {items.map(item => (
                            <RiskBadge
                              key={item.id}
                              item={item}
                              onClick={() => setSelectedRisk(item)}
                            />
                          ))}
                        </div>
                      )}
                    </div>
                  )
                })
              )}
            </div>
          </div>

          {/* Legend */}
          <div className="flex gap-3 mt-3 flex-wrap items-center">
            <Shield className="w-3 h-3 text-slate-600" />
            {(
              [
                { p: 'P0' as RiskPriority, label: 'Critical — immediate action' },
                { p: 'P1' as RiskPriority, label: 'High — plan mitigation' },
                { p: 'P2' as RiskPriority, label: 'Medium — monitor' },
                { p: 'P3' as RiskPriority, label: 'Low — accept' },
              ]
            ).map(({ p, label }) => (
              <div key={p} className="flex items-center gap-1.5">
                <span className={cn('text-[10px] font-bold px-1.5 py-0.5 rounded border', PRIORITY_STYLES[p].badge)}>
                  {p}
                </span>
                <span className="text-[10px] text-slate-500">{label}</span>
              </div>
            ))}
          </div>
        </div>
      </div>

      {/* Detail Modal */}
      {selectedRisk && (
        <RiskDetailModal
          item={selectedRisk}
          onClose={() => setSelectedRisk(null)}
        />
      )}
    </section>
  )
}
