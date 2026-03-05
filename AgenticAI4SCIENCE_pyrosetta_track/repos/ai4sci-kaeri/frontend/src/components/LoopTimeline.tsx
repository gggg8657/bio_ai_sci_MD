import type { TimelineEvent } from '../types'

function eventPill(status: string): string {
  if (status === 'completed') return 'bg-green-500/15 text-green-300 border-green-500/40'
  if (status === 'running') return 'bg-blue-500/15 text-blue-300 border-blue-500/40'
  if (status === 'failed') return 'bg-red-500/15 text-red-300 border-red-500/40'
  return 'bg-slate-700/40 text-slate-400 border-slate-600/40'
}

export function LoopTimeline({ events }: { events: TimelineEvent[] }) {
  const grouped = events.reduce<Record<number, TimelineEvent[]>>((acc, event) => {
    if (!acc[event.iteration]) acc[event.iteration] = []
    acc[event.iteration].push(event)
    return acc
  }, {})
  const iterations = Object.keys(grouped).map(Number).sort((a, b) => a - b)

  return (
    <div className="space-y-3">
      {iterations.map(iter => {
        const iterEvents = grouped[iter]
        const parentEvents: TimelineEvent[] = []
        const refineChildren: TimelineEvent[] = []
        for (const ev of iterEvents) {
          if (ev.stage.startsWith('rosetta.refine.')) {
            refineChildren.push(ev)
          } else {
            parentEvents.push(ev)
          }
        }

        const nDone = refineChildren.filter(c => c.status === 'completed').length
        const nFailed = refineChildren.filter(c => c.status === 'failed').length
        const nRunning = refineChildren.filter(c => c.status === 'running').length
        const nTotal = refineChildren.length

        return (
          <details key={iter} className="border border-slate-800 rounded-lg p-3" open={iter === iterations[iterations.length - 1]}>
            <summary className="cursor-pointer text-xs text-slate-300 font-semibold mb-2">
              Iteration {iter}
              {nTotal > 0 && (
                <span className="ml-2 text-[10px] text-slate-400 font-normal">
                  ({nDone}/{nTotal} docked{nFailed > 0 ? `, ${nFailed} failed` : ''}{nRunning > 0 ? `, ${nRunning} running` : ''})
                </span>
              )}
            </summary>
            <div className="space-y-1 mt-2">
              {parentEvents.map((event, idx) => {
                const isRefineParent = event.stage === 'rosetta.refine'
                return (
                  <div key={`${event.ts}-${idx}`}>
                    <div className="flex items-center gap-2 text-xs">
                      <span className="text-slate-700 select-none">├─</span>
                      <span className={`px-2 py-0.5 rounded-full border font-semibold text-[10px] ${eventPill(event.status)}`}>
                        {event.status.toUpperCase()}
                      </span>
                      <span className="text-slate-300 font-mono">{event.stage}</span>
                      {event.message && <span className="text-slate-400 truncate max-w-[400px]">{event.message}</span>}
                    </div>
                    {isRefineParent && refineChildren.length > 0 && (
                      <div className="ml-6 mt-1 space-y-0.5">
                        {refineChildren.map((child, cidx) => {
                          const candId = child.stage.replace('rosetta.refine.', '')
                          const isLast = cidx === refineChildren.length - 1
                          return (
                            <div key={`${child.ts}-${cidx}`} className="flex items-center gap-2 text-xs">
                              <span className="text-slate-700 select-none">{isLast ? '└─' : '├─'}</span>
                              <span className={`px-1.5 py-0.5 rounded-full border font-semibold text-[10px] ${eventPill(child.status)}`}>
                                {child.status === 'completed' ? '✓' : child.status === 'failed' ? '✗' : child.status === 'running' ? '⟳' : '·'}
                              </span>
                              <span className="text-slate-400 font-mono text-[10px]">{candId}</span>
                              {child.message && (
                                <span className={`truncate max-w-[350px] text-[10px] ${
                                  child.status === 'failed' ? 'text-red-400' : child.status === 'completed' ? 'text-green-400/70' : 'text-slate-400'
                                }`}>
                                  {child.message.replace(`${candId}: `, '')}
                                </span>
                              )}
                            </div>
                          )
                        })}
                      </div>
                    )}
                  </div>
                )
              })}
            </div>
          </details>
        )
      })}
    </div>
  )
}
