import { useState, useMemo } from 'react'
import { X } from 'lucide-react'
import type { Agent, AgentReport, RosettaSubstep } from '../types'

// ── Node definitions matching Figure 1 from the paper ────────────────────────

interface FlowNode {
  id: string
  agentId?: string       // maps to Agent.id for status
  substepId?: string     // maps to RosettaSubstep.id for status (fallback)
  label: string
  subtitle: string
  x: number
  y: number
  color: string     // tailwind-compatible hex for SVG
  glowColor: string
}

interface FlowEdge {
  from: string
  to: string
  label: string
  type: 'solid' | 'dashed'
  color: string
}

const NODES: FlowNode[] = [
  { id: 'planner',        agentId: 'planner',                                label: 'Planner',           subtitle: 'Mutation strategy\nPrior-iteration feedback',   x: 120,  y: 60,  color: '#3b82f6', glowColor: '#60a5fa' },
  { id: 'candidate-gen',  substepId: 'step06_mutate',                        label: 'Candidate Gen',     subtitle: 'Sequence generation\nBLOSUM mutation',          x: 380,  y: 60,  color: '#3b82f6', glowColor: '#60a5fa' },
  { id: 'simulation',     substepId: 'step06_refine',                        label: 'Simulation',        subtitle: 'PyRosetta FlexPepDock\nddG scoring',             x: 640,  y: 60,  color: '#3b82f6', glowColor: '#60a5fa' },
  { id: 'qc-ranker',      agentId: 'qc-ranker', substepId: 'step06_qc',     label: 'QC Ranker',         subtitle: 'ddG & clash gates\nCandidate ranking',           x: 640,  y: 220, color: '#8b5cf6', glowColor: '#a78bfa' },
  { id: 'reporter',       agentId: 'reporter',  substepId: 'step06_reporter',label: 'Reporter',          subtitle: 'Iteration artifacts\nRanking summary',           x: 380,  y: 220, color: '#8b5cf6', glowColor: '#a78bfa' },
  { id: 'critic',         agentId: 'critic',    substepId: 'step06_critic',  label: 'Critic',            subtitle: 'Hypothesis review\nProposed changes',            x: 120,  y: 220, color: '#8b5cf6', glowColor: '#a78bfa' },
]

const NODE_W = 160
const NODE_H = 64

const EDGES: FlowEdge[] = [
  { from: 'planner',       to: 'candidate-gen',  label: 'Mutation strategy',          type: 'solid',  color: '#3b82f6' },
  { from: 'candidate-gen', to: 'simulation',      label: 'Mutant candidates',          type: 'solid',  color: '#3b82f6' },
  { from: 'simulation',    to: 'qc-ranker',       label: 'ddG & clash scores',         type: 'solid',  color: '#3b82f6' },
  { from: 'qc-ranker',     to: 'reporter',        label: 'Ranked candidates',          type: 'dashed', color: '#8b5cf6' },
  { from: 'reporter',      to: 'critic',          label: 'Iteration report',           type: 'dashed', color: '#8b5cf6' },
  { from: 'critic',        to: 'planner',         label: 'Feedback & Iteration Context', type: 'dashed', color: '#f59e0b' },
]

// ── Helpers ──────────────────────────────────────────────────────────────────

function nodeById(id: string): FlowNode {
  return NODES.find(n => n.id === id)!
}

function getEdgePath(edge: FlowEdge): { path: string; labelX: number; labelY: number } {
  const src = nodeById(edge.from)
  const dst = nodeById(edge.to)

  // Horizontal edges (same y)
  if (src.y === dst.y) {
    const y = src.y + NODE_H / 2
    const x1 = src.x + NODE_W
    const x2 = dst.x
    return {
      path: `M ${x1} ${y} L ${x2} ${y}`,
      labelX: (x1 + x2) / 2,
      labelY: y - 10,
    }
  }

  // Vertical edge on right side: simulation -> qc-ranker
  if (edge.from === 'simulation' && edge.to === 'qc-ranker') {
    const x = src.x + NODE_W / 2
    const y1 = src.y + NODE_H
    const y2 = dst.y
    return {
      path: `M ${x} ${y1} L ${x} ${y2}`,
      labelX: x + 14,
      labelY: (y1 + y2) / 2,
    }
  }

  // Feedback loop: critic -> planner (left side, going up)
  if (edge.from === 'critic' && edge.to === 'planner') {
    const x = src.x + NODE_W / 2
    const y1 = src.y
    const y2 = dst.y + NODE_H
    return {
      path: `M ${x} ${y1} L ${x} ${y2}`,
      labelX: x - 14,
      labelY: (y1 + y2) / 2,
    }
  }

  // Fallback: straight line
  const x1 = src.x + NODE_W / 2
  const y1 = src.y + NODE_H / 2
  const x2 = dst.x + NODE_W / 2
  const y2 = dst.y + NODE_H / 2
  return {
    path: `M ${x1} ${y1} L ${x2} ${y2}`,
    labelX: (x1 + x2) / 2,
    labelY: (y1 + y2) / 2 - 8,
  }
}

function getArrowEnd(edge: FlowEdge): { x: number; y: number; angle: number } {
  const src = nodeById(edge.from)
  const dst = nodeById(edge.to)

  if (src.y === dst.y) {
    // Horizontal: arrow at left edge of destination
    return { x: dst.x, y: dst.y + NODE_H / 2, angle: 0 }
  }
  if (edge.from === 'simulation' && edge.to === 'qc-ranker') {
    return { x: dst.x + NODE_W / 2, y: dst.y, angle: 90 }
  }
  if (edge.from === 'critic' && edge.to === 'planner') {
    return { x: dst.x + NODE_W / 2, y: dst.y + NODE_H, angle: -90 }
  }
  return { x: dst.x + NODE_W / 2, y: dst.y, angle: 90 }
}

// ── Detail Panel ────────────────────────────────────────────────────────────

function DetailPanel({ agent, onClose }: { agent: Agent; onClose: () => void }) {
  return (
    <div className="absolute right-4 top-4 z-20 w-80 max-h-[340px] overflow-y-auto bg-slate-900 border border-slate-700 rounded-xl shadow-2xl shadow-black/40 animate-slide-in">
      <div className="flex items-center justify-between px-4 py-2.5 border-b border-slate-800">
        <div className="flex items-center gap-2">
          <span className={`w-2 h-2 rounded-full ${
            agent.status === 'active' ? 'bg-green-400 animate-ping-slow' :
            agent.status === 'error' ? 'bg-red-400' : 'bg-slate-500'
          }`} />
          <span className="text-sm font-semibold text-slate-100">{agent.name}</span>
          <span className={`text-[10px] px-1.5 py-0.5 rounded-full font-semibold ${
            agent.status === 'active' ? 'bg-green-500/15 text-green-400' :
            agent.status === 'error' ? 'bg-red-500/15 text-red-400' : 'bg-slate-800 text-slate-500'
          }`}>
            {agent.status}
          </span>
        </div>
        <button onClick={onClose} className="text-slate-500 hover:text-slate-300 transition-colors p-1 -mr-1">
          <X className="w-4 h-4" />
        </button>
      </div>

      <div className="px-4 py-3 space-y-3">
        {/* Last message */}
        <div>
          <span className="text-[10px] text-slate-500 font-semibold uppercase tracking-wide">Latest Message</span>
          <p className="text-[11px] text-slate-300 mt-1 font-mono leading-relaxed bg-slate-800/60 rounded-md px-2 py-1.5">
            {agent.lastMessage || 'No messages yet'}
          </p>
        </div>

        {/* Report */}
        {agent.report && <ReportDisplay report={agent.report} />}
      </div>
    </div>
  )
}

function ReportDisplay({ report }: { report: AgentReport }) {
  if (report.type === 'plan') {
    return (
      <div className="space-y-1.5">
        <span className="text-[10px] text-yellow-400 font-semibold uppercase tracking-wide">Planner Hypothesis</span>
        {report.hypothesis && (
          <p className="text-[11px] text-slate-300 font-mono leading-relaxed bg-slate-800/60 rounded-md px-2 py-1.5 whitespace-pre-wrap">
            {report.hypothesis}
          </p>
        )}
        {report.strategy && (
          <div>
            <span className="text-[10px] text-slate-500">Strategy: </span>
            <span className="text-[11px] text-slate-400">{report.strategy}</span>
          </div>
        )}
      </div>
    )
  }

  if (report.type === 'critic') {
    return (
      <div className="space-y-1.5">
        <span className="text-[10px] text-purple-400 font-semibold uppercase tracking-wide">Critic Hypothesis</span>
        {report.hypothesis && (
          <p className="text-[11px] text-slate-300 font-mono leading-relaxed bg-slate-800/60 rounded-md px-2 py-1.5 whitespace-pre-wrap">
            {report.hypothesis}
          </p>
        )}
        {report.proposed_changes && report.proposed_changes.length > 0 && (
          <div className="space-y-1">
            <span className="text-[10px] text-slate-500 font-semibold uppercase tracking-wide">Proposed Changes</span>
            {report.proposed_changes.map((ch, i) => (
              <div key={i} className="bg-slate-800/60 rounded-md px-2 py-1.5 text-[10px]">
                <span className="text-slate-300 font-semibold">{ch.parameter}: </span>
                <span className="text-red-400 line-through">{ch.old}</span>
                <span className="text-slate-500"> → </span>
                <span className="text-green-400">{ch.new}</span>
                <p className="text-slate-500 mt-0.5">{ch.rationale}</p>
              </div>
            ))}
          </div>
        )}
      </div>
    )
  }

  if (report.type === 'reporter') {
    return (
      <div className="space-y-1.5">
        <span className="text-[10px] text-cyan-400 font-semibold uppercase tracking-wide">Reporter Summary</span>
        {report.summary && (
          <pre className="text-[11px] text-slate-300 font-mono leading-relaxed bg-slate-800/60 rounded-md px-2 py-1.5 whitespace-pre-wrap break-words">
            {report.summary}
          </pre>
        )}
      </div>
    )
  }

  return null
}

// ── Main Component ──────────────────────────────────────────────────────────

interface AgentFlowDiagramProps {
  agents: Agent[]
  rosettaSubsteps?: RosettaSubstep[]
  iteration: number
  totalIterations: number
}

export function AgentFlowDiagram({ agents, rosettaSubsteps = [], iteration, totalIterations }: AgentFlowDiagramProps) {
  const [selectedNodeId, setSelectedNodeId] = useState<string | null>(null)

  // Build agentId -> Agent lookup
  const agentMap = useMemo(() => {
    const map: Record<string, Agent> = {}
    for (const a of agents) {
      map[a.id] = a
    }
    return map
  }, [agents])

  // Build substepId -> RosettaSubstep lookup
  const substepMap = useMemo(() => {
    const map: Record<string, RosettaSubstep> = {}
    for (const s of rosettaSubsteps) {
      map[s.id] = s
    }
    return map
  }, [rosettaSubsteps])

  // Find the selected agent for the detail panel
  const selectedAgent = useMemo(() => {
    if (!selectedNodeId) return null
    const node = NODES.find(n => n.id === selectedNodeId)
    if (!node) return null
    if (node.agentId) return agentMap[node.agentId] ?? null
    return null
  }, [selectedNodeId, agentMap])

  const getNodeStatus = (node: FlowNode): 'active' | 'completed' | 'error' | 'idle' => {
    // Check agent status first
    if (node.agentId) {
      const agent = agentMap[node.agentId]
      if (agent?.status === 'active') return 'active'
      if (agent?.status === 'error') return 'error'
    }
    // Fallback to substep status
    if (node.substepId) {
      const substep = substepMap[node.substepId]
      if (substep?.status === 'running') return 'active'
      if (substep?.status === 'completed') return 'completed'
      if (substep?.status === 'failed') return 'error'
    }
    return 'idle'
  }

  const SVG_W = 800
  const SVG_H = 300

  return (
    <section className="card relative overflow-hidden" aria-label="Agent Flow Diagram">
      {/* Header */}
      <div className="flex items-center justify-between mb-3">
        <h2 className="text-sm font-semibold text-slate-400 uppercase tracking-widest">
          Agent Flow Diagram
        </h2>
        <div className="flex items-center gap-3">
          {/* Legend */}
          <div className="hidden sm:flex items-center gap-3 text-[10px] text-slate-500">
            <span className="flex items-center gap-1">
              <span className="w-4 h-0 border-t-2 border-blue-500 inline-block" /> Generation
            </span>
            <span className="flex items-center gap-1">
              <span className="w-4 h-0 border-t-2 border-dashed border-purple-500 inline-block" /> Evaluation
            </span>
            <span className="flex items-center gap-1">
              <span className="w-4 h-0 border-t-2 border-dashed border-amber-500 inline-block" /> Feedback
            </span>
          </div>
          {/* Iteration badge */}
          <div className="flex items-center gap-1.5 bg-slate-800 border border-slate-700 rounded-lg px-2.5 py-1">
            <span className="text-[10px] text-slate-500">Iteration</span>
            <span className="text-sm font-bold text-blue-400 font-mono">{iteration}</span>
            <span className="text-[10px] text-slate-600">/ {totalIterations}</span>
          </div>
        </div>
      </div>

      {/* SVG diagram */}
      <div className="w-full overflow-x-auto">
        <svg
          viewBox={`0 0 ${SVG_W} ${SVG_H}`}
          className="w-full min-w-[600px]"
          style={{ height: 'auto', maxHeight: '380px' }}
        >
          <defs>
            {/* Arrow markers */}
            <marker id="arrow-blue" viewBox="0 0 10 8" refX="9" refY="4" markerWidth="8" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 0 L 10 4 L 0 8 z" fill="#3b82f6" />
            </marker>
            <marker id="arrow-purple" viewBox="0 0 10 8" refX="9" refY="4" markerWidth="8" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 0 L 10 4 L 0 8 z" fill="#8b5cf6" />
            </marker>
            <marker id="arrow-amber" viewBox="0 0 10 8" refX="9" refY="4" markerWidth="8" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 0 L 10 4 L 0 8 z" fill="#f59e0b" />
            </marker>

            {/* Glow filters for active nodes */}
            <filter id="glow-blue" x="-30%" y="-30%" width="160%" height="160%">
              <feGaussianBlur stdDeviation="6" result="blur" />
              <feFlood floodColor="#3b82f6" floodOpacity="0.4" />
              <feComposite in2="blur" operator="in" />
              <feMerge>
                <feMergeNode />
                <feMergeNode in="SourceGraphic" />
              </feMerge>
            </filter>
            <filter id="glow-purple" x="-30%" y="-30%" width="160%" height="160%">
              <feGaussianBlur stdDeviation="6" result="blur" />
              <feFlood floodColor="#8b5cf6" floodOpacity="0.4" />
              <feComposite in2="blur" operator="in" />
              <feMerge>
                <feMergeNode />
                <feMergeNode in="SourceGraphic" />
              </feMerge>
            </filter>
            <filter id="glow-red" x="-30%" y="-30%" width="160%" height="160%">
              <feGaussianBlur stdDeviation="6" result="blur" />
              <feFlood floodColor="#ef4444" floodOpacity="0.4" />
              <feComposite in2="blur" operator="in" />
              <feMerge>
                <feMergeNode />
                <feMergeNode in="SourceGraphic" />
              </feMerge>
            </filter>

            {/* Animated dash for data flow */}
            <style>{`
              @keyframes dash-flow {
                to { stroke-dashoffset: -20; }
              }
              .edge-flow {
                animation: dash-flow 1.2s linear infinite;
              }
              @keyframes node-pulse {
                0%, 100% { opacity: 1; }
                50% { opacity: 0.7; }
              }
              .node-active-pulse {
                animation: node-pulse 2s ease-in-out infinite;
              }
            `}</style>
          </defs>

          {/* Edges */}
          {EDGES.map(edge => {
            const { path, labelX, labelY } = getEdgePath(edge)
            const markerId = edge.color === '#3b82f6' ? 'arrow-blue' : edge.color === '#f59e0b' ? 'arrow-amber' : 'arrow-purple'
            const isVertical = (edge.from === 'simulation' && edge.to === 'qc-ranker') || (edge.from === 'critic' && edge.to === 'planner')
            const textAnchor = isVertical
              ? (edge.from === 'critic' ? 'end' : 'start')
              : 'middle'

            return (
              <g key={`${edge.from}-${edge.to}`}>
                {/* Animated flow indicator (subtle dashed overlay) */}
                <path
                  d={path}
                  fill="none"
                  stroke={edge.color}
                  strokeWidth={1.5}
                  strokeDasharray={edge.type === 'dashed' ? '6 4' : 'none'}
                  strokeOpacity={0.6}
                  markerEnd={`url(#${markerId})`}
                />
                {/* Animated particles on top */}
                <path
                  d={path}
                  fill="none"
                  stroke={edge.color}
                  strokeWidth={2}
                  strokeDasharray="4 16"
                  strokeOpacity={0.9}
                  className="edge-flow"
                />

                {/* Edge label */}
                <text
                  x={labelX}
                  y={labelY}
                  textAnchor={textAnchor}
                  className="text-[8px]"
                  fill="#94a3b8"
                  fontFamily="system-ui, sans-serif"
                  fontSize="8"
                >
                  {edge.label}
                </text>
              </g>
            )
          })}

          {/* Nodes */}
          {NODES.map(node => {
            const status = getNodeStatus(node)
            const isActive = status === 'active'
            const isCompleted = status === 'completed'
            const isError = status === 'error'
            const isSelected = selectedNodeId === node.id

            const fillColor = isError ? '#1e1115' : isActive ? '#0c1929' : isCompleted ? '#0a1a12' : '#0f172a'
            const strokeColor = isError ? '#ef4444' : isActive ? node.glowColor : isCompleted ? '#4ade80' : isSelected ? node.color : '#334155'
            const filterAttr = isActive ? `url(#glow-${node.color === '#3b82f6' ? 'blue' : 'purple'})` : isError ? 'url(#glow-red)' : undefined

            return (
              <g
                key={node.id}
                className={`cursor-pointer ${isActive ? 'node-active-pulse' : ''}`}
                onClick={() => setSelectedNodeId(selectedNodeId === node.id ? null : node.id)}
                role="button"
                tabIndex={0}
                aria-label={`${node.label}: ${status}`}
              >
                {/* Node box */}
                <rect
                  x={node.x}
                  y={node.y}
                  width={NODE_W}
                  height={NODE_H}
                  rx={10}
                  ry={10}
                  fill={fillColor}
                  stroke={strokeColor}
                  strokeWidth={isActive || isSelected ? 2 : 1}
                  filter={filterAttr}
                />

                {/* Status dot */}
                <circle
                  cx={node.x + 14}
                  cy={node.y + 16}
                  r={4}
                  fill={isError ? '#ef4444' : isActive ? '#4ade80' : isCompleted ? '#22d3ee' : '#64748b'}
                >
                  {isActive && (
                    <animate attributeName="opacity" values="1;0.4;1" dur="1.5s" repeatCount="indefinite" />
                  )}
                </circle>

                {/* Agent label */}
                <text
                  x={node.x + 26}
                  y={node.y + 20}
                  fill={isError ? '#fca5a5' : '#e2e8f0'}
                  fontFamily="system-ui, sans-serif"
                  fontSize="12"
                  fontWeight="600"
                >
                  {node.label}
                </text>

                {/* Subtitle (line 1) */}
                <text
                  x={node.x + 14}
                  y={node.y + 38}
                  fill="#64748b"
                  fontFamily="system-ui, sans-serif"
                  fontSize="8"
                >
                  {node.subtitle.split('\n')[0]}
                </text>
                {/* Subtitle (line 2) */}
                {node.subtitle.split('\n')[1] && (
                  <text
                    x={node.x + 14}
                    y={node.y + 50}
                    fill="#64748b"
                    fontFamily="system-ui, sans-serif"
                    fontSize="8"
                  >
                    {node.subtitle.split('\n')[1]}
                  </text>
                )}

                {/* Click hint (small icon area) */}
                <text
                  x={node.x + NODE_W - 14}
                  y={node.y + 16}
                  fill="#475569"
                  fontFamily="system-ui, sans-serif"
                  fontSize="10"
                  textAnchor="end"
                >
                  {isSelected ? '−' : '+'}
                </text>
              </g>
            )
          })}

          {/* Pipeline flow labels */}
          <text x={380} y={25} textAnchor="middle" fill="#3b82f6" fontSize="9" fontWeight="600" fontFamily="system-ui, sans-serif" opacity={0.6}>
            Generation Pipeline
          </text>
          <text x={380} y={SVG_H - 8} textAnchor="middle" fill="#8b5cf6" fontSize="9" fontWeight="600" fontFamily="system-ui, sans-serif" opacity={0.6}>
            Evaluation Pipeline
          </text>
        </svg>
      </div>

      {/* Detail panel (overlay) */}
      {selectedAgent && (
        <DetailPanel agent={selectedAgent} onClose={() => setSelectedNodeId(null)} />
      )}
    </section>
  )
}
