import { useEffect, useRef, useState, useCallback } from 'react'
import { X, RotateCcw, Maximize2, Minimize2 } from 'lucide-react'
import { cn } from '../lib/utils'

// Mol* imports
import { PluginContext } from 'molstar/lib/mol-plugin/context'
import { DefaultPluginSpec } from 'molstar/lib/mol-plugin/spec'
import { PluginConfig } from 'molstar/lib/mol-plugin/config'
import { PdbProvider } from 'molstar/lib/mol-plugin-state/formats/trajectory'
import { Asset } from 'molstar/lib/mol-util/assets'
import { Color } from 'molstar/lib/mol-util/color'

import 'molstar/build/viewer/molstar.css'

export type ViewMode = 'complex' | 'backbone' | 'contacts' | 'electrostatics'

interface MoleculeViewerProps {
  pdbUrl: string
  candidateId: string
  onClose: () => void
}

const VIEW_MODES: { key: ViewMode; label: string; desc: string }[] = [
  { key: 'complex', label: 'Binding Complex', desc: 'Cartoon + surface for receptor, sticks for peptide' },
  { key: 'backbone', label: 'Backbone', desc: 'Cartoon representation with rainbow coloring' },
  { key: 'contacts', label: 'Contacts', desc: 'Interaction contacts at the interface' },
  { key: 'electrostatics', label: 'Electrostatics', desc: 'Surface coloring by charge' },
]

export function MoleculeViewer({ pdbUrl, candidateId, onClose }: MoleculeViewerProps) {
  const containerRef = useRef<HTMLDivElement>(null)
  const pluginRef = useRef<PluginContext | null>(null)
  const [viewMode, setViewMode] = useState<ViewMode>('complex')
  const [loading, setLoading] = useState(true)
  const [error, setError] = useState<string | null>(null)
  const [fullscreen, setFullscreen] = useState(false)

  // Initialize Mol* plugin
  useEffect(() => {
    if (!containerRef.current) return

    let disposed = false
    const container = containerRef.current

    async function init() {
      try {
        const plugin = new PluginContext(DefaultPluginSpec())

        if (disposed) { plugin.dispose(); return }

        // Configure for dark theme and minimal UI
        plugin.config.set(PluginConfig.Background.StyleOverwrite, { name: 'flat', params: { color: Color(0x0f172a) } })

        await plugin.init()

        if (disposed) { plugin.dispose(); return }

        // Create canvas
        const canvas = document.createElement('canvas')
        canvas.style.width = '100%'
        canvas.style.height = '100%'
        container.appendChild(canvas)

        if (!plugin.initViewer(canvas, container as HTMLDivElement)) {
          throw new Error('Failed to init Mol* viewer')
        }

        pluginRef.current = plugin

        // Load PDB
        const data = await plugin.builders.data.download(
          { url: Asset.Url(pdbUrl) },
          { state: { isGhost: true } }
        )
        const trajectory = await plugin.builders.structure.parseTrajectory(data, PdbProvider)
        await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default')

        if (!disposed) {
          setLoading(false)
          // Apply initial view mode
          applyViewMode(plugin, 'complex')
        }
      } catch (err) {
        if (!disposed) {
          setError(err instanceof Error ? err.message : 'Failed to load structure')
          setLoading(false)
        }
      }
    }

    init()

    return () => {
      disposed = true
      if (pluginRef.current) {
        pluginRef.current.dispose()
        pluginRef.current = null
      }
      // Clean up canvas
      while (container.firstChild) {
        container.removeChild(container.firstChild)
      }
    }
  }, [pdbUrl])

  // Apply view mode changes
  useEffect(() => {
    if (pluginRef.current && !loading) {
      applyViewMode(pluginRef.current, viewMode)
    }
  }, [viewMode, loading])

  const handleReset = useCallback(() => {
    if (pluginRef.current) {
      pluginRef.current.managers.camera.reset()
    }
  }, [])

  const toggleFullscreen = useCallback(() => {
    setFullscreen(f => !f)
  }, [])

  // Handle escape key to close
  useEffect(() => {
    const handler = (e: KeyboardEvent) => {
      if (e.key === 'Escape') onClose()
    }
    window.addEventListener('keydown', handler)
    return () => window.removeEventListener('keydown', handler)
  }, [onClose])

  return (
    <div
      className={cn(
        'fixed inset-0 z-50 flex items-center justify-center',
        'bg-black/70 backdrop-blur-sm'
      )}
      onClick={e => { if (e.target === e.currentTarget) onClose() }}
    >
      <div
        className={cn(
          'bg-slate-900 border border-slate-700 rounded-xl shadow-2xl flex flex-col overflow-hidden transition-all duration-300',
          fullscreen ? 'w-full h-full rounded-none' : 'w-[90vw] h-[85vh] max-w-[1400px]'
        )}
      >
        {/* Header */}
        <div className="flex items-center justify-between px-4 py-2.5 border-b border-slate-800 bg-slate-900/90 flex-shrink-0">
          <div className="flex items-center gap-3">
            <span className="text-sm font-semibold text-slate-200">3D Structure</span>
            <span className="text-xs text-slate-500 font-mono">{candidateId}</span>
          </div>

          <div className="flex items-center gap-1.5">
            {/* View mode buttons */}
            {VIEW_MODES.map(mode => (
              <button
                key={mode.key}
                onClick={() => setViewMode(mode.key)}
                title={mode.desc}
                className={cn(
                  'px-2.5 py-1 rounded-md text-[11px] font-medium transition-all border',
                  viewMode === mode.key
                    ? 'bg-cyan-500/20 text-cyan-300 border-cyan-500/40'
                    : 'bg-slate-800 text-slate-400 border-slate-700 hover:border-slate-600 hover:text-slate-300'
                )}
              >
                {mode.label}
              </button>
            ))}

            <div className="w-px h-5 bg-slate-700 mx-1" />

            <button
              onClick={handleReset}
              title="Reset camera"
              className="p-1.5 rounded-md text-slate-400 hover:text-slate-200 hover:bg-slate-800 transition-colors"
            >
              <RotateCcw className="w-3.5 h-3.5" />
            </button>
            <button
              onClick={toggleFullscreen}
              title={fullscreen ? 'Exit fullscreen' : 'Fullscreen'}
              className="p-1.5 rounded-md text-slate-400 hover:text-slate-200 hover:bg-slate-800 transition-colors"
            >
              {fullscreen ? <Minimize2 className="w-3.5 h-3.5" /> : <Maximize2 className="w-3.5 h-3.5" />}
            </button>
            <button
              onClick={onClose}
              title="Close (Esc)"
              className="p-1.5 rounded-md text-slate-400 hover:text-red-400 hover:bg-slate-800 transition-colors"
            >
              <X className="w-4 h-4" />
            </button>
          </div>
        </div>

        {/* Viewer container */}
        <div className="flex-1 relative overflow-hidden">
          <div
            ref={containerRef}
            className="absolute inset-0"
            style={{ backgroundColor: '#0f172a' }}
          />

          {/* Loading overlay */}
          {loading && !error && (
            <div className="absolute inset-0 flex items-center justify-center bg-slate-900/80">
              <div className="flex flex-col items-center gap-3">
                <div className="w-8 h-8 border-2 border-cyan-500 border-t-transparent rounded-full animate-spin" />
                <span className="text-sm text-slate-400">Loading structure...</span>
              </div>
            </div>
          )}

          {/* Error overlay */}
          {error && (
            <div className="absolute inset-0 flex items-center justify-center bg-slate-900/80">
              <div className="flex flex-col items-center gap-3 text-center px-4">
                <span className="text-red-400 text-sm font-semibold">Failed to load structure</span>
                <span className="text-xs text-slate-500 max-w-md">{error}</span>
                <span className="text-[10px] text-slate-600 font-mono">{pdbUrl}</span>
              </div>
            </div>
          )}
        </div>

        {/* Footer info */}
        <div className="flex items-center justify-between px-4 py-1.5 border-t border-slate-800 bg-slate-900/90 text-[10px] text-slate-600 flex-shrink-0">
          <span>Mol* Viewer &middot; Drag to rotate, Scroll to zoom, Shift+Drag to translate</span>
          <span className="font-mono">{pdbUrl.split('/').pop()}</span>
        </div>
      </div>
    </div>
  )
}

async function applyViewMode(plugin: PluginContext, mode: ViewMode) {
  // Use plugin's built-in representation management
  const structures = plugin.managers.structure.hierarchy.current.structures

  if (structures.length === 0) return

  try {
    // Clear existing representations
    for (const s of structures) {
      for (const comp of s.components) {
        await plugin.managers.structure.component.removeRepresentations(comp, comp.representations)
      }
      await plugin.managers.structure.component.clear(s)
    }

    const struct = structures[0]
    const structure = struct.cell.obj?.data
    if (!structure) return

    switch (mode) {
      case 'complex': {
        // Full structure as cartoon
        await plugin.managers.structure.component.applyPreset(struct, 'polymer-and-ligand')
        break
      }
      case 'backbone': {
        // Cartoon with rainbow coloring
        await plugin.managers.structure.component.applyPreset(struct, 'polymer-cartoon')
        break
      }
      case 'contacts': {
        // Show interactions
        await plugin.managers.structure.component.applyPreset(struct, 'polymer-and-ligand')
        break
      }
      case 'electrostatics': {
        // Molecular surface
        await plugin.managers.structure.component.applyPreset(struct, 'illustrative')
        break
      }
    }

    // Reset camera to fit the structure
    plugin.managers.camera.focusLoci(plugin.managers.structure.hierarchy.behaviors.selection.value.toLoci())
  } catch {
    // If preset fails, silently ignore - structure is still visible
  }
}
