import { useState, useEffect, useRef, useMemo } from 'react'
import type { Candidate, AdmetFullResult } from '../types'

export interface UseAdmetBatchReturn {
  admetData: Map<string, AdmetFullResult>
}

export function useAdmetBatch(candidates: Candidate[]): UseAdmetBatchReturn {
  const [admetData, setAdmetData] = useState<Map<string, AdmetFullResult>>(new Map())
  const admetFetchedRef = useRef<string>('')

  const uniqueSequences = useMemo(
    () => [...new Set(candidates.map(c => c.sequence).filter(Boolean))].sort(),
    [candidates],
  )
  const seqKey = uniqueSequences.join(',')

  useEffect(() => {
    if (uniqueSequences.length === 0 || seqKey === admetFetchedRef.current) return
    admetFetchedRef.current = seqKey

    const controller = new AbortController()
    fetch('/api/admet/batch', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ sequences: uniqueSequences }),
      signal: controller.signal,
    })
      .then(r => r.ok ? r.json() : null)
      .then(data => {
        if (!data?.results) return
        const map = new Map<string, AdmetFullResult>()
        for (const r of data.results as AdmetFullResult[]) {
          if (r.sequence) map.set(r.sequence, r)
        }
        setAdmetData(map)
      })
      .catch(() => { /* ADMET fetch failed or aborted */ })

    return () => controller.abort()
  }, [seqKey, uniqueSequences])

  return { admetData }
}
