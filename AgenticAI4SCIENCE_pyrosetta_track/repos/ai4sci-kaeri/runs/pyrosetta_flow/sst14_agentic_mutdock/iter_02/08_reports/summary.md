# Iteration 2 Summary: sst14_mutdock_3000

            - **Run ID**: `sst14_mutdock_3000`
            - **Iteration**: 2
            - **생성 시각**: 2026-03-03 04:38 UTC
            - **생성 방식**: LLM (Qwen 2.5 7B)

            ## Summary

            This iteration evaluated a single candidate (iter02_cand003) with critical structural instability. The top candidate exhibited a pLDDT of 0.0, indicating complete loss of structural confidence, alongside a docking score of 0.00 and ddG of -34.6. Despite passing all QC gates, the severe structural degradation and docking failure suggest fundamental issues in model generation and refinement. The poor pass rate highlights the need for improved protocols to balance structural stability with binding affinity optimization. Further investigation is required to resolve the root causes of these failures.

            ## Recommendations

            - Refine docking protocol to address structural degradation in high-affinity candidates
- Implement stricter QC gates for pLDDT thresholds and docking score validation
- Prioritize structural stability optimization in model generation workflows
- Investigate ddG-score discrepancies to improve binding affinity prediction accuracy