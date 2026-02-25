# Iteration 1 Summary: sst14_mutdock_7000

            - **Run ID**: `sst14_mutdock_7000`
            - **Iteration**: 1
            - **생성 시각**: 2026-02-25 09:50 UTC
            - **생성 방식**: LLM (Qwen 2.5 7B)

            ## Summary

            This iteration evaluated six SSTR2 peptide binder candidates, all of which passed QC gates. However, structural confidence metrics (pLDDT) were uniformly low (0.0 across all candidates), raising concerns about model reliability despite strong binding energy predictions (ddG ranging from -8.5 to -40.2). The docking scores (0.00) suggest minimal conformational sampling, likely contributing to the poor structural confidence. While ddG values indicate favorable binding, the lack of structural validation highlights sampling limitations. Further investigation is required to resolve discrepancies between energetic predictions and structural quality.

            ## Recommendations

            - Prioritize sampling diversity to improve structural confidence metrics (pLDDT) in subsequent iterations.
- Refine docking protocols to enhance conformational sampling and resolve structural validation discrepancies.
- Focus on candidates with the highest ddG values (-40.2 to -27.7) while implementing additional structural validation steps.
- Investigate QC gate parameters to ensure selectivity criteria align with both energetic and structural reliability targets.