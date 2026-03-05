# Iteration 2 Summary: sst14_mutdock_1000

            - **Run ID**: `sst14_mutdock_1000`
            - **Iteration**: 2
            - **생성 시각**: 2026-03-05 12:50 UTC
            - **생성 방식**: LLM (Qwen 2.5 7B)

            ## Summary

            This iteration evaluated 7 candidate peptide binders for SSTR2 targeting. All candidates passed QC gates, but structural integrity issues were observed across the entire cohort. Notably, all top candidates exhibited pLDDT=0.0, indicating severe structural defects despite achieving high negative ddG values (-44.2 to -12.5). The docking scores (0.00) suggest minimal conformational refinement, raising concerns about the reliability of predicted binding interactions. The 100% QC pass rate contrasts with the 87.5% selectivity pass rate, highlighting discrepancies in validation metrics.

            ## Recommendations

            - Prioritize structural refinement protocols to address pervasive pLDDT=0.0 failures
- Re-evaluate docking scoring functions to better correlate with experimental binding affinity
- Implement selectivity validation assays to reconcile the 87.5% pass rate discrepancy