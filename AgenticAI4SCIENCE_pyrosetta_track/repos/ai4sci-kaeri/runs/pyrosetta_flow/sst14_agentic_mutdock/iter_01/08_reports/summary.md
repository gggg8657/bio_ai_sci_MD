# Iteration 1 Summary: sst14_mutdock_1000

            - **Run ID**: `sst14_mutdock_1000`
            - **Iteration**: 1
            - **생성 시각**: 2026-02-28 02:45 UTC
            - **생성 방식**: LLM (Qwen 2.5 7B)

            ## Summary

            This iteration evaluated 7 candidates for SSTR2 peptide binder design. All candidates passed QC gates, but all exhibited severe structural issues with pLDDT=0.0 and dock scores=0.00, despite showing favorable ddG values ranging from -8.3 to -43.5. The structural failures suggest significant model quality problems, raising concerns about the reliability of docking scores. While ddG indicates strong binding potential, the lack of structural validity necessitates immediate protocol refinement. The top candidate (iter01_cand007) demonstrates the most favorable ddG (-43.5) but requires validation of its structural integrity. These results highlight a critical disconnect between scoring metrics and model quality, necessitating adjustments to improve structural accuracy in subsequent iterations.

            ## Recommendations

            - Prioritize refinement of docking protocols to improve structural model quality
- Implement stricter validation criteria for pLDDT and docking scores
- Re-evaluate scoring function weights to better correlate with experimental binding affinity
- Focus on candidates with both favorable ddG and structural metrics in subsequent iterations