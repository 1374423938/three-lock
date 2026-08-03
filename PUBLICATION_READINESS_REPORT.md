# Publication-readiness report

## Completed in this package

- Relative-path repository structure and centralized configuration
- Preserved archive copy of the original supplied code
- Sample-level EMPIR inference alongside descriptive cell-level outputs
- Sample-level cell-composition source data
- External, reviewable cluster and macrophage annotation tables
- Exact EMPIR gene-set inventory
- Explicit model equations, parameter meanings, search bounds, initial-condition rule, and simulation scenarios
- ODE fit, ensemble, intervention, timing, sensitivity, PRCC, and identifiability source-data exports
- True partial rank correlation implementation for PRCC
- Clear ordinal-state/model claim boundary
- MIT license, citation file, availability statements, environment capture, checksums, and release validation

## Release blockers that cannot be completed without the actual analysis data/final figures

1. Replace the placeholder sample row with the exact analyzed sample/GSM mapping.
2. Verify all broad and macrophage cluster annotations.
3. Run the scripts with the final data and freeze the resulting source-data tables.
4. Map every final manuscript panel in `metadata/figure_manifest.csv`.
5. Generate `environment/sessionInfo.txt` and preferably `renv.lock` from the real analysis environment.
6. Replace GitHub/Zenodo placeholders after creating the final repository release.
7. Confirm that the final manuscript does not use cell-level P values as biological-replicate inference.
8. Confirm that the ODE analysis is described as exploratory and qualitative, not as a patient trajectory or clinical prediction.

The repository validator intentionally fails until these items are completed.
