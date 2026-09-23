# Multi-omics integration

Reproducible integration scaffold covering sample alignment, assay transformation, cross-omics components, QTL-style associations, and network/module summaries. The portable reference runner uses synthetic data and the Python standard library. Original MatrixEQTL, DIABLO, and consensus-WGCNA scripts are preserved under `src/legacy/`.

## Quick start

```bash
python workflow.py --input examples/input.csv --config config/workflow.json --output output
python -m unittest discover -s tests -v
```

See `docs/STEP_BY_STEP.md` for inputs and outputs. For real analyses, lock sample mappings and feature identifiers, prevent leakage during component tuning, record assay-specific preprocessing, and report stability as well as fitted associations.
