# PAH native fitting campaign

Start with [CODEX_HANDOFF.md](CODEX_HANDOFF.md).

This directory contains a pinned source-code audit of the two-mouse, 16-target native Perturb-seq workflow and an updated Sherlock execution plan alongside the existing TeloHAEC K150 project.

The four principal machine-readable files are [native_data_contract.json](native_data_contract.json), [campaign_plan.json](campaign_plan.json), [fitter_compatibility.json](fitter_compatibility.json), and [source_provenance.json](source_provenance.json). Detailed evidence is under `audit/`; bounded read-only preflight code and synthetic tests are under `scripts/`.

**Status:** source audited, 20 synthetic reader tests passed, native biological files not accessed, native uncertainty/adapter implementation pending, no Sherlock jobs submitted. Historical notebook outputs do not establish current Oak file existence or readiness to fit.
