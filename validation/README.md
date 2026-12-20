# Validation and benchmarking

These developer/research validation scripts are kept separate from the GenomeLoom application and normal user workflow. They are source-checkout utilities, not additional commands installed by the Python package.

Run them from the repository root in the GenomeLoom environment using module invocation. Existing options and report formats are unchanged.

```bash
python -m validation.validate_joint_dosage --help
python -m pytest -q
```

Use the relevant documentation in [docs/](../docs/) for inputs and example commands. Some validations require indexed BAM files, published reconstruction outputs, or the optional SciPy solver. Keep sequencing data and generated validation reports outside the Git checkout. Passing replay checks is not equivalent to biological validation.

## Available scripts

- [validate_amplicon_classifier_import.py](validate_amplicon_classifier_import.py)
- [validate_amplicon_matching.py](validate_amplicon_matching.py)
- [validate_architecture_comparison.py](validate_architecture_comparison.py)
- [validate_architecture_reconciliation.py](validate_architecture_reconciliation.py)
- [validate_automatic_discovery.py](validate_automatic_discovery.py)
- [validate_bam_reconstruction.py](validate_bam_reconstruction.py)
- [validate_breakpoint_clustering.py](validate_breakpoint_clustering.py)
- [validate_caller_benchmark.py](validate_caller_benchmark.py) — [saved cross-caller concordance](../docs/CALLER_BENCHMARK.md)
- [validate_chain_dosage.py](validate_chain_dosage.py)
- [validate_cigar_event_evidence.py](validate_cigar_event_evidence.py) — [internal CIGAR event evidence](../docs/CIGAR_EVENT_EVIDENCE.md)
- [validate_classifier_features.py](validate_classifier_features.py)
- [validate_decoil_import.py](validate_decoil_import.py)
- [validate_deletion_context.py](validate_deletion_context.py) — [bounded deletion context](../docs/DELETION_CONTEXT.md)
- [validate_evidence_recovery.py](validate_evidence_recovery.py) — [ordered evidence recovery audit](../docs/EVIDENCE_RECOVERY.md)
- [validate_genomeloom_reconstruction.py](validate_genomeloom_reconstruction.py)
- [validate_integrated_classifier_features.py](validate_integrated_classifier_features.py)
- [validate_joint_dosage.py](validate_joint_dosage.py)
- [validate_junction_disagreement.py](validate_junction_disagreement.py)
- [validate_junction_reconciliation_evidence.py](validate_junction_reconciliation_evidence.py)
- [validate_junction_uncertainty.py](validate_junction_uncertainty.py)
- [validate_native_reconstruction_workspace.py](validate_native_reconstruction_workspace.py)
- [validate_project_loader.py](validate_project_loader.py)
- [validate_read_linkage.py](validate_read_linkage.py) — [experimental deletion-aware read linkage](../docs/READ_LINKAGE.md)
- [validate_reconciliation_workspace.py](validate_reconciliation_workspace.py)
- [validate_relative_dosage.py](validate_relative_dosage.py)
- [validate_topology_competition.py](validate_topology_competition.py)
- [validate_unified_architecture.py](validate_unified_architecture.py)
