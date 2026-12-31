# Experimental supplemental terminal reporting

The RCV1 post-hoc conditional search recovered a linear internal match lost by
bounded continuity (GL-RCV1-018). However, competing for the same candidate
budget suppressed a recovered match in GL-RCV1-027 when the conditional search
truncated. A diagnostic union recovered 11/12 (10 bp) and 12/12 (50 bp) internal
linear architectures versus 10/12 and 11/12 for either individual experimental
method. Full linear recovery remained 0/12. The diagnostic union contained
3,170 distinct open candidates (2,084 primary, 1,086 supplemental), rather than
2,084 primary candidates alone.

This opt-in package formalizes the diagnostic without modifying graph evidence,
search limits, circular enumeration, ranking, or the primary report. It exactly
replays the archived primary and conditional searches and verifies their byte
provenance; no BAM or truth is needed. It preserves the entire bounded report
under `primary`. Distinct new candidates are under `supplemental.additions`,
each carrying its original conditional-report rank and endpoint status. Shared
candidate IDs are not duplicated; primary candidates absent from a truncated
conditional search remain in the primary report. Additional exposed-only
walks, if emitted by the expanded search, are explicitly distinguished from
walks with conditional terminals.

The two searches have independent candidate and expansion budgets. Reported
open expansion counts exclude circular enumeration, chain comparisons and
verification replay. The combined inventory has no single shared budget,
global rank, or new completeness claim. A conditional endpoint is not a
confirmed molecular terminus. No extra candidates are enumerated by packaging.
RCV1 was already inspected and remains a development panel: independent
validation requires a new held-out panel.

```bash
python -m validation.validate_supplemental_terminals \
  --baseline scenario_coherent_20.json \
  --bounded experimental_bounded.json \
  --conditional conditional_terminals.json \
  --out supplemental_terminals.json --confirm
```
