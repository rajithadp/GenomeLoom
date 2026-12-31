# Experimental conditional terminal hypotheses (development v1)

After independent RCV1 evaluation, GL-RCV1-018 was found to lose its only
10-bp ordered internal linear match because a previously exposed endpoint was
consumed by a newly admitted bounded reference connection. This is post-hoc
method development, not new independent validation.

The default search and its report are unchanged. Opt-in open enumeration can
both terminate at and traverse explicitly named connected ports. The replay
wrapper selects only ports exposed in the frozen coherent graph that are no
longer exposed in the bounded graph, incident to newly added bounded-only
reference evidence. It verifies both original search reports, unchanged
segmentation/depth/variant evidence and unchanged graph/circular search.
Neither truth nor BAM is required for this graph-only intervention.

The original independent limits still apply. Candidate and expansion limits
may truncate the enlarged open search. A connected conditional endpoint is
not a confirmed molecular end. No terminal trimming, ranking calibration,
physical ecDNA classification or evidence removal is performed. Circular
enumeration does not change; the shared chain-comparison work budget can
change candidate annotations/order and is reported as such.

Use the opt-in module on saved coherent and bounded reports:

```bash
python -m validation.validate_conditional_terminals --baseline scenario_coherent_20.json \
  --bounded experimental_bounded.json --out conditional_terminals.json --confirm
```

RCV1 can be used as a development and regression panel. A new held-out panel
is needed to validate the modified policy independently.
