"""Experimental ordered read linkage, strictly separate from the graph builder."""
from collections import Counter, defaultdict
from dataclasses import replace
from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, _states_for_group, _entry, _exit, _pair,
    _port_in_regions, _reference_connection,
)
from genomeloom.cigar_event_evidence import internal_events, _split_inventory
from genomeloom.deletion_context import DeletionContextObserver

METHOD = "GenomeLoom deletion-aware read linkage audit v0.1"
SCOPE = (
    "Retained actual read representations only. Replay strict split support; "
    "experimental eligibility permits a large internal indel only if it is an "
    "individually retained anchored deletion from the exact CIGAR audit. All "
    "other strict group requirements, including valid SA metadata, reciprocal "
    "geometry, complete observed partners, mapping quality, query length and "
    "nonoverlapping ordered query intervals, remain unchanged. Ordered tokens "
    "describe observed events and intervening split transitions, not connected "
    "graph walks or proof of a physical molecule. Bounded deletion groups are "
    "coordinate hypotheses. Counts are read-key unions within each inventory, "
    "not independent molecule estimates. Exact coordinate union only; nearby "
    "CIGAR and split observations are not pooled. Previously unaccepted split "
    "links are not promoted to graph edges. No graph changes, copy-number "
    "estimation, biological classification or threshold recommendation."
)
MAX_PATTERN_STEPS = 200_000
MAX_ASSOCIATIONS = 100_000
MAX_ASSOCIATION_OBSERVATIONS = 2_000_000


def _check(ok, message):
    if not ok:
        raise ValueError("Read linkage reconciliation failed: " + message)


def _bounds(pair):
    return dict(boundary_a=list(pair[0]), boundary_b=list(pair[1]))


def _local_pairs(ordered, regions):
    """Preserve even nonvariant or out-of-region split steps as barriers."""
    for r, s in zip(ordered, ordered[1:]):
        x, y = _exit(r.alignment), _entry(s.alignment)
        if _reference_connection(x, y):
            yield "reference_split", x, y
        elif not (_port_in_regions(x, regions) and _port_in_regions(y, regions)):
            yield "outside_region_split", x, y
        else:
            yield "variant_split", x, y


class ReadLinkageObserver(DeletionContextObserver):
    def __init__(self):
        super().__init__()
        self._valid_sa = defaultdict(set)
        self._events = defaultdict(list)

    def note_alignment_metadata(self, record, valid_sa):
        # A conflicting SA-validity representation is never rescued even
        # if its reduced ObservedRecord happens to compare equal.
        self._valid_sa[record].add(bool(valid_sa))

    def note_event(self, event, record):
        super().note_event(event, record)
        if event.kind == "deletion":
            self._events[record].append(event)

    def _eligible(self, record, settings):
        if self._valid_sa.get(record) != {True}:
            return False, "invalid_missing_or_conflicting_SA_metadata"
        retained = set(self._events.get(record, ()))
        for e in internal_events(record.alignment):
            if e.length_bp > settings.max_internal_indel:
                if e.kind != "deletion":
                    return False, "large_insertion"
                if e not in retained:
                    return False, "large_deletion_not_retained"
        return True, "eligible"

    def evaluate_linkage(self, audit, context, *, split_evidence):
        _check(self._validated, "reconcile CIGAR snapshot first")
        _check(self.evaluate(audit, context["tolerance_bp"],
                             split_evidence=split_evidence) ==
               {k: context[k] for k in ("schema_version", "method", "scope",
                "sample", "assembly", "coordinate_system", "min_event_bp",
                "aligned_anchor_bp", "min_channel_read_keys", "tolerance_bp",
                "split_comparison", "regions", "summary", "groups")},
               "deletion context snapshot")
        settings = EvidenceSettings(**audit["settings"])
        _check(settings.breakpoint_tolerance_bp == 0, "exact split baseline required")
        regions = [Region(**r) for r in audit["regions"]]
        split = _split_inventory(split_evidence)
        group_by_pair = {}
        recurrent = {}
        group_keys = defaultdict(set)
        for g in context["groups"]:
            gid = g["group_id"]
            if g["meets_channel_support_threshold"]:
                recurrent[gid] = g
            for m in g["members"]:
                p = _pair((g["chrom"], m["start0"], "R"), (g["chrom"], m["end0"], "L"))
                _check(p not in group_by_pair, "duplicate exact deletion membership")
                group_by_pair[p] = gid
                group_keys[gid].update(self._support[p])

        rows = defaultdict(list)
        for r in self._records:
            rows[r.read_key].append(r)
        strict = defaultdict(set)
        experimental = defaultdict(set)
        group_status = defaultdict(Counter)
        read_status = Counter()
        reject = Counter()
        pattern_keys = defaultdict(set)
        associations = defaultdict(set)
        association_orders = defaultdict(set)
        linked_groups = defaultdict(set)
        linked_accepted = defaultdict(set)
        mixed_keys = set()
        mixed_accepted_keys = set()
        pattern_steps = 0
        association_observations = 0

        for key, records in rows.items():
            strict_order, _ = _states_for_group(records, settings, False)
            if strict_order:
                for kind, x, y in _local_pairs(strict_order, regions):
                    if kind == "variant_split":
                        strict[_pair(x,y)].add(key)

            deletion_ids = {group_by_pair[_pair(*e.deletion_boundaries)]
                            for r in records for e in self._events.get(r, ())}
            gids = deletion_ids & recurrent.keys()
            # Only deletion-bearing reads can add experimental split support.
            # Strict split support on other reads is still replayed and retained.
            if not deletion_ids:
                continue
            candidates = []
            reasons = set()
            for r in records:
                ok, reason = self._eligible(r, settings)
                if not ok:
                    reasons.add(reason)
                candidates.append(replace(r, structural_eligible=ok))
            if reasons:
                ordered, why = None, "excluded_or_unsupported_alignment"
                for reason in reasons:
                    reject[reason] += 1
            else:
                ordered, why = _states_for_group(candidates, settings, False)
            if gids:
                read_status[why] += 1
                for gid in gids:
                    group_status[gid][why] += 1
            if ordered is None:
                continue
            # Map modified eligibility copies back to the original detailed
            # record geometry. Never infer events from SA tags.
            original = {r.alignment.geometry:r for r in records}
            links = list(_local_pairs(ordered, regions))
            tokens = []
            for i, r in enumerate(ordered):
                source = original[r.alignment.geometry]
                for e in sorted(self._events.get(source, ()),
                                key=lambda e:(e.query_start0,e.query_end0)):
                    p = _pair(*e.deletion_boundaries)
                    gid = group_by_pair[p]
                    x,y = e.deletion_boundaries
                    if e.strand == "-":
                        x,y = y,x
                    tokens.append(("deletion",gid,x,y))
                if i < len(links):
                    kind,x,y = links[i]
                    if kind == "variant_split":
                        p = _pair(x,y)
                        experimental[p].add(key)
                    tokens.append((kind,"",x,y))
            variant_positions = [(i,_pair(x,y)) for i,(kind,_,x,y) in enumerate(tokens)
                                 if kind == "variant_split"]
            if not gids or not variant_positions:
                continue
            mixed_keys.add(key)
            if any(split.get(p,("",0))[0]=="accepted" for _,p in variant_positions):
                mixed_accepted_keys.add(key)
            signature = tuple(tokens)
            if signature not in pattern_keys:
                pattern_steps += len(signature)
                _check(pattern_steps <= MAX_PATTERN_STEPS, "ordered pattern budget exceeded")
            pattern_keys[signature].add(key)
            for i,(kind,gid,_,_) in enumerate(tokens):
                if kind != "deletion" or gid not in gids:
                    continue
                linked_groups[gid].add(key)
                for j,p in variant_positions:
                    if split.get(p,("",0))[0]=="accepted":
                        linked_accepted[gid].add(key)
                    association_observations += 1
                    _check(association_observations <= MAX_ASSOCIATION_OBSERVATIONS,
                           "association observation budget exceeded")
                    a=(gid,p)
                    if a not in associations:
                        _check(len(associations)<MAX_ASSOCIATIONS,"association budget exceeded")
                    associations[a].add(key)
                    association_orders[a+("deletion_before_split" if i<j else "split_before_deletion",)].add(key)

        _check({p:len(keys) for p,keys in strict.items()}==
               {p:n for p,(_,n) in split.items()}, "strict split support inventory")
        _check(all(sum(group_status[g].values())==len(group_keys[g])==
                   recurrent[g]["n_deletion_read_keys"] for g in recurrent),
               "recurrent group read-key disposition")
        split_rows = []
        for p in sorted(strict.keys() | experimental.keys() | self._support.keys()):
            # Exact CIGAR pairs without any split observation are already
            # inventoried by the context; only export split-observed pairs.
            if p not in strict and p not in experimental:
                continue
            a,b,c = strict[p],experimental[p],self._support.get(p,set())
            union = a|b|c
            split_rows.append(dict(**_bounds(p),baseline_status=split.get(p,("not_observed",0))[0],
                n_strict_split_read_keys=len(a),n_deletion_aware_split_read_keys=len(b),
                n_added_split_read_keys=len(b-a),n_exact_cigar_deletion_read_keys=len(c),
                n_split_and_exact_cigar_read_keys=len((a|b)&c),n_exact_union_read_keys=len(union),
                exact_union_meets_original_threshold=len(union)>=settings.min_variant_read_keys))
        assoc_rows = []
        for (gid,p),keys in sorted(associations.items()):
            before=association_orders[(gid,p,"deletion_before_split")]
            after=association_orders[(gid,p,"split_before_deletion")]
            _check(before|after==keys,"directional association partition")
            assoc_rows.append(dict(group_id=gid,**_bounds(p),baseline_status=split.get(p,("not_observed",0))[0],
                n_distinct_read_keys=len(keys),n_deletion_before_split=len(before),
                n_split_before_deletion=len(after),n_both_orders=len(before&after)))
        patterns = [dict(steps=[dict(kind=k,group_id=g or None,from_boundary=list(x),
                         to_boundary=list(y),baseline_status=split.get(_pair(x,y),("not_observed",0))[0]
                         if k=="variant_split" else None) for k,g,x,y in seq],
                         n_distinct_read_keys=len(keys)) for seq,keys in sorted(pattern_keys.items())]
        group_rows = [dict(group_id=gid,chrom=g["chrom"],
            representative_start0=g["representative_start0"],representative_end0=g["representative_end0"],
            n_deletion_read_keys=g["n_deletion_read_keys"],
            n_deletion_only_read_keys=g["n_deletion_only_read_keys"],
            n_mixed_read_keys=len(linked_groups[gid]),
            n_mixed_accepted_split_read_keys=len(linked_accepted[gid]),
            disposition=dict(sorted(group_status[gid].items()))) for gid,g in sorted(recurrent.items())]
        return dict(schema_version=1,method=METHOD,scope=SCOPE,sample=audit["sample"],
            assembly=audit["assembly"],tolerance_bp=context["tolerance_bp"],
            summary=dict(recurrent_deletion_groups=len(recurrent),
                recurrent_deletion_read_keys=sum(read_status.values()),
                recurrent_deletion_read_keys_linked=read_status["linked_actual_records"],
                recurrent_deletion_read_keys_with_local_split=len(mixed_keys),
                recurrent_deletion_read_keys_with_baseline_accepted_split=len(mixed_accepted_keys),
                recurrent_groups_with_local_split=sum(bool(linked_groups[g]) for g in recurrent),
                recurrent_groups_with_baseline_accepted_split=sum(bool(linked_accepted[g]) for g in recurrent),
                added_split_pairs=sum(r["n_added_split_read_keys"]>0 for r in split_rows),
                new_split_pairs=sum(r["baseline_status"]=="not_observed" for r in split_rows),
                group_split_associations=len(assoc_rows),
                recurrent_group_split_associations=sum(a["n_distinct_read_keys"]>=settings.min_variant_read_keys for a in assoc_rows),
                mixed_ordered_patterns=len(patterns),
                recurrent_mixed_ordered_patterns=sum(p["n_distinct_read_keys"]>=settings.min_variant_read_keys for p in patterns)),
            recurrent_read_dispositions=dict(sorted(read_status.items())),
            deletion_bearing_read_rejections=dict(sorted(reject.items())),
            groups=group_rows,split_pairs=split_rows,associations=assoc_rows,ordered_patterns=patterns)
