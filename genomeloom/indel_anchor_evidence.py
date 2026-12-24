"""Experimental, bounded terminal-anchor audit on original CIGAR paths.

No breakpoint is moved through an indel, no read is realigned and no evidence
is promoted into the reconstruction graph. Indel budgets are per anchor.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass

from genomeloom.bam_reconstruction import _entry, _exit, _pair
from genomeloom.terminal_anchor_evidence import (
    _CIGAR, MAX_OVERLAP, compatible_choices, ordered_records,
)

ANCHOR_BP = 20
INDEL_BUDGETS = (0, 1, 2, 3)
MAX_COLUMNS = ANCHOR_BP + MAX_OVERLAP + max(INDEL_BUDGETS)
SCOPE = (
    "Experimental original-CIGAR terminal anchor audit; 20 aligned query/reference "
    "columns per anchor and per-anchor total I+D budgets 0–3 bp. Breakpoint trims "
    "stay inside the terminal contiguous aligned run. Sequence comparison uses "
    "actual stored BAM SEQ and verified original FASTA; no realignment, inferred "
    "microhomology, promotion to accepted junctions, dosage or topology change. "
    "Correlated alternative cuts reuse read keys and are not additive."
)


def geometry_track(alignment, side):
    """Bounded inward CIGAR columns, including individual I and D columns."""
    if alignment.coordinate_basis != "record_CIGAR" or side not in ("left", "right"):
        raise ValueError("Actual detailed CIGAR and query side required.")
    ops = [(int(n), op) for n, op in _CIGAR.findall(alignment.cigar) if op not in "SH"]
    if (side == "right") == (alignment.strand == "+"):
        ops.reverse()
    result = ""
    for n, op in ops:
        if op not in "M=XID":
            raise ValueError("Unsupported CIGAR operation.")
        result += ("M" if op in "M=X" else op) * min(n, MAX_COLUMNS - len(result))
        if len(result) == MAX_COLUMNS:
            break
    return result


def sequence_track(record, alignment, side, reference):
    """Map bounded original-CIGAR columns to =/X/?/I/D; export no sequences.

    Stored BAM SEQ is reference-oriented on both strands. Hard clips have no
    stored sequence and soft clips are excluded by query_alignment_start/end.
    """
    track = geometry_track(alignment, side)
    seq = record.query_sequence
    if seq is None or record.infer_query_length() != len(seq):
        return None
    nq = len(track) - track.count("D")
    nr = len(track) - track.count("I")
    if (side == "left") == (alignment.strand == "+"):
        start = record.query_alignment_start
        query = seq[start:start+nq]
        bases = reference.fetch(alignment.chrom, alignment.start0, alignment.start0+nr)
    else:
        end = record.query_alignment_end
        query = seq[end-nq:end][::-1]
        bases = reference.fetch(alignment.chrom, alignment.end0-nr, alignment.end0)[::-1]
    if len(query) != nq or len(bases) != nr:
        return None
    query, bases = query.upper(), bases.upper()
    i = j = 0
    result = []
    for op in track:
        if op == "I":
            i += 1
        elif op == "D":
            j += 1
        else:
            q, r = query[i], bases[j]
            i += 1
            j += 1
            op = "?" if q not in "ACGT" or r not in "ACGT" else "=" if q == r else "X"
        result.append(op)
    return "".join(result)


@dataclass(frozen=True)
class Anchor:
    aligned_bp: int
    inserted_bp: int
    deleted_bp: int
    retained_query_bp: int
    retained_reference_bp: int
    matches: int
    mismatches: int
    ambiguous: int

    @property
    def exact(self):
        return self.matches == ANCHOR_BP


def anchor_counts(track, trim, budget):
    """Trim only aligned terminal bases, then retain 20 aligned columns.

    Count all intervening I+D columns against a single per-anchor budget.
    Stop immediately after the twentieth aligned column; trailing indels do
    not belong to this anchor. Geometry-only M columns are not sequence matches.
    """
    if type(budget) is not int or budget not in INDEL_BUDGETS:
        raise ValueError("Use a declared indel budget of 0, 1, 2 or 3 bp.")
    if type(trim) is not int or not 0 <= trim <= MAX_OVERLAP:
        raise ValueError("Invalid trim.")
    if (track is None or len(track) <= trim or
            any(x not in "M=X?" for x in track[:trim+1])):
        return None
    aligned = inserted = deleted = matches = mismatches = ambiguous = 0
    for op in track[trim:]:
        if op == "I":
            inserted += 1
        elif op == "D":
            deleted += 1
        elif op in "M=X?":
            aligned += 1
            matches += op == "="
            mismatches += op == "X"
            ambiguous += op == "?"
        else:
            raise ValueError("Unsupported anchor column.")
        if inserted+deleted > budget:
            return None
        if aligned == ANCHOR_BP:
            return Anchor(aligned, inserted, deleted, aligned+inserted, aligned+deleted,
                          matches, mismatches, ambiguous)
    return None


def audit_indel_anchors(groups, strict_support, regions, settings, ids, tracks, budget):
    """Audit geometry and complete-chain exact sequence alternatives separately."""
    if type(budget) is not int or budget not in INDEL_BUDGETS:
        raise ValueError("Invalid indel budget.")
    observations = []
    disposition = Counter()
    seq_disposition = Counter()
    raw = defaultdict(set)
    exact = defaultdict(set)
    families = defaultdict(set)
    exact_families = defaultdict(set)
    exact_cut_counts = Counter()
    recovered_indel_keys = set()
    exact_indel_keys = set()

    for key, rows in sorted(groups.items()):
        def counts(record, side, trim, *, sequence):
            a = record.alignment
            geometry = geometry_track(a, side)
            track = tracks.get((key, a.geometry, side)) if sequence else geometry
            if sequence and track is not None:
                if track.translate(str.maketrans("=X?", "MMM")) != geometry:
                    raise ValueError("Sequence track differs from original CIGAR geometry.")
            return anchor_counts(track, trim, budget)

        def extent(record, side, trim):
            v = counts(record, side, trim, sequence=False)
            return None if v is None else v.retained_query_bp

        def exact_extent(record, side, trim):
            v = counts(record, side, trim, sequence=True)
            return v.retained_query_bp if v is not None and v.exact else None

        choices, why = compatible_choices(rows, settings, regions, ANCHOR_BP, anchor_extent=extent)
        disposition[why] += 1
        if not choices:
            continue
        if budget == 0:
            baseline, old_why = compatible_choices(rows, settings, regions, ANCHOR_BP)
            if ({i: [(c.early_trim,c.late_trim,c.pair) for c in cs] for i,cs in choices.items()} !=
                {i: [(c.early_trim,c.late_trim,c.pair) for c in cs] for i,cs in baseline.items()}):
                raise ValueError("Zero-indel geometry differs from original 20 bp audit.")
        seq_choices, seq_why = compatible_choices(
            rows, settings, regions, ANCHOR_BP, anchor_extent=exact_extent)
        seq_disposition[seq_why] += 1
        ordered = ordered_records(rows)
        for i, cs in sorted(choices.items()):
            a,b = ordered[i-1:i+1]
            seq_set = set(seq_choices.get(i, ()))
            if not seq_set.issubset(cs):
                raise ValueError("Exact sequence choices exceed compatible geometry.")
            f = tuple(sorted({c.pair for c in cs}))
            families[f].add(key)
            ef = tuple(sorted({c.pair for c in seq_set}))
            if ef:
                exact_families[ef].add(key)
            cut_rows = []
            for c in cs:
                raw[c.pair].add(key)
                ga = counts(a,"right",c.early_trim,sequence=False)
                gb = counts(b,"left",c.late_trim,sequence=False)
                sa = counts(a,"right",c.early_trim,sequence=True)
                sb = counts(b,"left",c.late_trim,sequence=True)
                indels = ga.inserted_bp+ga.deleted_bp+gb.inserted_bp+gb.deleted_bp
                if indels:
                    recovered_indel_keys.add(key)
                local_exact = sa is not None and sb is not None and sa.exact and sb.exact
                status = ("unavailable" if sa is None or sb is None else
                          "exact_both_anchors" if local_exact else "nonexact")
                exact_cut_counts[status] += 1
                joint = c in seq_set
                if joint:
                    exact[c.pair].add(key)
                    if indels:
                        exact_indel_keys.add(key)
                cut_rows.append(dict(early_trim_bp=c.early_trim,late_trim_bp=c.late_trim,
                    pair=c.pair,early_geometry=asdict(ga),late_geometry=asdict(gb),
                    early_sequence=asdict(sa) if sa is not None else None,
                    late_sequence=asdict(sb) if sb is not None else None,
                    local_sequence_status=status,complete_chain_exact=joint))
            observations.append(dict(audit_read_id=ids[key],transition_index=i,
                observed_pair=_pair(_exit(a.alignment),_entry(b.alignment)),
                overlap_bp=a.alignment.qend-b.alignment.qstart,
                correlated_alternatives=f,exact_chain_alternatives=ef,cut_observations=cut_rows))

    threshold = settings.min_variant_read_keys
    pair_rows = [dict(boundary_a=p[0],boundary_b=p[1],n_geometry_read_keys=len(keys),
        n_exact_chain_read_keys=len(exact[p]),n_original_strict_read_keys=len(strict_support.get(p,set())),
        geometry_meets_threshold=len(keys)>=threshold,exact_chain_meets_threshold=len(exact[p])>=threshold,
        interchromosomal=p[0][0]!=p[1][0]) for p,keys in sorted(raw.items())]
    family_rows = [dict(evidence_type=kind,correlated_alternatives=f,n_read_keys=len(keys),
        meets_original_read_threshold=len(keys)>=threshold,interchromosomal=f[0][0][0]!=f[0][1][0])
        for kind,table in (("geometry",families),("exact_complete_chain",exact_families))
        for f,keys in sorted(table.items())]
    summary = dict(anchor_bp=ANCHOR_BP,max_overlap_bp=MAX_OVERLAP,max_indel_bp_per_anchor=budget,
        compatible_read_groups=disposition["geometrically_compatible"],
        exact_complete_chain_read_groups=seq_disposition["geometrically_compatible"],
        geometry_read_keys_using_indels=len(recovered_indel_keys),
        exact_chain_read_keys_using_indels=len(exact_indel_keys),
        recurrent_geometry_pairs=sum(r["geometry_meets_threshold"] for r in pair_rows),
        recurrent_exact_pairs=sum(r["exact_chain_meets_threshold"] for r in pair_rows),
        recurrent_exact_interchromosomal_pairs=sum(r["exact_chain_meets_threshold"] and r["interchromosomal"] for r in pair_rows),
        dispositions=dict(sorted(disposition.items())),sequence_dispositions=dict(sorted(seq_disposition.items())),
        sequence_cut_observation_counts=dict(sorted(exact_cut_counts.items())))
    return summary, observations, family_rows, pair_rows
