"""Experimental two-resolution depth discovery with actual-record linkage ranking.

This only prioritizes regional fetches. Matching read-key/SA/reference geometry
does not establish an accepted junction, a molecule's topology, or ecDNA.
The existing graph builder and its evidence and search settings are unchanged.
"""
from __future__ import annotations

from bisect import bisect_right
from collections import defaultdict
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import re
import tempfile

from genomeloom.analysis_job import _stamp, _same_inputs
from genomeloom.automatic_discovery import (
    WINDOW_BP, MIN_MAPQ, EXCLUDED_FLAGS, autosomal_lengths, expected_windows,
    discovery_from_depths, _merge,
)
from genomeloom.bam_reconstruction import (
    Region, MAX_REGIONS, MAX_REGION_BP, validate_regions, EvidenceSettings, reconstruct_bam_regions,
)

from genomeloom.reconstruction_engine import SearchLimits

FINE_WINDOW_BP = 10_000
FINE_PADDING_BP = 20_000
MIN_LINKED_READ_KEYS = 2
MAX_FINE_WINDOWS = 400_000
MAX_FINE_TEXT = 32 * 1024**2
MAX_SCREEN_FETCH = 250_000
MAX_HINT_ENTRIES = 250_000
MAX_MATCHED_GEOMETRIES = 250_000
_CIGAR = re.compile(r"(?:[1-9][0-9]*[MIDNSHP=X])+\Z")
_METHOD = "GenomeLoom experimental adaptive amplification discovery v0.1"
SCOPE = (
    "One-pass seed prioritization from the original coarse selected regions. "
    "Primary matched-alignment depth is not calibrated copy number. "
    "SA hints must match an actual read key, chromosome, reference start/end "
    "and strand; this screening does not require reciprocal full query geometry "
    "or establish accepted junctions. No unlinked region is certified absent. "
    "All coarse selected regions are preserved; fine seeds compete for remaining "
    "region-count and span budgets. No physical or biological classification."
)


def fine_windows(lengths):
    lengths = autosomal_lengths(lengths, require_all=False)
    if sum((n + FINE_WINDOW_BP - 1) // FINE_WINDOW_BP
           for n in lengths.values()) > MAX_FINE_WINDOWS:
        raise ValueError("Fine window budget exceeded.")
    return [(chrom, s, min(s + FINE_WINDOW_BP, n))
            for chrom, n in lengths.items() for s in range(0, n, FINE_WINDOW_BP)]


def _parse(text, expected):
    if not isinstance(text, str) or len(text) > MAX_FINE_TEXT:
        raise ValueError("Invalid or oversized fine depth table.")
    allowed = set(expected)
    observed = {}
    for line in text.splitlines():
        c, s, e, n = line.split("\t")
        key = (c, int(s), int(e))
        bases = int(n)
        if key not in allowed or key in observed or not 0 <= bases <= 10**15:
            raise ValueError("Unknown, duplicate or invalid fine depth window.")
        observed[key] = bases
    if observed.keys() != allowed:
        raise ValueError("Fine depth table does not exactly tile the declared autosomes.")
    return [(*key, observed[key]) for key in expected]


def _covered(chrom, start, end, regions):
    return any(r.chrom == chrom and r.start0 <= start and end <= r.end0 for r in regions)


def discovery_from_fine_depths(text, lengths):
    """Aggregate the same matched bases to 100 kb; retain every fine seed."""
    lengths = autosomal_lengths(lengths, require_all=False)
    rows = _parse(text, fine_windows(lengths))
    totals = defaultdict(int)
    for chrom, start, end, bases in rows:
        totals[(chrom, start // WINDOW_BP * WINDOW_BP)] += bases
    coarse_text = "".join(
        f"{c}\t{s}\t{e}\t{totals[(c,s)]}\n"
        for c, s, e in expected_windows(lengths)
    )
    coarse = discovery_from_depths(coarse_text, lengths)
    original = [Region(**r) for r in coarse["plan"]["regions"]]
    median, threshold = coarse["median_primary_depth"], coarse["threshold"]
    seeds = []
    for chrom, start, end, bases in rows:
        if (end - start != FINE_WINDOW_BP or bases / (end-start) < threshold
                or _covered(chrom, start, end, original)):
            continue
        if seeds and seeds[-1]["chrom"] == chrom and seeds[-1]["end0"] == start:
            seeds[-1]["end0"] = end
            seeds[-1]["bases"] += bases
        else:
            seeds.append(dict(chrom=chrom, start0=start, end0=end, bases=bases))
    for seed in seeds:
        length = seed["end0"] - seed["start0"]
        depth = seed["bases"] / length
        seed.update(length_bp=length, mean_depth=depth,
                    fold_over_baseline=depth / median if median else None)
    # Match the pilot notebook: descending unrounded depth, stable genomic order.
    seeds.sort(key=lambda s: -s["mean_depth"])
    return dict(schema_version=1, method=_METHOD, scope=SCOPE,
                coordinate_system="0-based half-open", n_fine_windows=len(rows),
                fine_depth_sha256=hashlib.sha256(text.encode()).hexdigest(),
                coarse_discovery=coarse, additional_seeds=seeds,
                settings=dict(fine_window_bp=FINE_WINDOW_BP,
                              fine_padding_bp=FINE_PADDING_BP,
                              min_linked_read_keys=MIN_LINKED_READ_KEYS,
                              screen_min_mapq=MIN_MAPQ,
                              max_screen_fetched_records=MAX_SCREEN_FETCH,
                              max_hint_entries=MAX_HINT_ENTRIES,
                              max_matched_geometries=MAX_MATCHED_GEOMETRIES))


def _eligible(r):
    return (not r.is_unmapped and not r.is_secondary and not r.is_duplicate
            and not r.is_qcfail and not r.is_paired
            and r.query_name not in (None, "", "*")
            and MIN_MAPQ <= r.mapping_quality < 255
            and r.reference_end is not None)


def _geometry(r):
    key = (str(r.get_tag("RG")) if r.has_tag("RG") else "", r.query_name)
    return (key, r.reference_name, r.reference_start, r.reference_end,
            "-" if r.is_reverse else "+")


def _sa_geometries(tag, key, lengths):
    for entry in tag.split(";"):
        fields = entry.split(",")
        if len(fields) != 6:
            continue
        chrom, pos, strand, cigar, mq, _ = fields
        try:
            start, mapq = int(pos)-1, int(mq)
        except ValueError:
            continue
        if (chrom not in lengths or strand not in ("+", "-")
                or not MIN_MAPQ <= mapq < 255 or start < 0
                or not _CIGAR.fullmatch(cigar)):
            continue
        span = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)
                   if op in "MDN=X")
        end = start + span
        if span > 0 and end <= lengths[chrom]:
            yield (key, chrom, start, end, strand)


def rank_linked_seeds(bam, original, seeds, lengths):
    """Read originals once, then only hinted fine seeds; count distinct RG/name.

    Internal read identities are never serialized. A geometry match alone is
    deliberately weaker than the strict reconstruction evidence policy.
    """
    original = validate_regions(original) if original else ()
    by_chrom = defaultdict(list)
    for i, seed in enumerate(seeds):
        c, s, e = seed["chrom"], seed["start0"], seed["end0"]
        if not (c in lengths and 0 <= s < e <= lengths[c]):
            raise ValueError("Fine seed exceeds reference bounds.")
        by_chrom[c].append((s, e, i))
    for intervals in by_chrom.values():
        intervals.sort()
        if any(a[1] > b[0] for a, b in zip(intervals, intervals[1:])):
            raise ValueError("Fine seeds must not overlap.")
    ends = {c: [x[1] for x in v] for c, v in by_chrom.items()}
    hints, verified = defaultdict(set), defaultdict(set)
    fetched = entries = matched = 0

    def fetch(chrom, start, end):
        nonlocal fetched
        for r in bam.fetch(chrom, start, end):
            fetched += 1
            if fetched > MAX_SCREEN_FETCH:
                raise ValueError("Linkage fetch budget exceeded; no partial ranking.")
            if _eligible(r):
                yield r

    for r in original:
        for record in fetch(r.chrom, r.start0, r.end0):
            if not record.has_tag("SA"):
                continue
            tag = record.get_tag("SA")
            if not isinstance(tag, str):
                continue
            entries += tag.count(";") + bool(tag and not tag.endswith(";"))
            if entries > MAX_HINT_ENTRIES:
                raise ValueError("SA entry budget exceeded; no partial ranking.")
            source = _geometry(record)
            for target in _sa_geometries(tag, source[0], lengths):
                _, c, s, e, _ = target
                if source == target or c not in by_chrom:
                    continue
                intervals = by_chrom[c]
                i = bisect_right(ends[c], s)
                while i < len(intervals) and intervals[i][0] < e:
                    seed_id = intervals[i][2]
                    h = hints[seed_id]
                    if target not in h:
                        matched += 1
                        if matched > MAX_MATCHED_GEOMETRIES:
                            raise ValueError("Hint geometry budget exceeded; no partial ranking.")
                        h.add(target)
                    i += 1
    for i, expected in hints.items():
        seed = seeds[i]
        for record in fetch(seed["chrom"], seed["start0"], seed["end0"]):
            geometry = _geometry(record)
            if geometry in expected:
                verified[i].add(geometry[0])
    rows = [dict(**seed, original_depth_rank=i+1,
                 hint_read_keys=len({h[0] for h in hints.get(i, ())}),
                 verified_read_keys=len(verified.get(i, ())))
            for i, seed in enumerate(seeds)]
    rows.sort(key=lambda g: (-g["verified_read_keys"], -g["hint_read_keys"],
                             -g["mean_depth"], g["original_depth_rank"]))
    return rows, dict(fetched_records=fetched, sa_entries=entries,
                      matched_seed_hint_geometries=matched,
                      seeds_with_verified_links=sum(r["verified_read_keys"] > 0 for r in rows),
                      seeds_meeting_link_threshold=sum(r["verified_read_keys"] >= MIN_LINKED_READ_KEYS for r in rows))


def select_adaptive_regions(original, ranked, lengths):
    """Never evict coarse regions; greedily add entire padded fine seeds."""
    regions = list(validate_regions(original)) if original else []
    decisions = []
    for rank, seed in enumerate(ranked, 1):
        c, s, e = seed["chrom"], seed["start0"], seed["end0"]
        if not (c in lengths and 0 <= s < e <= lengths[c]):
            raise ValueError("Fine seed exceeds reference bounds.")
        padded = Region(c, max(0, s-FINE_PADDING_BP), min(lengths[c], e+FINE_PADDING_BP))
        trial = _merge(regions + [padded])
        reason = None
        if not original:
            reason = "No coarse seed for structural linkage"
        elif seed["verified_read_keys"] < MIN_LINKED_READ_KEYS:
            reason = "Insufficient verified read keys"
        elif _covered(c, s, e, regions):
            reason = "Seed already covered"
        elif len(trial) > MAX_REGIONS:
            reason = "Region-count budget"
        elif sum(r.end0-r.start0 for r in trial) > MAX_REGION_BP:
            reason = "Combined-span budget"
        if reason is None:
            regions = trial
        decisions.append(dict(rank=rank, **seed, padded_start0=padded.start0,
                              padded_end0=padded.end0,
                              status="Selected" if reason is None else "Not selected",
                              reason=reason))
    for d in decisions:
        d["seed_fully_in_selected_regions"] = _covered(d["chrom"], d["start0"], d["end0"], regions)
    return dict(regions=[asdict(r) for r in regions],
                combined_span_bp=sum(r.end0-r.start0 for r in regions),
                n_selected_fine_seeds=sum(d["status"] == "Selected" for d in decisions),
                n_omitted_fine_seeds=sum(d["status"] != "Selected" for d in decisions),
                seed_decisions=decisions)


def discover_adaptive_bam(path, *, sample, assembly, confirmed=False,
                          depth_text=None, progress=None):
    """Opt-in live 10 kb scan, or replay a supplied depth table plus live linkage."""
    if confirmed is not True:
        raise ValueError("Confirm an indexed unpaired ONT genomic BAM.")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", sample) or assembly not in ("GRCh37", "GRCh38", "Synthetic"):
        raise ValueError("Provide a supported assembly and sample identifier.")
    import pysam
    p = Path(path).expanduser().resolve(strict=True)
    index = next((x for x in (Path(str(p)+".bai"), p.with_suffix(".bai")) if x.is_file()), None)
    if p.suffix.lower() != ".bam" or index is None:
        raise ValueError("Provide an indexed BAM and adjacent BAI.")
    stamps = {"bam": _stamp(p), "bai": _stamp(index)}
    with pysam.AlignmentFile(str(p), "rb", require_index=True, index_filename=str(index)) as bam:
        if not bam.is_bam or not bam.check_index() or bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
            raise ValueError("Use a coordinate-sorted indexed BAM.")
        refs = dict(zip(bam.references, bam.lengths))
        lengths = autosomal_lengths(refs, require_all=assembly != "Synthetic")
        header_sha = hashlib.sha256(str(bam.header).encode()).hexdigest()
        supplied = depth_text is not None
        if not supplied:
            chunks = []
            with tempfile.TemporaryDirectory(prefix="genomeloom-fine-depth-") as tmp:
                bed = Path(tmp)/"windows.bed"
                for i, (c, n) in enumerate(lengths.items(), 1):
                    if not _same_inputs(stamps):
                        raise ValueError("BAM or BAI changed during discovery.")
                    if progress:
                        progress(f"Fine depth: {c} ({i}/{len(lengths)})")
                    bed.write_text("".join(f"{c}\t{s}\t{min(s+FINE_WINDOW_BP,n)}\n"
                                 for s in range(0,n,FINE_WINDOW_BP)))
                    chunks.append(pysam.bedcov("-Q", str(MIN_MAPQ), "-G", hex(EXCLUDED_FLAGS),
                                               "-j", "-X", str(bed), str(p), str(index)))
                    if sum(map(len,chunks)) > MAX_FINE_TEXT:
                        raise ValueError("Fine depth output exceeds limit.")
            depth_text = "".join(c.rstrip("\n")+"\n" for c in chunks)
        if not _same_inputs(stamps):
            raise ValueError("BAM or BAI changed during discovery.")
        report = discovery_from_fine_depths(depth_text, lengths)
        original = [Region(**r) for r in report["coarse_discovery"]["plan"]["regions"]]
        if progress:
            progress("Ranking fine seeds using actual alignment linkage…")
        ranked, diagnostics = rank_linked_seeds(bam, original, report["additional_seeds"], refs)
        report.update(ranked_seeds=ranked, linkage_diagnostics=diagnostics,
                      plan=select_adaptive_regions(original, ranked, lengths),
                      source=dict(input_stamps=stamps, bam_header_sha256=header_sha,
                                  sample=sample, assembly=assembly, pysam_version=pysam.__version__,
                                  samtools_version=pysam.__samtools_version__,
                                  coverage_primitive=f"samtools bedcov -Q {MIN_MAPQ} -G {hex(EXCLUDED_FLAGS)} -j -X",
                                  depth_origin="Supplied table; no live depth verification" if supplied else "Live BAM bedcov",
                                  identity_scope="File stamps and BAM header hash, not full file checksum; assembly user-declared."))
    if not _same_inputs(stamps):
        raise ValueError("BAM or BAI changed during discovery.")
    return report, depth_text


def reconstruct_adaptive_discovered(discovery, *, settings=EvidenceSettings(), limits=SearchLimits()):
    """Reconstruct only the live adaptive selected plan; retain coarse dosage baseline.

    The original automatic_discovery field remains an exact replayable coarse
    depth baseline, not a declaration of the expanded graph region plan.
    The separate adaptive_discovery field records the actual region selection.
    Saved-table comparisons belong to the separate validation command.
    """
    source = discovery["source"]
    if source["depth_origin"] != "Live BAM bedcov":
        raise ValueError("Interactive reconstruction requires live adaptive depth discovery.")
    if not _same_inputs(source["input_stamps"]):
        raise ValueError("BAM or index changed after discovery. Rerun discovery.")
    regions = [Region(**r) for r in discovery["plan"]["regions"]]
    if not regions:
        return None
    result = reconstruct_bam_regions(
        source["input_stamps"]["bam"]["path"], regions,
        sample=source["sample"], assembly=source["assembly"],
        confirmed=True, settings=settings, limits=limits)
    observed = result["bam_evidence"]["source"]
    if (observed["input_stamps"] != source["input_stamps"] or
            observed["bam_header_sha256"] != source["bam_header_sha256"] or
            not _same_inputs(source["input_stamps"])):
        raise ValueError("Discovery and graph reconstruction source snapshots differ.")
    if result["bam_evidence"]["regions"] != discovery["plan"]["regions"]:
        raise ValueError("Reconstructed regions differ from the adaptive selection.")
    def snapshot(payload):
        raw = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
        return dict(snapshot_sha256=hashlib.sha256(raw).hexdigest(), **payload)
    # Dosage retains the original matched-filter 100 kb replay, with the
    # actual expanded region plan recorded in the distinct adaptive snapshot.
    result["automatic_discovery"] = snapshot(dict(**discovery["coarse_discovery"], source=source))
    result["adaptive_discovery"] = snapshot(discovery)
    return result
