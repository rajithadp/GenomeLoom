"""Experimental autosomal depth-seed discovery and bounded independent reconstruction.

Coverage is a primary-alignment base count, not calibrated copy number. GenomeLoom
uses the bundled samtools bedcov primitive through pysam; it does not run an
external amplification/architecture caller. No silent loss of discovered seeds.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import tempfile

from genomeloom.analysis_job import _stamp, _same_inputs
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, MAX_REGIONS, MAX_REGION_BP, reconstruct_bam_regions,
)
from genomeloom.reconstruction_engine import SearchLimits

METHOD = "GenomeLoom autosomal relative-depth seed discovery v0.1"
SCOPE = ("Experimental autosomal fixed-window primary alignment depth screening. "
         "No GC/mappability, purity or ploidy correction, absolute CN inference or ecDNA classification. "
         "The fixed threshold and minimum span can miss true amplified regions; repetitive regions can produce artifacts. "
         "Only budget-selected padded seeds enter the bounded reconstruction; omitted seeds and other chromosomes are not assessed. "
         "No generated candidates does not establish ecDNA absence.")
WINDOW_BP = 100_000
MIN_DEPTH = 3.0
FOLD_THRESHOLD = 5.0
MIN_REGION_BP = 200_000
PADDING_BP = 100_000
MIN_MAPQ = 20
EXCLUDED_FLAGS = 0xF04  # unmapped, secondary, QC fail, duplicate, supplementary
MAX_WINDOWS = 40_000
MAX_DEPTH_TEXT = 6 * 1024**2
_AUTOSOME = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2])\Z")
_PROGRESS = re.compile(r"Processing chr([1-9]|1[0-9]|2[0-2])\.\.\.\Z")


def _autosome_number(chrom):
    m = _AUTOSOME.fullmatch(chrom)
    if not m:
        raise ValueError(f"Not an autosome name: {chrom}")
    return int(m[1])


def autosomal_lengths(reference_lengths, *, require_all=True):
    """Use exactly one canonical name per autosome, in numerical order."""
    found = {}
    for chrom, n in reference_lengths.items():
        if not _AUTOSOME.fullmatch(chrom):
            continue
        ordinal = _autosome_number(chrom)
        if ordinal in found or type(n) is not int or n <= 0:
            raise ValueError("Invalid or ambiguous autosome reference dictionary.")
        found[ordinal] = (chrom, n)
    if not found or (require_all and set(found) != set(range(1, 23))):
        raise ValueError("Automatic discovery requires all 22 named human autosomes; use a whole-genome BAM or manual analysis.")
    lengths = dict(found[i] for i in sorted(found))
    if sum((n + WINDOW_BP - 1) // WINDOW_BP for n in lengths.values()) > MAX_WINDOWS:
        raise ValueError("Autosomal window budget exceeded.")
    return lengths


def expected_windows(lengths):
    valid = autosomal_lengths(lengths, require_all=False)
    if valid != lengths:
        raise ValueError("Only exact autosome names are accepted in the window inventory.")
    return [(chrom, start, min(start + WINDOW_BP, n))
            for chrom, n in valid.items() for start in range(0, n, WINDOW_BP)]


def lengths_from_bed(text):
    """Verify a complete fixed-window BED inventory before replaying depths."""
    if len(text) > MAX_DEPTH_TEXT:
        raise ValueError("Window inventory exceeds the replay limit.")
    lengths, keys = {}, []
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) != 3:
            raise ValueError("Expected three-column window BED records.")
        chrom, start, end = fields
        _autosome_number(chrom)
        start, end = int(start), int(end)
        if not 0 <= start < end or len(keys) >= MAX_WINDOWS:
            raise ValueError("Invalid or excessive window inventory.")
        keys.append((chrom, start, end))
        lengths[chrom] = max(lengths.get(chrom, 0), end)
    lengths = autosomal_lengths(lengths)
    if Counter(keys) != Counter(expected_windows(lengths)):
        raise ValueError("BED windows do not exactly tile the declared autosomes.")
    return lengths


def parse_window_depths(text, lengths, *, legacy_progress=False):
    """Require every window exactly once, independent of input row order.

    Replay accepts the exact known notebook progress messages only when opted in.
    No source interval is silently dropped, clipped, duplicated or filled with zero.
    """
    if not isinstance(text, str) or len(text) > MAX_DEPTH_TEXT:
        raise ValueError("Depth table exceeds replay size limit.")
    expected = expected_windows(lengths)
    allowed = set(expected)
    counts, progress = {}, set()
    for line in text.splitlines():
        if not line:
            continue
        if legacy_progress and _PROGRESS.fullmatch(line):
            chrom = line.removeprefix("Processing ").removesuffix("...")
            if chrom not in lengths or chrom in progress:
                raise ValueError("Unexpected or duplicate notebook progress message.")
            progress.add(chrom)
            continue
        fields = line.split("\t")
        if len(fields) != 4:
            raise ValueError("Expected four-column bedcov output without diagnostic text.")
        chrom, start, end, bases = fields
        key = (chrom, int(start), int(end))
        bases = int(bases)
        if key not in allowed or key in counts or bases < 0 or bases > 10**15:
            raise ValueError("Depth table contains unknown, duplicate or invalid windows.")
        counts[key] = bases
    if counts.keys() != allowed:
        raise ValueError("Depth table is missing windows; no partial discovery.")
    return [(*key, counts[key]) for key in expected], len(progress)


def rank_regions(rows, *, relative_threshold=None, min_region_bp=None):
    """Rank fixed-window seeds; defaults preserve the original pilot exactly.

    Explicit overrides are used only by the separate experimental protocol.
    No discovery defaults or window/coverage filters are changed.
    """
    relative_threshold = FOLD_THRESHOLD if relative_threshold is None else relative_threshold
    min_region_bp = MIN_REGION_BP if min_region_bp is None else min_region_bp
    if (type(relative_threshold) not in (int, float) or not math.isfinite(relative_threshold)
            or relative_threshold <= 0 or type(min_region_bp) is not int or min_region_bp <= 0):
        raise ValueError("Invalid experimental discovery threshold or minimum seed span.")
    full = [n / (end - start) for _, start, end, n in rows if end - start == WINDOW_BP]
    if not full:
        raise ValueError("No complete 100 kb windows for a median baseline.")
    baseline = statistics.median(full)
    threshold = max(MIN_DEPTH, relative_threshold * baseline)
    regions, group = [], []

    def retain():
        if not group:
            return
        chrom, start = group[0][:2]
        end = group[-1][2]
        length = end - start
        if length >= min_region_bp:
            depth = sum(r[3] for r in group) / length
            regions.append(dict(chrom=chrom, start0=start, end0=end, length_bp=length,
                                windows=len(group), mean_depth=round(depth, 3),
                                fold_over_baseline=round(depth / baseline, 2) if baseline > 0 else None))

    for chrom, start, end, bases in rows:
        if bases / (end - start) >= threshold:
            if group and (chrom != group[-1][0] or start != group[-1][2]):
                retain()
                group = []
            group.append((chrom, start, end, bases))
        else:
            retain()
            group = []
    retain()
    # Notebook used the displayed, rounded mean depth and stable genomic order.
    regions.sort(key=lambda r: (-r["mean_depth"], _autosome_number(r["chrom"]), r["start0"]))
    return baseline, threshold, regions


def _merge(regions):
    merged = []
    for r in sorted(regions):
        if merged and r.chrom == merged[-1].chrom and r.start0 <= merged[-1].end0:
            prior = merged.pop()
            r = Region(r.chrom, prior.start0, max(prior.end0, r.end0))
        merged.append(r)
    return merged


def select_regions(seeds, lengths):
    """Select whole padded seeds greedily by rank, merging touching windows.

    Every seed gets an explicit decision. Never shrink a seed merely to fit a
    computational budget. The reported graph cannot assess omitted seeds.
    """
    selected, decisions = [], []
    for rank, seed in enumerate(seeds, 1):
        chrom = seed["chrom"]
        start, end = seed["start0"], seed["end0"]
        if not 0 <= start < end <= lengths[chrom]:
            raise ValueError("Seed exceeds its reference bounds.")
        padded = Region(chrom, max(0, start - PADDING_BP), min(lengths[chrom], end + PADDING_BP))
        trial = _merge(selected + [padded])
        span = sum(r.end0 - r.start0 for r in trial)
        reason = None
        if len(trial) > MAX_REGIONS:
            reason = "Region-count budget"
        elif span > MAX_REGION_BP:
            reason = "Combined-span budget"
        if reason is None:
            selected = trial
        decisions.append(dict(rank=rank, **seed, padded_start0=padded.start0, padded_end0=padded.end0,
                              status="Selected" if reason is None else "Not selected", reason=reason))
    # A lower-ranked omitted seed can be partly or entirely included in a later
    # padded region. Mark that explicitly without claiming a separate assessment.
    for d in decisions:
        d["seed_fully_in_selected_regions"] = any(
            r.chrom == d["chrom"] and r.start0 <= d["start0"] and d["end0"] <= r.end0 for r in selected)
    return dict(regions=[asdict(r) for r in selected], combined_span_bp=sum(r.end0-r.start0 for r in selected),
                n_selected_seeds=sum(d["status"] == "Selected" for d in decisions),
                n_omitted_seeds=sum(d["status"] != "Selected" for d in decisions), seed_decisions=decisions)


def discovery_from_depths(text, lengths, *, legacy_progress=False):
    """Pure replay of a complete autosomal depth table, without a BAM scan."""
    rows, skipped = parse_window_depths(text, lengths, legacy_progress=legacy_progress)
    baseline, threshold, regions = rank_regions(rows)
    return dict(schema_version=1, method=METHOD, scope=SCOPE,
                coordinate_system="0-based half-open", autosome_lengths=autosomal_lengths(lengths, require_all=False),
                settings=dict(window_bp=WINDOW_BP, minimum_depth=MIN_DEPTH, relative_threshold=FOLD_THRESHOLD,
                              min_region_bp=MIN_REGION_BP, padding_bp=PADDING_BP, min_mapq=MIN_MAPQ,
                              excluded_flags=EXCLUDED_FLAGS, exclude_deletions_and_skips=True,
                              max_regions=MAX_REGIONS, max_region_bp=MAX_REGION_BP),
                n_windows=len(rows), median_primary_depth=baseline, threshold=threshold,
                depth_columns=["chrom", "start0", "end0", "matched_alignment_bases"],
                depth_windows=[list(r) for r in rows], legacy_progress_lines=skipped,
                discovered_regions=regions, plan=select_regions(regions, lengths))


def discover_bam(path, *, sample, assembly, confirmed=False, progress=None):
    """Read an indexed local BAM using per-chromosome bedcov; no large BAM copy."""
    if confirmed is not True:
        raise ValueError("Confirm an indexed unpaired ONT genomic BAM for the declared sample and reference.")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", sample) or assembly not in ("GRCh37", "GRCh38", "Synthetic"):
        raise ValueError("Provide a supported assembly and a valid sample identifier.")
    import pysam
    p = Path(path).expanduser().resolve(strict=True)
    if not p.is_file() or p.suffix.lower() != ".bam":
        raise ValueError("Provide a coordinate-sorted indexed local BAM.")
    index = next((x for x in (Path(str(p)+".bai"), p.with_suffix(".bai")) if x.is_file()), None)
    if index is None:
        raise ValueError("Adjacent BAM .bai index not found.")
    stamps = {"bam": _stamp(p), "bai": _stamp(index)}
    with pysam.AlignmentFile(str(p), "rb", index_filename=str(index), require_index=True) as bam:
        if not bam.is_bam or not bam.check_index() or bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
            raise ValueError("Use a coordinate-sorted indexed BAM.")
        lengths = autosomal_lengths(dict(zip(bam.references, bam.lengths)), require_all=assembly != "Synthetic")
        header_sha = hashlib.sha256(str(bam.header).encode()).hexdigest()
    chunks = []
    with tempfile.TemporaryDirectory(prefix="genomeloom-depth-") as temp:
        bed = Path(temp)/"windows.bed"
        for i, (chrom, n) in enumerate(lengths.items(), 1):
            if not _same_inputs(stamps):
                raise ValueError("BAM or index changed during discovery; no partial snapshot.")
            if progress is not None:
                progress(i-1, len(lengths), chrom)
            bed.write_text("".join(f"{chrom}\t{s}\t{min(s+WINDOW_BP,n)}\n" for s in range(0,n,WINDOW_BP)))
            try:
                chunk = pysam.bedcov("-Q", str(MIN_MAPQ), "-G", hex(EXCLUDED_FLAGS), "-j", "-X", str(bed), str(p), str(index))
            except pysam.SamtoolsError as exc:
                raise ValueError(f"Depth calculation failed for {chrom}; no partial discovery: {exc}") from exc
            chunks.append(chunk.rstrip("\n")+"\n")
            if sum(map(len,chunks)) > MAX_DEPTH_TEXT:
                raise ValueError("Depth result exceeds output limit.")
    if not _same_inputs(stamps):
        raise ValueError("BAM or index changed during discovery; no partial snapshot.")
    report = discovery_from_depths("".join(chunks), lengths)
    report["source"] = dict(input_stamps=stamps, bam_header_sha256=header_sha, sample=sample, assembly=assembly,
                            pysam_version=pysam.__version__, samtools_version=pysam.__samtools_version__,
                            coverage_primitive="samtools bedcov -Q 20 -G 0xf04 -j -X",
                            identity_scope="File stamps and BAM header hash, not full file checksum; assembly user-declared.")
    if progress is not None:
        progress(len(lengths), len(lengths), None)
    return report


def reconstruct_discovered(discovery, *, settings=EvidenceSettings(), limits=SearchLimits()):
    """Run only the existing bounded BAM engine, retaining discovery provenance."""
    source = discovery["source"]
    if not _same_inputs(source["input_stamps"]):
        raise ValueError("BAM or index changed after discovery. Rerun discovery.")
    regions = [Region(**r) for r in discovery["plan"]["regions"]]
    if not regions:
        return None
    result = reconstruct_bam_regions(source["input_stamps"]["bam"]["path"], regions,
                                     sample=source["sample"], assembly=source["assembly"], confirmed=True,
                                     settings=settings, limits=limits)
    observed = result["bam_evidence"]["source"]
    if (observed["input_stamps"] != source["input_stamps"] or
            observed["bam_header_sha256"] != source["bam_header_sha256"] or not _same_inputs(source["input_stamps"])):
        raise ValueError("Discovery and graph reconstruction source snapshots differ.")
    raw = json.dumps(discovery, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    result["automatic_discovery"] = dict(snapshot_sha256=hashlib.sha256(raw).hexdigest(),
                                        **discovery)
    return result
