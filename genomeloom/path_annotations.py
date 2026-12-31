"""Project reported reference intervals to an ordered amplicon path.

No build inference, chromosome alias rewriting, liftover, or functional
inference is done. All computational intervals use 0-based half-open
coordinates; the first/last inclusive origin of the cycles file is explicit.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
import re


ORIGINS = ("0-based inclusive", "1-based inclusive")
_ASSEMBLIES = {"GRCh37", "GRCh38", "Synthetic"}
_ATTR = re.compile(r'(?:^|;\s*)([A-Za-z0-9_]+)\s+"([^"]*)"')


@dataclass(frozen=True)
class Feature:
    record_key: str
    track: str
    feature_id: str
    feature_name: str
    feature_type: str
    chrom: str
    start: int
    end: int
    strand: str
    source_line: int

    @property
    def length_bp(self):
        return self.end - self.start


def parse_features(lines, fmt, track):
    """Read GTF gene rows or BED3+ intervals from a text iterator.

    GTF start is reduced by one; end is retained. BED coordinates are
    unchanged, columns 4 and 6 supply a label and strand when present.
    Each source row has a distinct record ID even if names are duplicated.
    BED12 blocks and other extra fields are not interpreted.
    """
    if fmt not in {"GTF", "BED"}:
        raise ValueError("Annotation format must be GTF or BED.")
    if not track:
        raise ValueError("Annotation track name is required.")
    features = []
    for line_no, raw in enumerate(lines, 1):
        line = raw.rstrip("\r\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if fmt == "BED" and line.startswith(("track ", "browser ")):
            continue
        fields = line.split("\t")
        try:
            if fmt == "GTF":
                if len(fields) != 9:
                    raise ValueError("Expected nine tab-separated GTF fields")
                if fields[2] != "gene":
                    continue
                chrom, start, end = fields[0], int(fields[3])-1, int(fields[4])
                strand = fields[6]
                attrs = dict(_ATTR.findall(fields[8]))
                fid = attrs.get("gene_id") or f"gene_line_{line_no}"
                name = attrs.get("gene_name") or fid
                kind = attrs.get("gene_type") or attrs.get("gene_biotype") or "gene"
            else:
                if len(fields) < 3:
                    raise ValueError("Expected at least three tab-separated BED fields")
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                fid = fields[3] if len(fields)>3 and fields[3] not in {"", "."} else f"BED_line_{line_no}"
                name, kind = fid, "BED interval"
                strand = fields[5] if len(fields)>5 else "."
            if not chrom or any(c.isspace() for c in chrom) or start < 0 or end <= start:
                raise ValueError("Invalid chromosome or interval")
            if strand not in {"+", "-", "."}:
                raise ValueError("Expected strand +, - or .")
        except ValueError as exc:
            raise ValueError(f"{track}, line {line_no}: {exc}") from exc
        features.append(Feature(f"{track}:{line_no}", track, fid, name, kind,
                                chrom, start, end, strand, line_no))
    if not features:
        raise ValueError(f"{track}: No {'gene rows' if fmt=='GTF' else 'BED intervals'} found.")
    return tuple(features)


def fragment_positions(path, origin):
    """Map each inclusive source fragment to its half-open reference/path span."""
    if origin not in ORIGINS:
        raise ValueError("Select an explicit cycles coordinate origin.")
    base = int(origin == "1-based inclusive")
    pos = 0
    rows = []
    for order, f in enumerate(path.fragments, 1):
        s = f.segment
        start, end = s.start-base, s.end+1-base
        if start < 0 or end <= start:
            raise ValueError("Source coordinate invalid for the selected cycles coordinate origin.")
        if f.orientation not in {"+", "-"}:
            raise ValueError("Unexpected fragment orientation.")
        rows.append(dict(fragment_order=order, segment_id=s.id, chrom=s.chrom,
                         source_start_raw=s.start, source_end_raw=s.end,
                         reference_start0=start, reference_end0=end, orientation=f.orientation,
                         path_start0=pos, path_end0=pos+end-start))
        pos += end-start
    if pos != path.length_bp:
        raise ValueError("Path length accounting mismatch.")
    return rows


def _union_length(intervals):
    total = 0
    left = right = None
    for a,b in sorted(intervals):
        if right is None or a > right:
            if right is not None:
                total += right-left
            left,right = a,b
        else:
            right = max(right,b)
    return total + (right-left if right is not None else 0)


def project_features(path, features, *, origin, path_assembly, annotation_assembly):
    """Return fragment rows, projected feature pieces and per-record summaries.

    A piece is one overlap with one fragment occurrence. Unique reference
    coverage unions overlapping pieces on the same input record. Summed
    projected length counts repeated occurrences. Full unique coverage never
    implies an intact, contiguous gene or physical molecule.
    """
    if path_assembly not in _ASSEMBLIES or path_assembly != annotation_assembly:
        raise ValueError("Declared reference assemblies must be specified and identical.")
    fragments = fragment_positions(path, origin)
    return _project_normalized(path.id, fragments, features)


def project_generated_features(candidate, features, *, path_assembly, annotation_assembly):
    """Project onto exact half-open geometry of a GenomeLoom graph candidate."""
    if path_assembly not in _ASSEMBLIES or path_assembly != annotation_assembly:
        raise ValueError("Declared reference assemblies must be specified and identical.")
    fragments = []
    pos = 0
    for i, row in enumerate(candidate["fragments"], 1):
        a,b = row["start0"],row["end0"]
        if (type(a) is not int or type(b) is not int or a < 0 or b <= a
                or row["orientation"] not in ("+", "-")
                or row["occurrence"] != i or row["length_bp"] != b-a
                or row["path_start0"] != pos or row["path_end0"] != pos+b-a):
            raise ValueError("Invalid generated candidate geometry.")
        fragments.append(dict(fragment_order=i, segment_id=row["segment_id"],
                              chrom=row["chromosome"], reference_start0=a, reference_end0=b,
                              orientation=row["orientation"], path_start0=pos, path_end0=pos+b-a))
        pos += b-a
    if not fragments or pos != candidate["traversal_length_bp"]:
        raise ValueError("Candidate traversal length accounting mismatch.")
    return _project_normalized(candidate["id"], fragments, features, max_pieces=100_000)


def _project_normalized(path_id, fragments, features, *, max_pieces=None):
    """Common projection on explicitly normalized half-open fragment spans."""
    by_chrom = defaultdict(list)
    by_key = {}
    for f in features:
        if f.record_key in by_key:
            raise ValueError("Duplicate input record key.")
        if f.start < 0 or f.end <= f.start or f.strand not in {"+","-","."}:
            raise ValueError("Invalid normalized feature coordinates or strand.")
        by_key[f.record_key] = f
        by_chrom[f.chrom].append(f)
    indexes = {}
    for chrom, ff in by_chrom.items():
        ff.sort(key=lambda f:(f.start, f.end, f.record_key))
        max_ends = []
        high = 0
        for f in ff:
            high = max(high, f.end)
            max_ends.append(high)
        indexes[chrom] = (ff, [f.start for f in ff], max_ends)
    pieces = []
    by_record = defaultdict(list)
    for r in fragments:
        if r["chrom"] not in indexes:
            continue
        ff, starts, max_ends = indexes[r["chrom"]]
        lo, hi = r["reference_start0"], r["reference_end0"]
        first, stop = bisect_right(max_ends,lo), bisect_left(starts,hi)
        for f in ff[first:stop]:
            a,b = max(lo,f.start),min(hi,f.end)
            if a>=b:
                continue
            offset = r["path_start0"]
            forward = r["orientation"]=="+"
            x,y = (offset+a-lo,offset+b-lo) if forward else (offset+hi-b,offset+hi-a)
            strand = f.strand if forward or f.strand=="." else ("-" if f.strand=="+" else "+")
            row = dict(path_id=path_id, record_key=f.record_key, track=f.track,
                       source_line=f.source_line, feature_id=f.feature_id, feature_name=f.feature_name,
                       feature_type=f.feature_type, chrom=f.chrom,
                       feature_start0=f.start, feature_end0=f.end, feature_strand=f.strand,
                       fragment_order=r["fragment_order"], segment_id=r["segment_id"],
                       fragment_orientation=r["orientation"], overlap_start0=a, overlap_end0=b,
                       path_start0=x, path_end0=y, projected_strand=strand,
                       overlap_bp=b-a, feature_length_bp=f.length_bp,
                       complete_in_one_fragment=(a==f.start and b==f.end))
            if max_pieces is not None and len(pieces) >= max_pieces:
                raise ValueError("Too many projected pieces; choose a smaller annotation file.")
            pieces.append(row)
            by_record[f.record_key].append(row)
    summaries = []
    for key, pp in by_record.items():
        f = by_key[key]
        unique = _union_length((p["overlap_start0"],p["overlap_end0"]) for p in pp)
        summaries.append(dict(path_id=path_id, record_key=key, track=f.track,
                              source_line=f.source_line, feature_id=f.feature_id,
                              feature_name=f.feature_name, feature_type=f.feature_type,
                              chrom=f.chrom, feature_start0=f.start, feature_end0=f.end,
                              feature_strand=f.strand, feature_length_bp=f.length_bp,
                              n_fragment_occurrences=len(pp),
                              n_complete_fragment_occurrences=sum(p["complete_in_one_fragment"] for p in pp),
                              unique_reference_bp=unique,
                              unique_reference_fraction=unique/f.length_bp,
                              projected_occurrence_bp=sum(p["overlap_bp"] for p in pp),
                              full_reference_coverage=(unique==f.length_bp)))
    return fragments, pieces, summaries
