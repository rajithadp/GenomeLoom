"""Descriptive cross-inventory overlap of caller-reported graph footprints.

Only sequence-edge coordinates are interpreted; graph structure, read support,
copy number and path order are deliberately not compared here.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import hashlib
from pathlib import Path
import re
from typing import Mapping

ORIGINS = ("0-based inclusive", "1-based inclusive")
ASSEMBLIES = ("GRCh37", "GRCh38", "Synthetic")
PROVENANCE = ("Unverified specimen pairing", "User-attested same specimen")
MAX_FILES = 100
MAX_FILE_BYTES = 20 * 1024**2
MAX_TOTAL_BYTES = 100 * 1024**2
MAX_EDGES = 100000
SCOPE = (
    "Candidate discovery from unioned reference sequence-edge coordinates only. "
    "Any positive overlap creates a descriptive link, not an assignment. "
    "Connected components can include indirect links and do not establish "
    "amplicon identity, biological merging/splitting, ecDNA, or caller accuracy."
)
_VERTEX = re.compile(r"([^\s]+):(\d+)([+-])")


@dataclass(frozen=True)
class Footprint:
    name: str
    sha256: str
    sequence_edges: int
    intervals: tuple[tuple[str, int, int], ...]

    @property
    def length_bp(self):
        return sum(e - s for _, s, e in self.intervals)


def parse_footprint(name: str, raw: bytes, origin: str) -> Footprint:
    """Union inclusive edge endpoints into 0-based half-open spans.

    Reported Size is intentionally unused (caller versions differ). Other
    records, including CoRAL path constraints, are not parsed or validated.
    """
    if origin not in ORIGINS:
        raise ValueError("Declare the original inclusive coordinate origin.")
    if len(raw) > MAX_FILE_BYTES:
        raise ValueError(f"{name}: graph exceeds size limit.")
    offset = ORIGINS.index(origin)
    regions = defaultdict(list)
    header = False
    count = 0
    for line_no, line in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        if line.startswith("SequenceEdge:"):
            header = True
        fields = line.split()
        if not fields or fields[0] != "sequence":
            continue
        if not header or len(fields) < 3:
            raise ValueError(f"{name}:{line_no}: missing sequence header or endpoints.")
        a, b = map(_VERTEX.fullmatch, fields[1:3])
        if (not a or not b or a[1] != b[1] or a[3] != "-" or b[3] != "+"):
            raise ValueError(f"{name}:{line_no}: invalid sequence endpoints.")
        start, end = int(a[2]) - offset, int(b[2]) - offset + 1
        if start < 0 or end <= start:
            raise ValueError(f"{name}:{line_no}: invalid normalized interval.")
        regions[a[1]].append((start, end))
        count += 1
        if count > MAX_EDGES:
            raise ValueError(f"{name}: too many sequence edges.")
    if not count:
        raise ValueError(f"{name}: no sequence edges; cannot assess footprint.")
    merged = []
    for chrom in sorted(regions):
        spans = []
        for start, end in sorted(regions[chrom]):
            if spans and start <= spans[-1][1]:
                spans[-1] = (spans[-1][0], max(end, spans[-1][1]))
            else:
                spans.append((start, end))
        merged.extend((chrom, s, e) for s, e in spans)
    return Footprint(name, hashlib.sha256(raw).hexdigest(), count, tuple(merged))


def intersection_bp(a: Footprint, b: Footprint) -> int:
    """Linear intersection of disjoint sorted intervals, without per-base arrays."""
    i = j = total = 0
    while i < len(a.intervals) and j < len(b.intervals):
        ca, sa, ea = a.intervals[i]
        cb, sb, eb = b.intervals[j]
        if ca < cb:
            i += 1
        elif cb < ca:
            j += 1
        else:
            total += max(0, min(ea, eb) - max(sa, sb))
            if ea <= eb:
                i += 1
            if eb <= ea:
                j += 1
    return total


def load_graph_directory(directory: str | Path) -> dict[str, bytes]:
    """Bounded, nonrecursive reading of explicitly selected graph directories."""
    directory = Path(directory).expanduser()
    if not directory.is_dir():
        raise ValueError(f"Not a graph directory: {directory}")
    files = sorted(directory.glob("*_graph.txt"))
    if not 1 <= len(files) <= MAX_FILES:
        raise ValueError(f"Expected 1–{MAX_FILES} graph files in {directory}.")
    result = {}
    total = 0
    for f in files:
        if not f.is_file() or f.is_symlink():
            raise ValueError(f"Not a regular non-symlink graph file: {f}")
        with f.open("rb") as h:
            data = h.read(min(MAX_FILE_BYTES, MAX_TOTAL_BYTES - total) + 1)
        total += len(data)
        if len(data) > MAX_FILE_BYTES or total > MAX_TOTAL_BYTES:
            raise ValueError("Graph inventory exceeds size limit.")
        result[f.name] = data
    return result


def _groups(a, b, pairs):
    # Bipartite graph: isolated vertices are kept as unmatched inventory entries.
    neighbours = {("A", x.name): set() for x in a}
    neighbours.update({("B", x.name): set() for x in b})
    for row in pairs:
        if row["shared_bp"]:
            u = ("A", row["A_graph"])
            v = ("B", row["B_graph"])
            neighbours[u].add(v)
            neighbours[v].add(u)
    remaining = set(neighbours)
    groups = []
    while remaining:
        seed = min(remaining)
        stack, visited = [seed], set()
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            stack.extend(neighbours[node] - visited)
        remaining -= visited
        ids_a = sorted(x[1] for x in visited if x[0] == "A")
        ids_b = sorted(x[1] for x in visited if x[0] == "B")
        n, m = len(ids_a), len(ids_b)
        kind = ("Unmatched A" if not m else "Unmatched B" if not n else
                "One-to-one" if n == m == 1 else "One-to-many" if n == 1 else
                "Many-to-one" if m == 1 else "Many-to-many")
        groups.append(dict(group_id=len(groups)+1, relationship=kind,
                           A_graphs=ids_a, B_graphs=ids_b,
                           positive_links=sum(len(neighbours["A", x]) for x in ids_a)))
    return groups


def build_amplicon_matching(
    graphs_a: Mapping[str, bytes], graphs_b: Mapping[str, bytes], *,
    caller_a: str, caller_b: str, sample_a: str, sample_b: str,
    assembly_a: str, assembly_b: str, origin_a: str, origin_b: str,
    provenance: str, origin_confirmed: bool, confirmed: bool,
) -> dict:
    """Compare every graph pair for a declared assembly without forced pairing."""
    if not confirmed:
        raise ValueError("Explicit comparison acknowledgement is required.")
    if assembly_a != assembly_b or assembly_a not in ASSEMBLIES:
        raise ValueError("Matching supported reference assemblies are required.")
    if provenance not in PROVENANCE or not all(
        isinstance(x, str) and x.strip() for x in (caller_a, caller_b, sample_a, sample_b)
    ):
        raise ValueError("Declare callers, samples and specimen pairing status.")
    if provenance == PROVENANCE[1] and sample_a.strip() != sample_b.strip():
        raise ValueError("Attested same specimen requires matching sample declarations.")
    for graphs in (graphs_a, graphs_b):
        if not 1 <= len(graphs) <= MAX_FILES:
            raise ValueError("Each inventory must contain 1–100 graph files.")
        if sum(map(len, graphs.values())) > MAX_TOTAL_BYTES:
            raise ValueError("Graph inventory exceeds size limit.")
    a = [parse_footprint(k, graphs_a[k], origin_a) for k in sorted(graphs_a)]
    b = [parse_footprint(k, graphs_b[k], origin_b) for k in sorted(graphs_b)]
    if sum(f.sequence_edges for f in a+b) > MAX_EDGES:
        raise ValueError("Combined sequence-edge limit exceeded.")
    pairs = []
    for x in a:
        sa = x.length_bp
        for y in b:
            sb, shared = y.length_bp, intersection_bp(x, y)
            pairs.append(dict(A_graph=x.name, B_graph=y.name, A_unique_bp=sa,
                              B_unique_bp=sb, shared_bp=shared,
                              A_coverage=shared/sa, B_coverage=shared/sb,
                              jaccard=shared/(sa+sb-shared)))
    groups = _groups(a, b, pairs)
    def inventory(items):
        return [dict(graph=f.name, sha256=f.sha256, sequence_edges=f.sequence_edges,
                     unique_bp=f.length_bp,
                     intervals0=[list(x) for x in f.intervals]) for f in items]
    return dict(schema_version=1, scope=SCOPE, assembly=assembly_a,
                specimen_pairing=provenance, origin_confirmed=bool(origin_confirmed),
                origin_status=("User-confirmed declarations" if origin_confirmed
                               else "Exploratory assumptions"),
                input_A=dict(caller=caller_a, sample=sample_a, origin=origin_a,
                             graphs=inventory(a)),
                input_B=dict(caller=caller_b, sample=sample_b, origin=origin_b,
                             graphs=inventory(b)),
                summary=dict(n_A=len(a), n_B=len(b), n_pairs=len(pairs),
                             n_positive_links=sum(r["shared_bp"]>0 for r in pairs),
                             n_groups=len(groups)),
                pairs=pairs, groups=groups)
