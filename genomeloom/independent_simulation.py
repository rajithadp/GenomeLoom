"""Small, fixed, truth-separated synthetic long-read benchmark (not an ONT error model)."""
from __future__ import annotations

import gzip
import hashlib
import json
import random
from pathlib import Path

SCHEMA = 1
SEED = 8172026
CHROM_LENGTH = 1_400_000
BACKGROUND_DEPTH = 2
ERROR_RATE = 0.02
TOLERANCES = (10, 50)
SCENARIOS = ("strict_0", "ordinary_20", "coherent_2", "coherent_5", "coherent_10", "coherent_20")
A = ("chr1", 186000, 514000, "+")
B = ("chr1", 853000, 1157000, "+")
C = ("chr2", 245000, 575000, "+")
D = ("chr3", 345000, 655000, "+")
BR = (*B[:3], "-")
# (circular, ordered fragments, added simulated source-base depth)
CASES = {
    "GL-SIM-01": ("single-region circle", [(True, [A], 24)]),
    "GL-SIM-02": ("multi-region circle", [(True, [A, B], 24)]),
    "GL-SIM-03": ("multi-chromosome circle", [(True, [A, C, D], 24)]),
    "GL-SIM-04": ("repeated fragment", [(True, [A, C, C], 24)]),
    "GL-SIM-05": ("inverted fragment", [(True, [A, BR, C], 24)]),
    "GL-SIM-06": ("two circles with shared sequence", [(True, [A, C], 24), (True, [A, BR], 12)]),
    "GL-SIM-07": ("amplified linear negative", [(False, [A, B, C], 24)]),
    "GL-SIM-08": ("background-only negative", []),
}
_RC = str.maketrans("ACGT", "TGCA")


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def reverse_complement(sequence):
    return sequence.translate(_RC)[::-1]


def template_sequence(reference, fragments):
    return "".join(reference[c][a:b] if d == "+" else reverse_complement(reference[c][a:b])
                   for c, a, b, d in fragments)


def source_read(seq, start, length, circular):
    if circular:
        return seq[start:start+length] if start+length <= len(seq) else (seq[start:] + seq * (length//len(seq)+1))[:length]
    if start < 0 or start + length > len(seq):
        raise ValueError("Linear read would cross a template end.")
    return seq[start:start + length]


def mutate(seq, rng, rate=ERROR_RATE):
    """Fixed number of uniformly placed, single-base substitution/insertion/deletion events."""
    result = []
    prev = 0
    for i in sorted(rng.sample(range(len(seq)), round(len(seq)*rate))):
        result.append(seq[prev:i])
        kind = rng.randrange(3)
        if kind == 0:
            result.append(rng.choice("ACGT".replace(seq[i], "")))
        elif kind == 1:
            result.append(rng.choice("ACGT") + seq[i])
        # deletion contributes nothing
        prev = i+1
    result.append(seq[prev:])
    return "".join(result)


def read_jobs(length, depth, circular, rng):
    """Exactly length*depth source bases, allowing the last read to be shorter."""
    remaining = length*depth
    while remaining:
        n = min(rng.randint(8000, 20000), remaining, length)
        start = rng.randrange(length if circular else length-n+1)
        yield start, n, bool(rng.randrange(2))
        remaining -= n


def generate(out, samples=None):
    """Write blind inputs and a separate truth directory. Refuse overwrite."""
    out = Path(out)
    samples = list(CASES) if samples is None else list(samples)
    if not samples or len(samples) != len(set(samples)) or not set(samples) <= CASES.keys():
        raise ValueError("Choose distinct fixed sample identifiers.")
    out.mkdir(parents=True, exist_ok=False)
    inputs, truth = out/"inputs", out/"truth"
    inputs.mkdir()
    truth.mkdir()
    rng = random.Random(SEED)
    reference = {f"chr{i}": "".join(rng.choices("ACGT", k=CHROM_LENGTH)) for i in range(1,5)}
    fasta = inputs/"reference.fa"
    with fasta.open("x") as f:
        for chrom, seq in reference.items():
            f.write(f">{chrom}\n")
            for i in range(0,len(seq),80):
                f.write(seq[i:i+80]+"\n")
    ref_sha = sha256(fasta)
    manifest = dict(schema_version=SCHEMA, assembly="Synthetic", reference_sha256=ref_sha,
                    samples={}, generator_seed=SEED)
    for sample in samples:
        label, molecules = CASES[sample]
        rng = random.Random(SEED+int(sample[-2:]))
        sources = [(s, False, BACKGROUND_DEPTH) for s in reference.values()]
        sources += [(template_sequence(reference, frags), circ, depth)
                    for circ, frags, depth in molecules]
        jobs = [(i,a,n,rev) for i,(seq,circ,depth) in enumerate(sources)
                for a,n,rev in read_jobs(len(seq),depth,circ,rng)]
        rng.shuffle(jobs)
        fq = inputs/(sample+".fastq.gz")
        # No sample class, molecule identity or coordinates in read identifiers.
        with fq.open("xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            for j,(i,a,n,rev) in enumerate(jobs,1):
                seq,circ,_ = sources[i]
                r = source_read(seq,a,n,circ)
                r = mutate(reverse_complement(r) if rev else r, rng)
                f.write(f"@READ{j:08d}\n{r}\n+\n{'5'*len(r)}\n".encode("ascii"))
        row = dict(reads_sha256=sha256(fq), n_reads=len(jobs))
        manifest["samples"][sample] = row
        write_json(truth/(sample+".json"), dict(schema_version=SCHEMA,sample=sample,assembly="Synthetic",
            reference_sha256=ref_sha, **row, label=label, background_source_depth=BACKGROUND_DEPTH,
            error_event_fraction=ERROR_RATE,
            molecules=[dict(id=f"T{i}", circular=circ, fragments=frags, source_depth=depth)
                       for i,(circ,frags,depth) in enumerate(molecules,1)]))
        print(sample, len(jobs), "reads", flush=True)
    write_json(inputs/"manifest.json",manifest)


def endpoint(fragment, entry):
    c,a,b,d = fragment
    left = (d=="+") == entry
    return (c,a if left else b,"L" if left else "R")


def truth_pairs(molecules):
    pairs = set()
    for m in molecules:
        f = m["fragments"]
        for a,b in zip(f, f[1:] + (f[:1] if m["circular"] else [])):
            p,q = endpoint(a,False),endpoint(b,True)
            if p[:2] == q[:2] and p[2] != q[2]:
                continue  # contiguous reference transition, not a variant
            pairs.add(tuple(sorted((p,q))))
    return sorted(pairs)


def pair_matches(a,b,tol):
    def eq(p,q):
        return p[0]==q[0] and p[2]==q[2] and abs(p[1]-q[1])<=tol
    return any(eq(a[0],x[0]) and eq(a[1],x[1]) for x in (b,b[::-1]))


def maximum_matching(truth, predicted, compatible):
    """Max-cardinality bipartite matching; an observation cannot satisfy two truths."""
    edges = [[j for j,p in enumerate(predicted) if compatible(t,p)] for t in truth]
    match = {}
    def augment(i, seen):
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in match or augment(match[j], seen):
                match[j]=i
                return True
        return False
    for i in range(len(truth)):
        augment(i,set())
    return sorted((i,j) for j,i in match.items())


def metrics(n_truth,n_pred,n_match):
    return dict(truth=n_truth,predicted=n_pred,matched=n_match,
                precision=n_match/n_pred if n_pred else None,
                recall=n_match/n_truth if n_truth else None,
                f1=2*n_match/(n_truth+n_pred) if n_truth+n_pred else None)


def candidate_runs(candidate,circular):
    """Independent collapse of only explicitly marked reference edges."""
    f = candidate["fragments"]
    if circular:
        i = next(i for i,x in enumerate(f) if x["junction_kind"]=="variant")+1
        f = f[i:]+f[:i]
    spans = []
    for i,x in enumerate(f):
        c,a,b,d = (x[k] for k in ("chromosome","start0","end0","orientation"))
        if i and f[i-1]["junction_kind"]=="reference":
            pc,pa,pb,pd = spans.pop()
            if pc!=c or pd!=d or (pb!=a if d=="+" else pa!=b):
                raise ValueError("Noncollinear reference edge.")
            spans.append((c,min(a,pa),max(b,pb),d))
        else:
            spans.append((c,a,b,d))
    if sum(b-a for _,a,b,_ in spans)!=candidate["traversal_length_bp"]:
        raise ValueError("Candidate length mismatch.")
    return spans


def traversal_matches(truth,pred,circular,tol):
    if len(truth)!=len(pred):
        return False
    rev = [(c,a,b,"-" if d=="+" else "+") for c,a,b,d in reversed(pred)]
    for p in (list(pred),rev):
        for i in (range(len(p)) if circular else (0,)):
            if all(a[0]==b[0] and a[3]==b[3] and abs(a[1]-b[1])<=tol and abs(a[2]-b[2])<=tol
                   for a,b in zip(truth,p[i:]+p[:i])):
                return True
    return False


def discovery_coverage(molecules,regions):
    """Base-weighted coverage of the union of truth fragments, not repeated copies."""
    def union(intervals):
        out=[]
        for a,b in sorted(intervals):
            if out and a<=out[-1][1]:
                out[-1]=(out[-1][0],max(b,out[-1][1]))
            else:
                out.append((a,b))
        return out
    truth={}
    for m in molecules:
        for c,a,b,_ in m["fragments"]:
            truth.setdefault(c,[]).append((a,b))
    n=covered=0
    for c,intervals in truth.items():
        selected=union((r["start0"],r["end0"]) for r in regions if r["chrom"]==c)
        for a,b in union(intervals):
            n+=b-a
            covered+=sum(max(0,min(b,y)-max(a,x)) for x,y in selected)
    return dict(truth_unique_bp=n,covered_bp=covered,fraction=covered/n if n else None)
