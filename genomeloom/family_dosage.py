"""Experimental, partition-independent relative dosage profiles.

This is conditional single-profile capacity, not fitted abundance, absolute
CN, molecule identity or a classifier. Depth cannot distinguish paths with
identical coordinate multiplicity profiles.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
import math

from genomeloom.reconstruction_engine import _json_bytes
from genomeloom.candidate_prioritisation import family_id

SCOPE = (
    "Maximal disjoint reference-coordinate intervals of constant traversal "
    "multiplicity, ignoring strand and order for depth only. Exact additive "
    "matched-primary-base counts; no proportional splitting of archived mean "
    "depth. Conditional single-profile ceiling = minimum assessed relative "
    "mean interval depth / multiplicity; if any interval is unassessed the "
    "ceiling is partial, and averages can hide local depth bottlenecks. This "
    "is not a statistical bound, fitted abundance, joint allocation, absolute "
    "CN, bias correction, topology classification or physical localisation."
)
MAX_FAMILIES=50_000
MAX_MEASUREMENTS=100_000
MAX_ATOMS=20_000


def digest(obj):
    return hashlib.sha256(_json_bytes(obj)).hexdigest()


def footprint(runs):
    """Sweep exact run coordinates into maximal positive multiplicity spans."""
    events=defaultdict(Counter)
    if not runs or len(runs)>32:
        raise ValueError("Invalid reference-run inventory.")
    for chrom,a,b,d in runs:
        if not isinstance(chrom,str) or not chrom or type(a) is not int or type(b) is not int or not 0<=a<b<=10**12 or d not in ("+","-"):
            raise ValueError("Invalid reference-run geometry.")
        events[chrom][a]+=1
        events[chrom][b]-=1
    answer=[]
    for chrom,e in sorted(events.items()):
        n=0;p=None
        for x,delta in sorted(e.items()):
            if not delta:
                continue
            if n:
                answer.append((chrom,p,x,n))
            n+=delta
            if n<0:
                raise ValueError("Negative traversal multiplicity.")
            p=x
        if n:
            raise ValueError("Unbalanced traversal multiplicity.")
    if sum((b-a)*n for _,a,b,n in answer)!=sum(b-a for _,a,b,_ in runs):
        raise ValueError("Footprint fails traversal mass conservation.")
    return tuple(answer)


class ExactDepthIndex:
    """Exact interval sums via integer endpoint potentials, never interpolate.

    Each measured [a,b) gives D(b)-D(a)=count. Endpoint components allow
    adding/subtracting exact sums; unrelated endpoint components cannot infer
    a count. Reject inconsistent cycles, negative differences and invalid rows.
    """
    def __init__(self,rows):
        adj=defaultdict(list)
        count=0
        for chrom,a,b,n in rows:
            count+=1
            if count>MAX_MEASUREMENTS:
                raise ValueError("Exact depth measurement limit exceeded.")
            if not isinstance(chrom,str) or not chrom or type(a) is not int or type(b) is not int or type(n) is not int or not 0<=a<b<=10**12 or not 0<=n<=10**15:
                raise ValueError("Invalid exact depth interval.")
            left=(chrom,a);right=(chrom,b)
            adj[left].append((right,n));adj[right].append((left,-n))
        self.values={}
        for start in sorted(adj):
            if start in self.values:
                continue
            self.values[start]=(start,0)
            todo=[start];vertices=[]
            while todo:
                u=todo.pop();p=self.values[u][1];vertices.append((u,p))
                for v,n in adj[u]:
                    want=(start,p+n)
                    if v in self.values:
                        if self.values[v]!=want:
                            raise ValueError("Inconsistent exact depth sums.")
                    else:
                        self.values[v]=want;todo.append(v)
            ps=[p for _,p in sorted(vertices)]
            if any(a>b for a,b in zip(ps,ps[1:])):
                raise ValueError("Exact depth sums imply a negative subinterval.")
        self.n_measurements=count

    def count(self,chrom,a,b):
        if type(a) is not int or type(b) is not int or a>=b:
            raise ValueError("Invalid requested depth interval.")
        x=self.values.get((chrom,a));y=self.values.get((chrom,b))
        if x is None or y is None or x[0]!=y[0]:
            return None
        return y[1]-x[1]


def depth_atoms(intervals):
    """Disjoint union partition at all requested interval endpoints."""
    events=defaultdict(Counter)
    for chrom,a,b in intervals:
        if not isinstance(chrom,str) or not chrom or type(a) is not int or type(b) is not int or not 0<=a<b<=10**12:
            raise ValueError("Invalid measurement interval.")
        events[chrom][a]+=1;events[chrom][b]-=1
    atoms=[]
    for chrom,e in sorted(events.items()):
        n=0;p=None
        for x,delta in sorted(e.items()):
            if n:
                atoms.append((chrom,p,x))
            n+=delta;p=x
        if n:
            raise ValueError("Unbalanced measurement intervals.")
    if len(atoms)>MAX_ATOMS:
        raise ValueError("Live measurement atom limit exceeded.")
    return atoms


def _family_rows(families):
    if not 0<len(families)<=MAX_FAMILIES:
        raise ValueError("Invalid family inventory size.")
    seen=set()
    for f in families:
        sample,assembly,topology,fid=(f[k] for k in ("sample","assembly","topology","family_id"))
        if topology not in ("circular","open"):
            raise ValueError("Invalid family topology.")
        runs=tuple(tuple(s) for s in f["exact_reference_runs"])
        profile=footprint(runs)
        if family_id(sample,assembly,topology=="circular",runs)!=fid or fid in seen:
            raise ValueError("Family identity invalid or duplicate.")
        seen.add(fid)
        if sum(b-a for _,a,b,_ in runs)!=f["traversal_length_bp"] or len(runs)!=f["reference_run_occurrences"]:
            raise ValueError("Family traversal length or run count differs.")
        yield f,profile


def profile_inventory(families):
    """Group family IDs by exact full footprint (not merely assessed intervals)."""
    groups={}
    members=[]
    for f,profile in _family_rows(families):
        pid="GL-dose-"+digest([f["sample"],f["assembly"],profile])[:24]
        g=groups.setdefault(pid,dict(sample=f["sample"],assembly=f["assembly"],profile=profile,counts=Counter()))
        if (g["sample"],g["assembly"],g["profile"])!=(f["sample"],f["assembly"],profile):
            raise ValueError("Dosage profile ID collision.")
        g["counts"][f["topology"]]+=1
        members.append((f,pid))
    return groups,members


def assess_families(families,depth_indices,baselines,autosome_lengths,*,min_interval_bp=1000):
    """Return family annotation and unique profile reports without altering ranks."""
    if type(min_interval_bp) is not int or not 1<=min_interval_bp<=100_000:
        raise ValueError("Minimum interval length must be 1–100,000 bp.")
    groups,members=profile_inventory(families)
    profiles={}
    for pid,g in sorted(groups.items()):
        k=(g["sample"],g["assembly"])
        idx=depth_indices[k];baseline=baselines[k];lengths=autosome_lengths[k]
        if type(baseline) not in (int,float) or not math.isfinite(baseline) or baseline<0:
            raise ValueError("Invalid relative-depth baseline.")
        intervals=[]
        for chrom,a,b,n in g["profile"]:
            count=idx.count(chrom,a,b);length=b-a
            # A count may exist even when normalization or minimum interval
            # length precludes its use. Keep it visible.
            in_baseline=chrom in lengths and b<=lengths[chrom]
            mean=None if count is None else count/length
            ratio=mean/baseline if mean is not None and in_baseline and baseline>0 else None
            status=("Outside_autosomal_baseline" if not in_baseline else
                    "Zero_baseline" if baseline==0 else
                    "Below_minimum_interval_length" if length<min_interval_bp else
                    "No_exact_depth_sum" if count is None else "Assessed")
            intervals.append(dict(chrom=chrom,start0=a,end0=b,length_bp=length,multiplicity=n,
                matched_primary_alignment_bases=count,mean_primary_depth=mean,relative_depth=ratio,
                relative_depth_per_occurrence=ratio/n if status=="Assessed" else None,capacity_status=status))
        used=[r for r in intervals if r["capacity_status"]=="Assessed"]
        ceiling=min((r["relative_depth_per_occurrence"] for r in used),default=None)
        bp=sum(r["length_bp"] for r in intervals);assessed_bp=sum(r["length_bp"] for r in used)
        counts=g["counts"]
        profiles[pid]=dict(sample=g["sample"],assembly=g["assembly"],dosage_profile_id=pid,
            coordinate_multiplicity_profile=[list(x) for x in g["profile"]],
            n_circular_families=counts["circular"],n_open_families=counts["open"],n_families=sum(counts.values()),
            same_profile_in_both_topologies=bool(counts["circular"] and counts["open"]),
            footprint_bp=bp,assessed_footprint_bp=assessed_bp,assessed_footprint_fraction=assessed_bp/bp,
            traversal_length_bp=sum(r["length_bp"]*r["multiplicity"] for r in intervals),
            capacity_status="Not_assessed" if not used else "All_intervals_assessed" if len(used)==len(intervals) else "Partial",
            conditional_relative_ceiling=ceiling,unassessed_interval_reasons=dict(Counter(
                r["capacity_status"] for r in intervals if r["capacity_status"]!="Assessed")),
            limiting_intervals=[[r["chrom"],r["start0"],r["end0"]] for r in used if r["relative_depth_per_occurrence"]==ceiling],
            interval_depth=intervals,physical_localisation="Not_assessed",absolute_copy_number="Not_assessed")
    rows=[]
    for f,pid in members:
        p=profiles[pid]
        if p["traversal_length_bp"]!=f["traversal_length_bp"]:
            raise ValueError("Profile traversal length differs.")
        rows.append(dict(sample=f["sample"],assembly=f["assembly"],topology=f["topology"],
            family_id=f["family_id"],review_order=f["review_order"],review_tier=f["review_tier"],
            traversal_length_bp=f["traversal_length_bp"],dosage_profile_id=pid,
            n_families_sharing_profile=p["n_families"],same_profile_in_both_topologies=p["same_profile_in_both_topologies"],
            capacity_status=p["capacity_status"],conditional_relative_ceiling=p["conditional_relative_ceiling"],
            assessed_footprint_fraction=p["assessed_footprint_fraction"],physical_localisation="Not_assessed"))
    return dict(scope=SCOPE,min_interval_bp=min_interval_bp,families=rows,profiles=list(profiles.values()))


def requested_intervals(families):
    groups,_=profile_inventory(families)
    return sorted({(c,a,b) for g in groups.values() for c,a,b,_ in g["profile"]})
