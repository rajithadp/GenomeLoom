"""Experimental single-architecture local depth proportionality.

For a fixed regional graph, compare emitted multiplicity profiles on the
same predeclared length-filtered segment observations. Include unused and
zero-depth segments. Fit only one nonnegative global scale, no intercept.
Equivalent proportional profiles are inseparable. This model is conditional
on negligible background and one predominant architecture; not absolute CN,
mixture abundance, significance, or physical circularity.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
import hashlib
import math

from genomeloom.reconstruction_engine import validate_graph, _json_bytes

METHOD = "GenomeLoom experimental local single-architecture depth proportionality v0.1"
SCOPE = (
    "Length-weighted nonnegative single-profile scale fit on the same saved regional matched-alignment "
    "depths. All eligible segments, including zero-depth and candidate-unused segments, enter the loss. "
    "Assumes negligible background, approximately uniform sampling and one predominant architecture. "
    "Proportional profiles and paths sharing assessed multiplicity ratios are indistinguishable. "
    "No baseline, absolute copy number, mixture fitting, physical localisation or calibrated confidence. "
    "Junction support is descriptive and not mixed into the loss. Only emitted bounded candidates are compared."
)
TIE_ATOL = 1e-12


def _check(ok, msg):
    if not ok:
        raise ValueError(msg)


def _depth_inventory(evidence, segments):
    rows = {}
    for d in evidence["segment_depth"]:
        sid=d["segment_id"]
        _check(sid in segments and sid not in rows,"Invalid or duplicate depth segment.")
        s=segments[sid]
        _check((d["chrom"],d["start0"],d["end0"])==(s.chrom,s.start0,s.end0),"Depth segment geometry differs.")
        bases=d["matched_alignment_bases"]
        depth=d["mean_matched_alignment_depth"]
        _check(type(bases) is int and bases>=0 and type(depth) in (int,float) and
               math.isfinite(depth) and depth>=0 and math.isclose(depth,bases/s.length,rel_tol=1e-12,abs_tol=1e-12),
               "Depth arithmetic or count differs.")
        _check(type(d["n_distinct_read_keys"]) is int and d["n_distinct_read_keys"]>=0,
               "Invalid depth read-key count.")
        rows[sid]=dict(segment_id=sid,chrom=s.chrom,start0=s.start0,end0=s.end0,
                       length_bp=s.length,matched_alignment_bases=bases,
                       mean_matched_alignment_depth=bases/s.length,
                       n_distinct_read_keys=d["n_distinct_read_keys"])
    _check(set(rows)==set(segments),"Incomplete depth inventory.")
    return [rows[s] for s in sorted(rows,key=lambda sid:(segments[sid].chrom,segments[sid].start0,sid))]


def _variant_inventory(evidence, junctions):
    inv={}
    for j in evidence["junction_evidence"]:
        jid=j["junction_id"]
        _check(jid in junctions and jid not in inv and j["kind"]==junctions[jid].kind,
               "Invalid or duplicate junction support.")
        n=j["n_distinct_read_keys"]
        _check(type(n) is int and n>=1,"Invalid distinct junction read-key count.")
        inv[jid]=n
    _check(set(inv)==set(junctions),"Incomplete junction support.")
    return {j:n for j,n in inv.items() if junctions[j].kind=="variant"}


def primitive_profile(multiplicities):
    """Scale-free nonnegative integer ratio; zero vector is unassessable."""
    m=tuple(multiplicities)
    _check(all(type(x) is int and x>=0 for x in m),"Invalid multiplicity vector.")
    g=math.gcd(*m)
    return (tuple(x//g for x in m),g) if g else (None,0)


def proportional_fit(profile, observations):
    """Return descriptive normalized squared and RMS residuals.

    Profile is an integer primitive vector. Observation lengths are weights.
    Scaling observed depths by their maximum stabilizes the arithmetic.
    """
    _check(len(profile)==len(observations) and any(profile),"Invalid assessed profile.")
    depth=[r["mean_matched_alignment_depth"] for r in observations]
    lens=[r["length_bp"] for r in observations]
    maximum=max(depth,default=0)
    _check(maximum>0,"No positive depth to fit.")
    y=[d/maximum for d in depth]
    denominator=math.fsum(l*m*m for l,m in zip(lens,profile))
    scale=math.fsum(l*m*d for l,m,d in zip(lens,profile,y))/denominator
    norm=math.fsum(l*d*d for l,d in zip(lens,y))
    loss=math.fsum(l*(d-scale*m)**2 for l,d,m in zip(lens,y,profile))/norm
    # Analytic least-squares scale is nonnegative for nonnegative data.
    _check(math.isfinite(loss) and 0<=loss<=1+TIE_ATOL,"Invalid local fit residual.")
    loss=min(1.,loss)
    return dict(depth_per_primitive_occurrence=scale*maximum,
                relative_squared_residual=loss,relative_rms_residual=math.sqrt(loss),
                predicted_depth=[scale*maximum*m for m in profile])


def fit_local_profiles(evidence, report, *, min_segment_bp=10000, confirmed=False):
    """Compare circular and exposed-port open inventories separately.

    Requires a previously verified reference-run report from this evidence
    graph. The validation CLI independently regenerates all walks. This
    function checks inventories, multiplicities and geometry before fitting.
    """
    _check(confirmed is True,"Explicitly confirm the conditional single-architecture model.")
    _check(type(min_segment_bp) is int and 1<=min_segment_bp<=5_000_000,"Invalid minimum segment length.")
    graph=evidence["graph"]
    _check(graph==report["source_graph"] and
           report["graph_sha256"]==hashlib.sha256(_json_bytes(graph)).hexdigest(),"Graph identity differs.")
    segments,junctions,_,_=validate_graph(graph)
    inventory=_depth_inventory(evidence,segments)
    variants=_variant_inventory(evidence,junctions)
    obs=[r for r in inventory if r["length_bp"]>=min_segment_bp]
    eligible_status=("Assessed" if sum(r["matched_alignment_bases"]>0 for r in obs)>=2 else
                     "Not_assessed_fewer_than_two_positive_depth_segments")
    result={}
    junction_use={j:dict(junction_id=j,n_distinct_read_keys=n,
                         circular_candidate_ids=[],open_candidate_ids=[])
                  for j,n in sorted(variants.items())}
    for topology in ("circular","open"):
        candidates=report[topology+"_candidates"]
        _check(len(candidates)==report["n_"+topology+"_candidates"] and
               len({c["id"] for c in candidates})==len(candidates),"Candidate inventory differs.")
        search=report[topology+"_search"]["status"]
        _check(search in ("Complete_within_declared_bounds","Truncated"),"Unrecognized search status.")
        groups=defaultdict(list)
        members=[]
        for c in candidates:
            m=Counter(f["segment_id"] for f in c["fragments"])
            j=Counter(f["outgoing_junction"] for f in c["fragments"] if f["outgoing_junction"] is not None)
            _check(dict(m)==c["segment_multiplicities"] and set(m)<=set(segments) and
                   dict(j)==c["junction_multiplicities"] and set(j)<=set(junctions),
                   "Candidate multiplicity inventory differs.")
            _check(c["traversal_length_bp"]==sum(segments[s].length*n for s,n in m.items()),
                   "Candidate traversal length differs.")
            v=sorted(set(j)&set(variants))
            _check(bool(v),"Candidate has no variant transitions.")
            for jid in v:
                junction_use[jid][topology+"_candidate_ids"].append(c["id"])
            raw=tuple(m[r["segment_id"]] for r in obs)
            profile,gcd=primitive_profile(raw)
            row=dict(candidate_id=c["id"],traversal_length_bp=c["traversal_length_bp"],
                     reference_run_occurrences=c["reference_run_occurrences"],
                     assessed_multiplicities=list(raw),profile_multiplier=gcd,
                     profile_id=None,rank=None,fit_status=eligible_status,
                     min_variant_read_keys=min(variants[jid] for jid in v),
                     variant_support=[dict(junction_id=jid,n_distinct_read_keys=variants[jid],
                                           occurrences=j[jid]) for jid in v])
            members.append(row)
            if eligible_status!="Assessed":
                continue
            if profile is None:
                row["fit_status"]="Not_assessed_no_occurrence_on_eligible_segments"
                continue
            groups[profile].append(row)
        profiles=[]
        for vector,rows in sorted(groups.items()):
            pid="GL-local-"+hashlib.sha256(_json_bytes([report["graph_sha256"],topology,min_segment_bp,vector])).hexdigest()[:24]
            fit=proportional_fit(vector,obs)
            row=dict(profile_id=pid,primitive_multiplicities=list(vector),rank=None,
                     candidate_ids=sorted(r["candidate_id"] for r in rows),
                     n_candidates=len(rows),**fit)
            profiles.append(row)
            for x in rows:
                x["profile_id"]=pid
        profiles.sort(key=lambda p:(p["relative_squared_residual"],p["profile_id"]))
        rank=0
        anchor=None
        rank_by_id={}
        for p in profiles:
            loss=p["relative_squared_residual"]
            if anchor is None or loss-anchor>TIE_ATOL:
                rank+=1
                anchor=loss
            p["rank"]=rank
            rank_by_id[p["profile_id"]]=rank
        if profiles:
            status=("Ranked_emitted_profiles_within_declared_bounds" if search=="Complete_within_declared_bounds"
                    else "Ranked_emitted_profiles_search_truncated")
        elif members:
            status=eligible_status if eligible_status!="Assessed" else "Not_assessed_no_candidate_on_eligible_segments"
        else:
            status="No_emitted_candidates"
        best={p["profile_id"] for p in profiles if p["rank"]==1}
        for row in members:
            if row["profile_id"] in rank_by_id:
                row["rank"]=rank_by_id[row["profile_id"]]
        members.sort(key=lambda x:(x["rank"] is None,x["rank"] or 0,x["candidate_id"]))
        result[topology]=dict(search_status=search,status=status,n_candidates=len(members),
                              n_profiles=len(profiles),n_unassessed=sum(x["rank"] is None for x in members),
                              n_best_profiles=len(best),n_best_candidates=sum(x["profile_id"] in best for x in members),
                              profiles=profiles,candidates=members)
    for row in junction_use.values():
        jid=row["junction_id"]
        for topology in ("circular","open"):
            ids=sorted(row[topology+"_candidate_ids"])
            row[topology+"_candidate_ids"]=ids
            row[topology+"_n_candidates"]=len(ids)
            best_ids={x["candidate_id"] for x in result[topology]["candidates"] if x["rank"]==1}
            row[topology+"_n_best_candidates"]=len(best_ids&set(ids))
            row[topology+"_usage_status"]=("Used_by_emitted_candidates" if ids else
                 "Not_used_within_declared_bounds" if result[topology]["search_status"]=="Complete_within_declared_bounds"
                 else "Not_used_in_truncated_search")
    return dict(schema_version=1,method=METHOD,scope=SCOPE,graph_sha256=report["graph_sha256"],
                sample=graph["sample"],assembly=graph["assembly"],
                settings=dict(min_segment_bp=min_segment_bp,numerical_tie_absolute_tolerance=TIE_ATOL),
                n_graph_segments=len(inventory),n_assessed_segments=len(obs),
                n_positive_depth_segments=sum(r["matched_alignment_bases"]>0 for r in obs),
                observation_status=eligible_status,observations=deepcopy(obs),
                circular=result["circular"],open=result["open"],
                junction_review=list(junction_use.values()),physical_localisation="Not_assessed")
