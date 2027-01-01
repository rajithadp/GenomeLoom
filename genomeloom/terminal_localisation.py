"""Experimental, truth-free terminal boundary proposals on a precomputed grid.

Coordinates are zero-based interbase cuts. This module does not construct
graphs, alter candidate paths, generate depth grids or identify physical ends.
"""
from collections.abc import Mapping, Sequence
from copy import deepcopy
from operator import index

import numpy as np


WINDOWS_BP = (1000, 5000, 20000)
POLICIES = (
    "depth_only",
    "depth_peak_corroboration",
    "query_conditioned_depth",
)


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _integer(value):
    """Require integer coordinates rather than silently truncating floats."""
    _require(not isinstance(value, (bool, np.bool_)), "Boolean coordinate")
    try:
        return index(value)
    except TypeError as exc:
        raise ValueError("Expected an integer coordinate") from exc


def _scalar(grid, key):
    value = np.asarray(grid[key])
    _require(value.ndim == 0, f"{key} must be scalar")
    return value.item()


def _validate_grid(grid):
    chrom = _scalar(grid, "chrom")
    start = _integer(_scalar(grid, "start0"))
    end = _integer(_scalar(grid, "end0"))
    _require(isinstance(chrom, str) and bool(chrom), "Invalid grid chromosome")
    _require(0 <= start < end, "Invalid grid region")
    cuts = np.asarray(grid["cut_positions0"])
    _require(cuts.ndim == 1 and cuts.size > 0 and cuts.dtype.kind in "iu",
             "Grid cuts must be a nonempty integer vector")
    _require(np.all(cuts[1:] > cuts[:-1]), "Grid cuts must strictly increase")
    _require(start <= int(cuts[0]) <= int(cuts[-1]) <= end,
             "Grid cuts outside region")
    windows = np.asarray(grid["window_sizes_bp"])
    _require(windows.shape == (3,) and windows.dtype.kind in "iu"
             and tuple(windows.tolist()) == WINDOWS_BP,
             "Expected the frozen 1/5/20 kb depth windows")
    n = len(cuts)
    contrasts = np.asarray(grid["log2_right_over_left"])
    _require(contrasts.shape == (n, 3) and contrasts.dtype.kind == "f",
             "Invalid directional log2 depth contrast array")
    for key in ("left_ambiguous_reference_bases", "right_ambiguous_reference_bases"):
        values = np.asarray(grid[key])
        _require(values.shape == (n, 3) and values.dtype.kind in "iu",
                 f"Invalid array: {key}")
    for side in ("L", "R"):
        for suffix in ("alignment_centre_events", "query_centre_events",
                       "query_left_control_events", "query_right_control_events"):
            key = f"{side}_{suffix}"
            values = np.asarray(grid[key])
            _require(values.shape == (n,) and values.dtype.kind in "iu",
                     f"Invalid array: {key}")
    return chrom, start, end, cuts


def _select_maxima(scores, eligible):
    indexes = np.flatnonzero(eligible)
    if len(indexes) == 0:
        return np.array([], dtype=np.int64)
    best = np.max(scores[indexes])
    return indexes[scores[indexes] == best]


def _corroboration(q, left, right, clean):
    return ((q > 0) & (left >= 0) & (right >= 0)
            & (q > left) & (q > right) & clean)


def _propose(sample_id, hypothesis, grid, cuts):
    """Evaluate one mapped interval using the frozen three-policy rules."""
    h = hypothesis
    hid = h["hypothesis_id"]
    chrom, side = h["chrom"], h["side"]
    lower = _integer(h["lower_cut0_inclusive"])
    upper = _integer(h["upper_cut0_inclusive"])
    _require(side in {"L", "R"}, "Invalid terminal side")
    _require(0 <= lower <= upper, "Invalid inclusive terminal interval")
    lo = np.searchsorted(cuts, lower, side="left")
    hi = np.searchsorted(cuts, upper, side="right")
    sl = slice(lo, hi)
    positions = cuts[sl]
    _require(len(positions) > 0 and positions[0] == lower and positions[-1] == upper,
             f"Exact inclusive interval edges missing from grid: {hid}")

    # Keep the original stored floating-point values and exact equality ties.
    direction = 1 if side == "L" else -1
    contrasts = direction * np.asarray(grid["log2_right_over_left"])[sl]
    positive = np.isfinite(contrasts).all(axis=1) & (contrasts > 0).all(axis=1)
    scores = np.min(contrasts, axis=1)
    q = np.asarray(grid[f"{side}_query_centre_events"])[sl]
    q_left = np.asarray(grid[f"{side}_query_left_control_events"])[sl]
    q_right = np.asarray(grid[f"{side}_query_right_control_events"])[sl]
    alignment = np.asarray(grid[f"{side}_alignment_centre_events"])[sl]
    left_ambiguous = np.asarray(grid["left_ambiguous_reference_bases"])[sl]
    right_ambiguous = np.asarray(grid["right_ambiguous_reference_bases"])[sl]
    clean = (left_ambiguous == 0).all(axis=1) & (right_ambiguous == 0).all(axis=1)
    gate = _corroboration(q, q_left, q_right, clean)
    eligible = positive & gate
    depth_indexes = _select_maxima(scores, positive)
    selections = {
        "depth_only": depth_indexes,
        "depth_peak_corroboration": depth_indexes[gate[depth_indexes]],
        "query_conditioned_depth": _select_maxima(scores, eligible),
    }
    output = {
        "sample_id": sample_id,
        "hypothesis_id": hid,
        "chrom": chrom,
        "side": side,
        "original_lower_cut0_inclusive": lower,
        "original_upper_cut0_inclusive": upper,
        "original_interval_width_bp": upper - lower,
        "candidate_members": deepcopy(h["candidate_members"]),
        "grid_coordinates": len(positions),
        "positive_grid_coordinates": int(positive.sum()),
        "corroborated_grid_coordinates": int(eligible.sum()),
        "policies": {},
    }
    for name, indexes in selections.items():
        chosen = []
        for i in indexes:
            coordinate = int(positions[i])
            chosen.append({
                "coordinate0": coordinate,
                "consensus_score": float(scores[i]),
                "directional_log2_contrast": contrasts[i].tolist(),
                "directional_alignment_events": int(alignment[i]),
                "directional_query_end_events": int(q[i]),
                "query_end_control_events": [int(q_left[i]), int(q_right[i])],
                "query_corroborated": bool(gate[i]),
                "reference_windows_unambiguous": bool(clean[i]),
                "at_interval_edge": coordinate in {lower, upper},
            })
        output["policies"][name] = {
            "status": ("Boundary_hypotheses_available" if chosen
                       else "Abstain_preserve_original_interval"),
            "coordinate_hypotheses": chosen,
            "tie_count": len(chosen),
        }
    return output


def review_terminal_hypotheses(
    sample_id: str,
    hypotheses: Sequence[Mapping],
    grids: Sequence[Mapping],
) -> list[dict]:
    """Return one independent proposal record per input interval, in input order.

    Each hypothesis contains hypothesis_id, chrom, side (L/R), inclusive
    lower_cut0_inclusive/upper_cut0_inclusive and candidate_members. Exactly
    one grid must cover each interval, with explicit coordinates for both
    inclusive edges. A grid follows the frozen boundary NPZ field schema
    documented in docs/TERMINAL_LOCALISATION.md.

    Depth-only is the leading experimental proposal policy; the other two
    policies remain descriptive sensitivity comparisons. The function returns
    all three; it neither picks a candidate nor selects a physical endpoint.
    Grid provenance and the relationship between candidate membership and
    original geometry must be verified by the caller.
    """
    _require(isinstance(sample_id, str) and bool(sample_id), "Invalid sample ID")
    prepared = [(grid, *_validate_grid(grid)) for grid in grids]
    records = []
    seen = set()
    for h in hypotheses:
        hid = h["hypothesis_id"]
        _require(isinstance(hid, str) and bool(hid) and hid not in seen,
                 "Invalid or duplicate terminal hypothesis ID")
        seen.add(hid)
        _require(isinstance(h["chrom"], str) and bool(h["chrom"]),
                 "Invalid chromosome")
        lower = _integer(h["lower_cut0_inclusive"])
        upper = _integer(h["upper_cut0_inclusive"])
        _require(0 <= lower <= upper, "Invalid inclusive terminal interval")
        _require(isinstance(h["candidate_members"], list),
                 "candidate_members must be a list")
        matches = [(grid, cuts) for grid, chrom, start, end, cuts in prepared
                   if chrom == h["chrom"] and start <= lower <= upper <= end]
        _require(len(matches) == 1, f"Expected exactly one covering grid: {hid}")
        grid, cuts = matches[0]
        records.append(_propose(sample_id, h, grid, cuts))
    return records
