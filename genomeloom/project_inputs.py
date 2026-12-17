"""Bounded local discovery of conventional AA pairs and AC profile candidates.

Discovery is a convenience, not proof of pairing, assembly or caller origin.
No symlinks, archive extraction, downloads, or referenced metadata paths are followed.
"""
from __future__ import annotations

from collections import Counter, deque
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import stat

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.classifier_profiles import parse_profiles
from genomeloom.path_annotations import ORIGINS

MAX_BYTES = 20 * 1024 * 1024
PROFILE_SUFFIX = "_amplicon_classification_profiles.tsv"
_PAIR = re.compile(r"(?P<sample>.+)_(?P<amplicon>amplicon[0-9]+)_(?P<kind>cycles|graph)\.txt")


def _safe_file(root, relative):
    root = Path(root)
    rel = Path(relative)
    if rel.is_absolute() or ".." in rel.parts or not rel.parts:
        raise ValueError("Invalid project-relative path.")
    path = root
    for part in rel.parts:
        path = path / part
        if path.is_symlink():
            raise ValueError(f"Symbolic link is not a project input: {relative}")
    if not stat.S_ISREG(path.stat().st_mode):
        raise ValueError(f"Not a regular file: {relative}")
    return path


def _read(root, relative, limit=MAX_BYTES):
    path = _safe_file(root, relative)
    with path.open("rb") as f:
        raw = f.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"Input exceeds project read limit: {relative}")
    return raw


def scan_project(directory, *, max_depth=5, max_entries=10000, max_profiles=100,
                 max_profile_bytes=40 * 1024 * 1024):
    """Inventory same-directory pairs and exact profile-key counts, never choose a pair.

    Depth counts directory levels below the supplied root. Entry and profile
    limits bound discovery work; omitted entries are reported, not assumed absent.
    """
    if not str(directory).strip():
        raise ValueError("Enter a local project directory.")
    if min(max_depth, max_entries, max_profiles, max_profile_bytes) < 0:
        raise ValueError("Scan limits must be nonnegative.")
    root = Path(directory).expanduser().resolve(strict=True)
    if not root.is_dir():
        raise ValueError("Project root is not a directory.")
    groups, profiles, warnings = {}, [], []
    queue = deque([(root, 0)])
    entries = profile_bytes = profile_count = 0
    truncated = False
    while queue and entries < max_entries:
        folder, depth = queue.popleft()
        try:
            with os.scandir(folder) as listing:
                for entry in listing:
                    if entries >= max_entries:
                        truncated = True
                        break
                    entries += 1
                    if entry.name.startswith(".") or entry.is_symlink():
                        continue
                    if entry.is_dir(follow_symlinks=False):
                        if depth < max_depth:
                            queue.append((Path(entry.path), depth + 1))
                        else:
                            truncated = True
                        continue
                    if not entry.is_file(follow_symlinks=False):
                        continue
                    relative = Path(entry.path).relative_to(root).as_posix()
                    match = _PAIR.fullmatch(entry.name)
                    if match:
                        sample, amp, kind = (match[k] for k in ("sample", "amplicon", "kind"))
                        pair_id = str(Path(relative).parent / (sample + "_" + amp))
                        group = groups.setdefault(pair_id, dict(id=pair_id, sample=sample, amplicon=amp))
                        group[kind] = relative
                    elif entry.name.endswith(PROFILE_SUFFIX):
                        if profile_count >= max_profiles or profile_bytes >= max_profile_bytes:
                            truncated = True
                            continue
                        profile_count += 1
                        record = dict(id=relative, sha256=None, counts={}, error=None)
                        budget = min(MAX_BYTES, max_profile_bytes - profile_bytes)
                        read_completed = False
                        try:
                            # Account for bytes read even when the TSV fails parsing.
                            raw = _read(root, relative, budget)
                            profile_bytes += len(raw)
                            read_completed = True
                            _, rows = parse_profiles(raw.decode("utf-8-sig"))
                            record.update(sha256=sha256(raw).hexdigest(),
                                          counts=dict(Counter((r["sample_name"], r["amplicon_number"])
                                                              for _, r in rows)))
                        except (OSError, UnicodeError, ValueError) as exc:
                            record["error"] = str(exc)
                            # Failed/oversized reads must still consume the aggregate budget.
                            if not read_completed:
                                profile_bytes += budget
                            truncated = True
                        profiles.append(record)
        except OSError as exc:
            warnings.append(f"Could not inspect {folder.relative_to(root)}: {exc}")
            truncated = True
    if queue or truncated or entries >= max_entries:
        warnings.append("Inventory may be incomplete (scan limits or unreadable inputs).")
    pairs = sorted((g for g in groups.values() if "cycles" in g and "graph" in g),
                   key=lambda g: g["id"])
    unmatched = sorted(g["id"] for g in groups.values() if "cycles" not in g or "graph" not in g)
    return dict(root=str(root), pairs=pairs, unmatched=unmatched,
                profiles=sorted(profiles, key=lambda p:p["id"]), warnings=warnings,
                entries=entries)


def profile_candidates(scan, pair):
    """Return all exact-key candidates, including ambiguous profile files."""
    key = pair["sample"], pair["amplicon"]
    return [dict(id=p["id"], n_matches=p["counts"][key], sha256=p["sha256"])
            for p in scan["profiles"] if key in p["counts"]]


def activate_project(scan, *, pair_id, assembly, origin=None, confirmed=False,
                     profile_id=None, classifier_confirmed=False, classifier_version=None):
    """Read/parse one explicitly selected pair, with optional attested AC profile."""
    if not confirmed or assembly not in ("GRCh37", "GRCh38") or origin not in (None, *ORIGINS):
        raise ValueError("Confirm the AA pair and declare its reference assembly and coordinate origin (or unspecified).")
    pair = next((p for p in scan["pairs"] if p["id"] == pair_id), None)
    if pair is None:
        raise ValueError("Select one discovered AA pair.")
    root = scan["root"]
    project = dict(root=root, pair_id=pair_id, sample=pair["sample"], amplicon=pair["amplicon"],
                   assembly=assembly, origin=origin, profile_path=None, profile_sha256=None,
                   classifier_version=None)
    for kind in ("cycles", "graph"):
        raw = _read(root, pair[kind])
        project.update({kind+"_text":raw.decode("utf-8-sig"), kind+"_sha256":sha256(raw).hexdigest(),
                        kind+"_relative":pair[kind], kind+"_name":Path(pair[kind]).name})
    parse_cycles(project["cycles_text"], source="AmpliconArchitect", assembly=assembly)
    parse_graph(project["graph_text"], assembly=assembly)
    if profile_id is not None:
        candidate = next((p for p in profile_candidates(scan, pair)
                          if p["id"] == profile_id and p["n_matches"] == 1), None)
        if candidate is None or not classifier_confirmed:
            raise ValueError("Select a unique exact profile match and confirm classifier input pairing.")
        project.update(profile_path=str(Path(root) / profile_id), profile_relative=profile_id,
                       profile_sha256=candidate["sha256"], classifier_version=classifier_version or None)
        check_project_profile(project)
    identity_fields = {k:v for k,v in project.items() if not k.endswith("_text")}
    project["id"] = sha256(json.dumps(identity_fields,sort_keys=True).encode()).hexdigest()
    return project


def check_project_profile(project):
    """Fail closed if selected profile bytes have changed since discovery."""
    if not project["profile_path"]:
        raise ValueError("No classifier profile selected in this project.")
    raw = _read(project["root"], project["profile_relative"])
    if sha256(raw).hexdigest() != project["profile_sha256"]:
        raise ValueError("Selected classifier profile changed. Clear the loaded project, rescan and confirm again.")
    return Path(project["profile_path"])
