"""Tracks for the embedded IGV viewer (igv.js) on the variant-by-variant page.

igv.js runs in the browser and reads indexed files over HTTP with byte-range requests, so the
BAM, VCF and reference FASTA are never copied or converted. Only these files can be served:
* the run's reference FASTA (+ .fai);
* VCF and BAM files registered to the run's sample (``SampleFile`` with role vcf/truth_vcf/bam),
  with their index. Input folders are never written to, so for an external file without an index
  next to it, an index the platform already made inside a run folder of the same sample is used:
  - BAM: the index ``bam_prepare`` wrote next to its link to that BAM (``<run>/bam/x.bam.bai``);
  - VCF: the indexed copy this check prepared from it (``comparison/vcf_inputs/<label>.cmp.vcf.gz``,
    restricted to the check's regions - the track says so).
Nothing is written; a file for which no index exists is listed but cannot be shown.
"""
from __future__ import annotations

from pathlib import Path
import json

from ..extensions import db
from ..models import SampleFile, WorkflowRun

ROLES = {"bam": "bam", "vcf": "vcf", "truth_vcf": "vcf"}
INDEX_SUFFIXES = {"bam": (".bai", ".csi"), "vcf": (".tbi", ".csi"), "fasta": (".fai",)}


def index_for(path: str | Path, role: str) -> Path | None:
    """The index file next to a data file (x.bam.bai or x.bai; x.vcf.gz.tbi; x.fa.fai)."""
    p = Path(path)
    for suffix in INDEX_SUFFIXES.get(role, ()):
        cand = Path(str(p) + suffix)
        if cand.is_file():
            return cand
    if role == "bam" and p.with_suffix(".bai").is_file():
        return p.with_suffix(".bai")
    return None


def run_file(run: WorkflowRun, file_id: int) -> SampleFile | None:
    """A BAM/VCF file of the run's sample, or None (never a file of another sample)."""
    f = db.session.get(SampleFile, file_id)
    if f is None or f.sample_pk != run.sample_pk or f.role not in ROLES:
        return None
    return f


def _prepared_copy(run: WorkflowRun, path: Path) -> Path | None:
    """The indexed copy of `path` that this comparison run prepared (vcf_inputs/inputs.json)."""
    for manifest in Path(run.output_dir).glob("*/vcf_inputs/inputs.json"):
        try:
            entries = json.loads(manifest.read_text())
        except (OSError, ValueError):
            continue
        for e in entries:
            if path in (Path(e.get("source", "")), Path(e.get("raw", ""))):
                copy = Path(e.get("vcf", ""))
                if copy.is_file() and copy.parent == manifest.parent and index_for(copy, "vcf"):
                    return copy
    return None


def _index_via_run_link(run: WorkflowRun, path: Path) -> Path | None:
    """An index made next to a run-folder link that points to `path` (same sample only)."""
    target = path.resolve()
    for other in run.sample.runs:
        for link in Path(other.output_dir).glob("bam/*.bam"):
            if link.is_symlink() and link.resolve() == target:
                idx = index_for(link, "bam")
                if idx is not None:
                    return idx
    return None


def resolve(run: WorkflowRun, f: SampleFile) -> tuple[Path | None, Path | None, str | None]:
    """(data path, index path, note) igv.js should read for file `f`; (None, None, problem) if none."""
    role = ROLES[f.role]
    p = Path(f.path)
    if not p.is_file():
        return None, None, "file missing"
    idx = index_for(p, role)
    if idx is not None:
        return p, idx, None
    if role == "bam":
        idx = _index_via_run_link(run, p)
        if idx is not None:
            return p, idx, None
    else:
        copy = _prepared_copy(run, p)
        if copy is not None:
            return copy, index_for(copy, "vcf"), "copy prepared by this check (its regions only)"
    return None, None, "no index file"


def _track(run: WorkflowRun, f: SampleFile, default: bool) -> dict:
    data, _, note = resolve(run, f)
    usable = data is not None
    return {"id": f.id, "role": ROLES[f.role], "name": f.label or Path(f.path).name, "file": Path(f.path).name,
            "default": default and usable, "usable": usable,
            "problem": None if usable else note, "note": note if usable else None}


def igv_tracks(run: WorkflowRun) -> dict:
    """Reference + track list for one variant-check run. VCF tracks: the VCFs the check compared
    (baseline first). BAM tracks: every BAM of the sample; the BAM(s) that produced the compared
    VCFs are switched on by default, the others can be added."""
    from .site_inspect import bam_for_vcf
    ids = list(run.input_file_ids or [])
    baseline = (run.params or {}).get("baseline_file_id")
    if baseline in ids:
        ids.remove(baseline)
        ids.insert(0, baseline)
    files = [f for f in (run_file(run, fid) for fid in ids) if f is not None]
    vcfs = []
    for f in files:
        if ROLES[f.role] == "vcf":
            t = _track(run, f, True)
            t["baseline"] = f.id == baseline
            vcfs.append(t)
    defaults = set()
    for f in files:
        if ROLES[f.role] == "vcf" and f.id != baseline:
            bam = bam_for_vcf(run.sample, f.path)
            if bam is not None:
                defaults.add(bam.id)
    bams = [_track(run, f, f.id in defaults) for f in run.sample.files if f.role == "bam"]
    ref = run.reference
    fasta = Path(ref.fasta_path) if ref else None
    ref_ok = bool(fasta and fasta.is_file() and index_for(fasta, "fasta"))
    return {"reference": {"name": ref.name if ref else None, "usable": ref_ok}, "vcfs": vcfs, "bams": bams}
