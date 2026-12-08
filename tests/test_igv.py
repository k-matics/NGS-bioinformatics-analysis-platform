"""Embedded IGV on the variant-by-variant page: track list, range-served files, access limits."""
import gzip
from pathlib import Path

import pysam

from app.extensions import db
from app.models import SampleFile, StepRun, WorkflowRun
from app.pipelines.comparison.variant_check import COLUMNS
from app.services.igv_service import igv_tracks
from conftest import GRCH38, write_bam


def _vcf(path: Path) -> Path:
    txt = path.with_suffix("")
    txt.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t100\t.\tA\tG\t50\tPASS\t.\n")
    pysam.tabix_index(str(txt), preset="vcf", force=True)
    return Path(str(txt) + ".gz")


def _setup(app, make_sample, reference, tmp_path):
    sample = make_sample()
    results = Path(app.config["RESULTS_DIR"]) / "S1"
    calls = results / "WF-calls"
    (calls / "bam").mkdir(parents=True)
    bam = write_bam(calls / "bam" / "S1.markdup.bam", GRCH38)
    pysam.index(str(bam))
    ours = _vcf(calls / "S1.gatk_hc.filtered.vcf.gz")
    base = _vcf(tmp_path / "provider.vcf.gz")
    noidx = tmp_path / "noindex.bam"
    noidx.write_bytes(b"x")
    files = {}
    for key, role, origin, path in (("bam", "bam", "pipeline", bam), ("ours", "vcf", "pipeline", ours),
                                    ("base", "vcf", "external", base), ("noidx", "bam", "external", noidx)):
        files[key] = SampleFile(sample=sample, role=role, origin=origin, path=str(path), label=key)
        db.session.add(files[key])
    db.session.add(WorkflowRun(run_id="WF-calls", sample=sample, reference=reference, workflow_type="germline",
                               workflow_version="1.3", status="completed", params={}, input_file_ids=[],
                               output_dir=str(calls)))
    db.session.commit()
    check = results / "WF-check"
    check.mkdir()
    tsv = check / "check.variant_check.tsv.gz"
    with gzip.open(tsv, "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        row = {c: "" for c in COLUMNS} | {"CHROM": "chr1", "POS": "100", "REF": "A", "ALT": "G", "TYPE": "SNV",
                                          "STATUS": "found_pass"}
        fh.write("\t".join(row[c] for c in COLUMNS) + "\n")
    run = WorkflowRun(run_id="WF-check", sample=sample, reference=reference, workflow_type="vcf_variant_check",
                      workflow_version="1.0", status="completed",
                      params={"baseline_file_id": files["base"].id},
                      input_file_ids=[files["base"].id, files["ours"].id], output_dir=str(check))
    run.steps.append(StepRun(order=1, key="variant_check", name="check", status="completed",
                             outputs={"variant_tsv": str(tsv)},
                             summary={"baseline": {"label": "base", "source": str(base)},
                                      "query": {"label": "ours", "source": str(ours)},
                                      "by_status": {"found_pass": 1}, "baseline_variants": 1, "skipped": {},
                                      "status_labels": {"found_pass": "Found"}, "pct_found_pass": 100.0,
                                      "pct_found_any": 100.0, "gt_different": 0, "query_only_pass": 0}))
    db.session.add(run)
    db.session.commit()
    return run, files, bam


def test_track_list(app, make_sample, reference, tmp_path):
    run, files, _ = _setup(app, make_sample, reference, tmp_path)
    t = igv_tracks(run)
    assert t["reference"]["usable"]
    assert [v["id"] for v in t["vcfs"]] == [files["base"].id, files["ours"].id] and t["vcfs"][0]["baseline"]
    bams = {b["id"]: b for b in t["bams"]}
    assert bams[files["bam"].id]["default"]                     # the BAM behind our VCF is shown first
    assert not bams[files["noidx"].id]["usable"] and bams[files["noidx"].id]["problem"] == "no index file"


def test_files_served_with_ranges(app, make_sample, reference, tmp_path):
    run, files, bam = _setup(app, make_sample, reference, tmp_path)
    client = app.test_client()
    page = client.get("/workflows/WF-check/variant-check")
    assert page.status_code == 200 and b"igv.min.js" in page.data and b'data-pos="100"' in page.data
    r = client.get(f"/workflows/WF-check/igv/file/{files['bam'].id}/data", headers={"Range": "bytes=0-9"})
    assert r.status_code == 206 and r.data == bam.read_bytes()[:10]
    assert client.get(f"/workflows/WF-check/igv/file/{files['bam'].id}/index").status_code == 200
    assert client.get(f"/workflows/WF-check/igv/file/{files['ours'].id}/index").status_code == 200
    assert client.get("/workflows/WF-check/igv/ref/fasta", headers={"Range": "bytes=0-3"}).status_code == 206
    assert client.get("/workflows/WF-check/igv/ref/fai").status_code == 200
    assert client.get(f"/workflows/WF-check/igv/file/{files['noidx'].id}/index").status_code == 404


def test_other_sample_files_refused(app, make_sample, reference, tmp_path):
    run, files, _ = _setup(app, make_sample, reference, tmp_path)
    other = make_sample("S2")
    secret = tmp_path / "other.vcf.gz"
    secret.write_bytes(b"x")
    f = SampleFile(sample=other, role="vcf", origin="external", path=str(secret))
    fq = SampleFile(sample=run.sample, role="fastq_r1", origin="external", path=str(secret))
    db.session.add(f)
    db.session.add(fq)
    db.session.commit()
    client = app.test_client()
    assert client.get(f"/workflows/WF-check/igv/file/{f.id}/data").status_code == 404     # other sample
    assert client.get(f"/workflows/WF-check/igv/file/{fq.id}/data").status_code == 404    # not BAM/VCF
    assert client.get("/workflows/WF-check/igv/ref/other").status_code == 404


def test_index_fallbacks_for_external_files(app, make_sample, reference, tmp_path):
    """External BAM/VCF without an index next to them: use the index a run made, never write one."""
    import json

    from app.services.igv_service import resolve
    run, files, _ = _setup(app, make_sample, reference, tmp_path)
    ext_bam = write_bam(tmp_path / "provider.bam", GRCH38)
    link_dir = Path(app.config["RESULTS_DIR"]) / "S1" / "WF-calls" / "bam"
    (link_dir / "provider.bam").symlink_to(ext_bam)
    pysam.index(str(link_dir / "provider.bam"))                       # index next to the run-folder link
    raw = tmp_path / "raw_noindex.vcf.gz"
    raw.write_bytes(_vcf(tmp_path / "tmpcopy.vcf.gz").read_bytes())  # bgzipped, but no .tbi beside it
    prep = Path(run.output_dir) / "comparison" / "vcf_inputs"
    prep.mkdir(parents=True)
    copy = _vcf(prep / "base.cmp.vcf.gz")
    (prep / "inputs.json").write_text(json.dumps([{"label": "base", "vcf": str(copy), "source": str(raw)}]))
    fb = SampleFile(sample=run.sample, role="bam", origin="external", path=str(ext_bam), label="prov")
    fv = SampleFile(sample=run.sample, role="truth_vcf", origin="external", path=str(raw), label="raw")
    db.session.add(fb)
    db.session.add(fv)
    db.session.commit()
    data, idx, note = resolve(run, fb)
    assert data == ext_bam and idx == link_dir / "provider.bam.bai" and note is None
    data, idx, note = resolve(run, fv)
    assert data == copy and idx == Path(str(copy) + ".tbi") and "copy" in note
    assert not Path(str(ext_bam) + ".bai").exists() and not Path(str(raw) + ".tbi").exists()
    client = app.test_client()
    assert client.get(f"/workflows/WF-check/igv/file/{fb.id}/index").status_code == 200
    assert client.get(f"/workflows/WF-check/igv/file/{fv.id}/data").data == copy.read_bytes()
