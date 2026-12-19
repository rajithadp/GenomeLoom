"""Guided local ONT BAM → external Decoil pipeline.

Only the explicitly supported Decoil 2.0.2 command is launched. The engine is
already installed in a separate Conda environment. No downloads or installation,
independent ecDNA calls, or sample/assembly verification are implied.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone

from genomeloom.native_workspace_data import load_native_files, source_details

ENGINE_VERSION = "2.0.2"
ENGINE = "Decoil sv-reconstruct"
GIB = 1024**3
START_FREE = 15*GIB
STOP_FREE = 5*GIB
FILTERED = "reconstruct.ecDNA.filtered.bed"
SCOPE = ("External Decoil-reported filtered circular candidates from user-declared aligned long-read WGS. "
         "GenomeLoom orchestrates the local workflow and displays native records; it does not independently "
         "reconstruct or classify ecDNA or establish physical localisation. A zero candidate count is not evidence "
         "of ecDNA absence.")
ACTIVE = {"Queued","Running","Cancelling"}
FINAL = {"Completed","Failed","Output_unavailable","Input_changed","Cancelled","Stopped_low_space"}
MAX_JOB_JSON = 2*1024**2
_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}\Z")
_ENV = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}\Z")


def enabled():
    return os.environ.get("GENOMELOOM_ENABLE_ANALYSIS")=="1" and os.name=="posix"


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def _file(value,description):
    if not isinstance(value,str) or not value.strip():
        raise ValueError(f"Provide the local {description} path.")
    p=Path(value).expanduser().resolve(strict=True)
    if not p.is_file() or p.stat().st_size<=0:
        raise ValueError(f"{description} must be a nonempty regular file.")
    return p


def _stamp(p):
    p=Path(p)
    stat=p.stat()
    if not p.is_file():
        raise ValueError(f"Not a regular input file: {p.name}")
    return dict(path=str(p.resolve(strict=True)),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
                device=stat.st_dev,inode=stat.st_ino)


def _same_inputs(inputs):
    try:
        return all(_stamp(v["path"])==v for v in inputs.values())
    except (OSError,ValueError):
        return False


def _small_sha(p,limit=20*1024**2):
    with Path(p).open("rb") as f:
        raw=f.read(limit+1)
    if len(raw)>limit:
        raise ValueError(f"{Path(p).name}: exceeds small-file checksum limit.")
    return hashlib.sha256(raw).hexdigest()


def _bam_and_reference(bam,index,fasta,fai):
    import pysam
    with pysam.AlignmentFile(str(bam),"rb",index_filename=str(index),require_index=True) as aln:
        if not aln.is_bam or not aln.check_index():
            raise ValueError("The BAM must be indexed.")
        if aln.header.to_dict().get("HD",{}).get("SO")!="coordinate":
            raise ValueError("Use a coordinate-sorted BAM (header HD SO:coordinate).")
        refs=dict(zip(aln.references,aln.lengths))
        if not refs:
            raise ValueError("BAM header contains no reference sequences.")
        # Query index decoding without reading the whole alignment.
        first=next(iter(refs))
        next(aln.fetch(first,0,min(refs[first],1)),None)
        header_sha=hashlib.sha256(str(aln.header).encode()).hexdigest()
    with pysam.FastaFile(str(fasta),filepath_index=str(fai)) as fa:
        genome=dict(zip(fa.references,fa.lengths))
    mismatches=[name for name,n in refs.items() if genome.get(name)!=n]
    if mismatches:
        raise ValueError("BAM/FASTA reference names or lengths differ: "+", ".join(mismatches[:8]))
    return dict(n_bam_contigs=len(refs),n_fasta_contigs=len(genome),bam_header_sha256=header_sha,
                fasta_index_sha256=_small_sha(fai))


def _ancestor(p):
    p=Path(p)
    while not p.exists():
        p=p.parent
    if not p.is_dir():
        raise ValueError("Output folder must be a directory.")
    return p


def storage(path):
    """Report Linux filesystem free bytes and WSL C: free bytes when detectable."""
    p=_ancestor(path)
    disks={str(p):shutil.disk_usage(p).free}
    # WSL's virtual disk maximum does not reflect its host VHDX free space.
    try:
        wsl=("microsoft" in Path("/proc/version").read_text().lower() or bool(os.environ.get("WSL_DISTRO_NAME")))
    except OSError:
        wsl=False
    if wsl and Path("/mnt/c").is_dir():
        disks["/mnt/c"]=shutil.disk_usage("/mnt/c").free
    return dict(free_by_location=disks,minimum_free_bytes=min(disks.values()),
                start_reserve_bytes=START_FREE,stop_reserve_bytes=STOP_FREE)


def _conda():
    candidate=os.environ.get("CONDA_EXE") or shutil.which("conda")
    if not candidate:
        raise ValueError("Conda is not available on the server PATH. Launch from a Conda-enabled terminal.")
    p=Path(candidate).resolve(strict=True)
    if not p.is_file() or not os.access(p,os.X_OK):
        raise ValueError("Conda executable is unavailable.")
    return str(p)


def _prefix(conda,environment):
    if not _ENV.fullmatch(environment):
        raise ValueError("Use an existing Conda environment name (letters, numbers, '.', '_' or '-').")
    return [conda,"run","--no-capture-output","-n",environment]


def _probe(argv):
    try:
        result=subprocess.run(argv,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                              encoding="utf-8",errors="replace",timeout=60,check=False)
    except subprocess.TimeoutExpired as exc:
        raise ValueError("Engine check timed out; test the Conda environment in a terminal.") from exc
    if result.returncode:
        raise ValueError(f"Engine check failed (exit {result.returncode}): {result.stdout[-1500:]}")
    return result.stdout.strip()


def check_engine(environment):
    conda=_conda()
    prefix=_prefix(conda,environment)
    version=_probe(prefix+["python","-c","from importlib.metadata import version; print(version('decoil'))"])
    if version.splitlines()[-1:]!=[ENGINE_VERSION]:
        raise ValueError(f"This adapter requires Decoil {ENGINE_VERSION}; installed metadata: {version[-200:]}")
    help_text=_probe(prefix+["decoil-pipeline","sv-reconstruct","--help"])
    required=["--bam","--outputdir","--name","--reference-genome","--threads","--annotation-gtf","--skip"]
    if not all(re.search(r"(?<![\w-])"+re.escape(opt)+r"(?![\w-])",help_text) for opt in required):
        raise ValueError("Installed CLI does not expose the expected reconstruction arguments, including --skip.")
    return dict(conda=conda,environment=environment,version=ENGINE_VERSION,
                cli_help_sha256=hashlib.sha256(help_text.encode()).hexdigest())


def preflight(*,sample,assembly,bam_path,reference_path,output_root,environment="envdecoil",
              threads=4,annotation_path="",confirmed=False):
    """Read-only preflight; no output, environment creation, installation or BAM copies."""
    if confirmed is not True:
        raise ValueError("Confirm that the BAM is ONT whole-genome sequencing and matches the reference/sample declaration.")
    if not isinstance(sample,str) or not _ID.fullmatch(sample):
        raise ValueError("Use a sample ID of 1–80 letters, numbers, '.', '_' or '-'.")
    if assembly not in ("GRCh37","GRCh38"):
        raise ValueError("Declare GRCh37 or GRCh38.")
    if isinstance(threads,bool) or not isinstance(threads,int) or not 1<=threads<=32:
        raise ValueError("Choose 1–32 threads.")
    if not isinstance(environment,str) or not _ENV.fullmatch(environment):
        raise ValueError("Enter a valid Conda environment name.")
    bam=_file(bam_path,"BAM")
    if bam.suffix.lower()!=".bam":
        raise ValueError("This first workflow supports aligned BAM, not FASTQ or CRAM.")
    # Prefer the conventional BAM.bai; alternative stem.bai is accepted only
    # when unique or the standard file exists. Stage a canonical index symlink.
    candidates=[Path(str(bam)+".bai"),bam.with_suffix(".bai")]
    index=next((x for x in candidates if x.is_file()),None)
    if index is None:
        raise ValueError("Adjacent BAM index (.bam.bai or .bai) is missing.")
    index=_file(str(index),"BAI")
    fasta=_file(reference_path,"reference FASTA")
    if fasta.suffix.lower() not in (".fa",".fasta",".fna"):
        raise ValueError("Select an uncompressed reference FASTA (.fa/.fasta/.fna).")
    fai=_file(str(fasta)+".fai","reference FASTA .fai")
    files=dict(bam=bam,bai=index,reference=fasta,fai=fai)
    if annotation_path.strip():
        annotation=_file(annotation_path,"gene GTF")
        if annotation.suffix.lower()!=".gtf":
            raise ValueError("Optional annotation must be an uncompressed .gtf file.")
        files["gtf"]=annotation
    inputs={k:_stamp(v) for k,v in files.items()}
    mapping=_bam_and_reference(bam,index,fasta,fai)
    if not _same_inputs(inputs):
        raise ValueError("Input file changed during preflight.")
    if not isinstance(output_root,str) or not output_root.strip():
        raise ValueError("Select a local run output folder.")
    root=Path(output_root).expanduser().resolve()
    disk=storage(root)
    if disk["minimum_free_bytes"]<START_FREE:
        raise ValueError(f"Insufficient detected free space: {disk['minimum_free_bytes']/GIB:.1f} GiB; require at least 15 GiB before starting.")
    engine=check_engine(environment)
    return dict(schema_version=1,engine=engine,sample=sample,assembly=assembly,
                platform="Oxford Nanopore",threads=threads,skip_fasta=True,
                output_root=str(root),inputs=inputs,reference_check=mapping,storage=disk,
                confirmed=True,scope=SCOPE,checked_at=utcnow(),
                input_identity="File size, mtime_ns, device/inode and BAM header/FASTA index checksums; not whole-file BAM/FASTA hashes.")


def _write_json(path,value):
    p=Path(path)
    fd,tmp=tempfile.mkstemp(prefix=".genomeloom-",dir=p.parent)
    try:
        with os.fdopen(fd,"w",encoding="utf-8") as f:
            json.dump(value,f,ensure_ascii=False,allow_nan=False,indent=2)
            f.write("\n")
        os.replace(tmp,p)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _read_json(path):
    with Path(path).open("rb") as f:
        raw=f.read(MAX_JOB_JSON+1)
    if len(raw)>MAX_JOB_JSON:
        raise ValueError("Run metadata exceeds the size limit.")
    value=json.loads(raw)
    if not isinstance(value,dict):
        raise ValueError("Invalid run metadata.")
    return value


def _job_status(root,status,**kw):
    obj=dict(status=status,updated_at=utcnow(),**kw)
    _write_json(root/"status.json",obj)
    return obj


def _stage_inputs(root,inputs):
    # A private directory, not direct arbitrary input/filename interpolation.
    folder=root/"inputs"
    names={"bam":"input.bam","bai":"input.bam.bai","reference":"reference.fa",
           "fai":"reference.fa.fai","gtf":"annotation.gtf"}
    folder.mkdir()
    for key,record in inputs.items():
        (folder/names[key]).symlink_to(record["path"])


def command(root,prepared):
    root=Path(root)
    p=prepared
    if p["engine"]["version"]!=ENGINE_VERSION or not _ID.fullmatch(p["sample"]):
        raise ValueError("Invalid recorded engine version or sample ID.")
    threads=p["threads"]
    if isinstance(threads,bool) or not isinstance(threads,int) or not 1<=threads<=32:
        raise ValueError("Invalid thread count.")
    argv=_prefix(p["engine"]["conda"],p["engine"]["environment"])+[
        "decoil-pipeline","sv-reconstruct","--bam",str(root/"inputs/input.bam"),
        "--reference-genome",str(root/"inputs/reference.fa"),
        "--outputdir",str(root/"results"),"--name",p["sample"],
        "--threads",str(threads),"--skip"]
    if "gtf" in p["inputs"]:
        argv+=["--annotation-gtf",str(root/"inputs/annotation.gtf")]
    return argv


def prepare_job(prepared):
    """Allocate a private new run directory, snapshot metadata and stage links."""
    if not _same_inputs(prepared["inputs"]):
        raise ValueError("An input changed; repeat preflight before running.")
    root=Path(prepared["output_root"])
    if storage(root)["minimum_free_bytes"]<START_FREE:
        raise ValueError("Insufficient free space at launch; repeat preflight.")
    root.mkdir(parents=True,exist_ok=True)
    job=Path(tempfile.mkdtemp(prefix=prepared["sample"]+"_",dir=root))
    try:
        _stage_inputs(job,prepared["inputs"])
        (job/"results").mkdir()
        (job/"tmp").mkdir()
        _write_json(job/"job.json",dict(kind="GenomeLoom Decoil run",schema_version=1,
            prepared=prepared,argv=command(job,prepared),created_at=utcnow()))
        _job_status(job,"Queued",message="Local run prepared; awaiting worker.")
    except Exception as exc:
        _job_status(job,"Failed",message=f"Could not prepare job: {exc}")
        raise
    return job


def start_job(prepared):
    if not enabled():
        raise ValueError("Local analysis is disabled. Start GenomeLoom with GENOMELOOM_ENABLE_ANALYSIS=1 on your own machine.")
    job=prepare_job(prepared)
    # Package checkout works even when GenomeLoom was started from source.
    try:
        with (job/"worker.log").open("xb") as log:
            subprocess.Popen([sys.executable,"-m","genomeloom.analysis_worker",str(job)],
                cwd=str(Path(__file__).resolve().parents[1]),stdin=subprocess.DEVNULL,
                stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
    except OSError as exc:
        _job_status(job,"Failed",message=f"Worker could not start: {exc}")
    return job


def read_job(path):
    root=Path(path).expanduser().resolve(strict=True)
    job=_read_json(root/"job.json")
    status=_read_json(root/"status.json")
    if job.get("kind")!="GenomeLoom Decoil run" or job.get("schema_version")!=1:
        raise ValueError("Select a GenomeLoom Decoil run folder.")
    if status.get("status") not in ACTIVE|FINAL:
        raise ValueError("Unknown job status.")
    return root,job,status


def request_cancel(path):
    if not enabled():
        raise ValueError("Local analysis is disabled.")
    root,_,status=read_job(path)
    if status["status"] in ACTIVE:
        # Worker sees a marker and signals only the child it owns. Never kill a
        # PID loaded from a manifest, which could have been reused.
        (root/"cancel.request").touch(exist_ok=True)
        return True
    return False


def tail_log(root,limit=12000):
    p=Path(root)/"engine.log"
    if not p.is_file():
        return ""
    with p.open("rb") as f:
        f.seek(max(0,p.stat().st_size-limit))
        return f.read(limit).decode("utf-8","replace")


def _outputs(root):
    """Require one filtered native file within the new engine results directory."""
    results=Path(root)/"results"
    if not results.is_dir() or results.is_symlink():
        raise ValueError("Native results directory is missing or is a symbolic link.")
    found=[]
    visited=0
    def walk_error(exc):
        raise exc
    for folder,dirs,files in os.walk(results,followlinks=False,onerror=walk_error):
        dirs[:]=[d for d in dirs if not d.startswith(".") and not (Path(folder)/d).is_symlink()]
        visited+=len(dirs)+len(files)+1
        if visited>20000:
            raise ValueError("Output discovery exceeded the inventory limit.")
        if FILTERED in files:
            candidate=Path(folder)/FILTERED
            if candidate.is_file() and not candidate.is_symlink():
                found.append(candidate)
    if len(found)!=1:
        raise ValueError(f"Expected exactly one native filtered reconstruction file; found {len(found)}.")
    bed=found[0]
    summary=bed.parent/"summary.txt"
    if summary.is_symlink():
        raise ValueError("Native summary must be an original regular output file.")
    return bed,summary if summary.is_file() else None


def _inventory(root,prepared,paths=None):
    if paths is None:
        bed,summary=_outputs(root)
    else:
        if (Path(root)/"results").is_symlink():
            raise ValueError("Native results directory must not be a symbolic link.")
        def restricted(rel):
            p=Path(root)/rel
            if p.is_symlink() or not p.resolve(strict=True).is_relative_to((Path(root)/"results").resolve()):
                raise ValueError("Recorded output is not inside the run results directory.")
            return p
        bed=restricted(paths["filtered"]["path"])
        summary=restricted(paths["summary"]["path"]) if paths.get("summary") else None
    inv=load_native_files(bed,caller="Decoil",summary_path=summary,
                          sample=prepared["sample"],assembly=prepared["assembly"],
                          origin=None,origin_status="Unresolved")
    source=source_details(inv)
    records={"filtered":dict(path=str(bed.relative_to(root)),sha256=source["raw_file_sha256"],bytes=source["bytes"])}
    if summary:
        ss=source["summary_source"]
        records["summary"]=dict(path=str(summary.relative_to(root)),sha256=ss["raw_file_sha256"],bytes=ss["bytes"])
    if paths is not None and records!=paths:
        raise ValueError("Recorded reconstruction output checksum or byte count changed.")
    return inv,records


def load_completed(path):
    root,job,state=read_job(path)
    if state["status"]!="Completed":
        raise ValueError("No completed, verified native result is available.")
    inv,records=_inventory(root,job["prepared"],state["outputs"])
    if inv["n_paths"]!=state["n_candidates"] or inv["n_fragment_occurrences"]!=state["n_occurrences"]:
        raise ValueError("Result inventory differs from completed status.")
    return inv


def _terminate(child):
    if child.poll() is not None:
        return child.returncode
    try:
        os.killpg(child.pid,signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        return child.wait(timeout=15)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(child.pid,signal.SIGKILL)
        except ProcessLookupError:
            pass
        return child.wait()


def run_job(path):
    """Worker logic; separate process; output never automatically overwritten."""
    root,job,state=read_job(path)
    if state["status"]!="Queued":
        raise ValueError("Only a new queued job may run.")
    # A claim file prevents duplicate launches even if two workers see Queued.
    with (root/"worker.claim").open("xb") as claim:
        claim.write(str(os.getpid()).encode())
    p=job["prepared"]
    child=None
    started=utcnow()
    try:
        if not _same_inputs(p["inputs"]):
            return _job_status(root,"Input_changed",message="Input files changed after preflight.")
        if (root/"cancel.request").exists():
            return _job_status(root,"Cancelled",message="Cancelled before launch.")
        if storage(root)["minimum_free_bytes"]<START_FREE:
            return _job_status(root,"Stopped_low_space",message="Insufficient space at worker launch.")
        if check_engine(p["engine"]["environment"])!=p["engine"]:
            return _job_status(root,"Failed",message="Engine changed after preflight.")
        if (root/"cancel.request").exists():
            return _job_status(root,"Cancelled",message="Cancelled before launch.")
        if not _same_inputs(p["inputs"]):
            return _job_status(root,"Input_changed",message="Input files changed after the engine check.")
        if storage(root)["minimum_free_bytes"]<START_FREE:
            return _job_status(root,"Stopped_low_space",message="Insufficient space after the engine check.")
        argv=command(root,p)
        if argv!=job["argv"]:
            return _job_status(root,"Failed",message="Stored and generated command differ.")
        env=os.environ.copy()
        env["TMPDIR"]=str(root/"tmp")
        with (root/"engine.log").open("xb") as log:
            child=subprocess.Popen(argv,cwd=root,env=env,stdin=subprocess.DEVNULL,
                stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
            reason=None
            while child.poll() is None:
                if (root/"cancel.request").exists():
                    reason="Cancelled"
                elif storage(root)["minimum_free_bytes"]<STOP_FREE:
                    reason="Stopped_low_space"
                if reason:
                    _job_status(root,"Cancelling",message=reason,started_at=started)
                    _terminate(child)
                    break
                _job_status(root,"Running",message="Decoil is processing this BAM; see live log.",
                            started_at=started)
                time.sleep(2)
            code=child.wait()
        if reason:
            return _job_status(root,reason,exit_code=code,message="Stopped by the worker; partial outputs are not assessed.")
        if code!=0:
            return _job_status(root,"Failed",exit_code=code,message="Decoil returned a non-zero exit status. Inspect the log.")
        if not _same_inputs(p["inputs"]):
            return _job_status(root,"Input_changed",exit_code=code,message="An original input changed during processing.")
        try:
            inv,outputs=_inventory(root,p)
        except (OSError,ValueError,TypeError,KeyError) as exc:
            return _job_status(root,"Output_unavailable",exit_code=code,
                message=f"Caller exited successfully but native output is not uniquely readable: {exc}")
        return _job_status(root,"Completed",exit_code=code,outputs=outputs,
            n_candidates=inv["n_paths"],n_occurrences=inv["n_fragment_occurrences"],
            message="Decoil filtered native records imported. Zero records, if reported, do not establish ecDNA absence.")
    except Exception as exc:
        if child is not None and child.poll() is None:
            _terminate(child)
        return _job_status(root,"Failed",message=f"Worker error: {exc}")
