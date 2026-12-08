#!/usr/bin/env python3
"""Run prideQC for a PRIDE dataset when it is published (on-publication trigger).

The PRIDE publication pipeline (pride-archive-pipelines, TriggerPrideQcTasklet) writes one
request file per dataset. This runner takes the requests, runs the normal production loop for
that one accession (staging results under PRIDEQC_ROOT, like the backfill batches), and then
publishes the project to the production QC folder with publish_public_qc.py --project-only:

    staging     <PRIDEQC_ROOT>/results/<tag>/<PXD>/_run_outputs/ready/units/<unit>/qc/<file>.mzQC
    production  <PRIDEQC_PUBLIC_QC_DEST>/<PXD>/<file>.mzQC, <file>.obo, project.json
                (and the line of the project in <dest>/stats/projects.ndjson; the archive-wide
                manifest.json and stats/archive-stats.json are left to the full publish)

The production folder must be writable where the runner runs (on Codon only the datamover
nodes mount it); `run` refuses to take requests otherwise.

Trigger directory (PRIDEQC_TRIGGER_DIR):
    incoming/<PXD>.json   requests; a newer request for the same PXD replaces an older one
    runs/<PXD>-<stamp>/   request.json, inventory/ (inventory.tsv, queue.tsv), result.json
    state/<PXD>.json      latest status of each accession
    events.jsonl          one line per event
    run.lock              one runner at a time

Request (schema_version 1), written by the publication pipeline or by `submit`:
    {"schema_version": 1, "accession": "PXD...", "trigger": "publication",
     "requested_utc": "...", "publication_date": "YYYY-MM-DD",
     "files": [{"fileName": "...", "fileType": "RAW", "fileSizeBytes": 123}, ...]}
With "files", the file list is the PRIDE database list at publication time. Without it
(a manual request), the list comes from the public PRIDE API and must be verified.

Status of an accession (state/<PXD>.json "status"):
    COMPLETE       every QC input (queue file) has its mzQC in the production folder (SHA-256 checked)
    PARTIAL        some QC inputs have a published mzQC, some have no QC (failures are listed)
    FAILED         no QC input has QC, or a step failed
    NO_QC_INPUTS   the dataset has no file that prideQC reads (e.g. only WIFF or results)
    DEFERRED       retried later: the API file list was not verified yet, or the publish failed

Commands:
    run                  process the due requests, then exit (use from Slurm or scrontab)
    submit PXD [PXD..]   write manual requests (no file list: the API list is used)
    status [PXD]         print the state of one or all accessions

All paths and settings come from a KEY=VALUE config file (--config, or the environment
variable PRIDEQC_TRIGGER_CONFIG). A key missing from the file is read from the environment.
See nextflow/conf/publication_trigger.env.example. No path is built into this script.
Python 3.9 compatible (Codon host python3).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import importlib.util
import json
import os
import re
import shlex
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ACCESSION = re.compile(r"PXD\d{6,}\Z")
SAFE_TAG = re.compile(r"[a-z0-9][a-z0-9-]{0,40}\Z")
SCHEMA_VERSION = 1
LANES = {"QUEUE_NATIVE_RAW": "raw", "QUEUE_MZML_NO_VENDOR": "mzml"}
REQUIRED = ("PRIDEQC_ROOT", "PRIDEQC_SOURCE", "PRIDEQC_SIF", "PRIDEQC_SIF_SHA256", "PRIDEQC_TRIGGER_DIR",
            "PRIDEQC_PUBLIC_QC_DEST")
DEFAULTS = {
    "PRIDEQC_TAG_PREFIX": "prideqc-prod-pub",   # must start with prideqc-prod (publish/index filters)
    "PRIDEQC_BATCHES": "4",                     # 1 batch + up to 3 retries of download failures
    "PRIDEQC_WAIT_ACTIVE_HOURS": "24",
    "PRIDEQC_CONCURRENT_WITH": "",              # comma list of tag prefixes that may run at the same time
    "PRIDEQC_LOOP_ARGS": "",                    # extra production_loop.py arguments (override defaults)
    "PRIDEQC_MAX_ATTEMPTS": "5",
    "PRIDEQC_RETRY_HOURS": "6",
    "PRIDEQC_PYTHON": sys.executable or "python3",
}
Runner = Callable[[list, Path], int]


def _load(name: str, file: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    module = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module


PI = _load("prideqc_trigger_inventory", "pride_inventory.py")


# ---------------------------------------------------------------- config
def read_config(path: Path | None, env: dict[str, str] | None = None) -> dict[str, str]:
    env = dict(os.environ) if env is None else env
    values: dict[str, str] = {}
    if path is not None:
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            key, sep, value = line.partition("=")
            key = key.strip()
            if key.startswith("export "):
                key = key[len("export "):].strip()
            if not sep or not re.fullmatch(r"[A-Z][A-Z0-9_]*", key):
                raise ValueError(f"Bad config line {n} in {path}")
            value = value.strip()
            if len(value) >= 2 and value[0] == value[-1] and value[0] in "'\"":
                value = value[1:-1]
            values[key] = value
    cfg = dict(DEFAULTS)
    for key in set(DEFAULTS) | set(REQUIRED):
        if values.get(key, "") != "":
            cfg[key] = values[key]
        elif env.get(key, "") != "":
            cfg[key] = env[key]
    missing = [k for k in REQUIRED if not cfg.get(k) or cfg[k] == "__SET_ME__"]
    if missing:
        raise ValueError(f"Missing config keys: {', '.join(missing)}")
    if not cfg["PRIDEQC_TAG_PREFIX"].startswith("prideqc-prod-") or not SAFE_TAG.fullmatch(cfg["PRIDEQC_TAG_PREFIX"]):
        raise ValueError("PRIDEQC_TAG_PREFIX must be lower case and start with prideqc-prod- "
                         "(publish_public_qc.py and export_run_index.py only read prideqc-prod* tags)")
    for key in ("PRIDEQC_BATCHES", "PRIDEQC_MAX_ATTEMPTS"):
        if not cfg[key].isdigit() or int(cfg[key]) < 1:
            raise ValueError(f"{key} must be a positive integer")
    if not 1 <= int(cfg["PRIDEQC_BATCHES"]) <= 40:
        raise ValueError("PRIDEQC_BATCHES must be 1..40")
    float(cfg["PRIDEQC_WAIT_ACTIVE_HOURS"])
    float(cfg["PRIDEQC_RETRY_HOURS"])
    return cfg


# ---------------------------------------------------------------- small helpers
def utc_now() -> dt.datetime:
    # Codon host python3 is 3.9: datetime.UTC (3.11+) does not exist there.
    return dt.datetime.now(dt.timezone.utc)  # noqa: UP017


def iso(t: dt.datetime) -> str:
    return t.strftime("%Y-%m-%dT%H:%M:%SZ")


def write_json(path: Path, data: Any) -> None:
    """Write to a temporary name, then rename: a reader never sees a part of the file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.partial-{os.getpid()}")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def subprocess_runner(cmd: list, log: Path) -> int:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as fh:
        fh.write(f"# {iso(utc_now())} {' '.join(shlex.quote(str(c)) for c in cmd)}\n")
        fh.flush()
        return subprocess.run([str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT).returncode


class Trigger:
    def __init__(self, cfg: dict[str, str], *, runner: Runner = subprocess_runner,
                 fetch: Callable[[str], Any] | None = None, clock: Callable[[], dt.datetime] = utc_now):
        self.cfg = cfg
        self.root = Path(cfg["PRIDEQC_ROOT"])
        self.source = Path(cfg["PRIDEQC_SOURCE"])
        self.dir = Path(cfg["PRIDEQC_TRIGGER_DIR"])
        self.runner = runner
        self.fetch = fetch or PI.http_fetch
        self.clock = clock

    # ------------------------------------------------------------ layout
    def path(self, *parts: str) -> Path:
        return self.dir.joinpath(*parts)

    def event(self, event: str, **kw: Any) -> None:
        row = dict(kw, event=event, utc=iso(self.clock()))
        self.dir.mkdir(parents=True, exist_ok=True)
        with self.path("events.jsonl").open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, sort_keys=True) + "\n")
        print(json.dumps(row, sort_keys=True), flush=True)

    def set_state(self, accession: str, **kw: Any) -> dict:
        target = self.path("state", f"{accession}.json")
        state: dict[str, Any] = {}
        if target.is_file():
            try:
                state = json.loads(target.read_text(encoding="utf-8"))
            except ValueError:
                state = {}
        state.update(kw, accession=accession, updated_utc=iso(self.clock()), schema_version=SCHEMA_VERSION)
        write_json(target, state)
        return state

    # ------------------------------------------------------------ requests
    def submit(self, accession: str, trigger: str = "manual", files: list | None = None) -> Path:
        accession = accession.strip().upper()
        if not ACCESSION.fullmatch(accession):
            raise ValueError(f"Invalid accession: {accession}")
        request: dict[str, Any] = {"schema_version": SCHEMA_VERSION, "accession": accession,
                                   "trigger": trigger, "requested_utc": iso(self.clock())}
        if files is not None:
            request["files"] = files
        target = self.path("incoming", f"{accession}.json")
        write_json(target, request)
        self.set_state(accession, status="REQUESTED", trigger=trigger)
        self.event("REQUEST", accession=accession, trigger=trigger, files=len(files) if files else None)
        return target

    def due_requests(self) -> list[Path]:
        incoming = self.path("incoming")
        if not incoming.is_dir():
            return []
        now = self.clock()
        due = []
        for p in sorted(incoming.glob("PXD*.json"), key=lambda p: p.stat().st_mtime):
            if not ACCESSION.fullmatch(p.stem):
                continue
            try:
                req = json.loads(p.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                due.append(p)   # a bad request is taken, so it is reported once and moved away
                continue
            not_before = req.get("_not_before") if isinstance(req, dict) else None
            if not_before and str(not_before) > iso(now):
                continue
            due.append(p)
        return due

    @staticmethod
    def validate(req: Any, accession: str) -> dict:
        if not isinstance(req, dict) or req.get("schema_version") != SCHEMA_VERSION:
            raise ValueError("REQUEST_SCHEMA")
        if str(req.get("accession", "")).upper() != accession:
            raise ValueError("REQUEST_ACCESSION_MISMATCH")
        files = req.get("files")
        if files is not None:
            if not isinstance(files, list):
                raise ValueError("REQUEST_FILES_NOT_A_LIST")
            for f in files:
                if not isinstance(f, dict) or not isinstance(f.get("fileName"), str) or not f["fileName"]:
                    raise ValueError("REQUEST_FILE_ENTRY")
        return req

    # ------------------------------------------------------------ inventory
    def request_fetch(self, accession: str, files: list) -> Callable[[str], Any]:
        """Serve the request file list in the PRIDE API v3 shape, so pride_inventory.build()
        makes exactly the decisions it makes for the backfill (one representation per run,
        reader support, safe names)."""
        records = [{"fileName": f["fileName"],
                    "fileSizeBytes": f.get("fileSizeBytes"),
                    "checksum": str(f.get("checksum") or ""),
                    "fileCategory": {"value": str(f.get("fileType") or "")}} for f in files]
        base = f"{PI.API}/projects/{accession}/files"

        def fetch(url: str) -> Any:
            if url == f"{base}/count":
                return len(records)
            m = re.fullmatch(re.escape(base) + r"\?pageSize=(\d+)&page=(\d+)", url)
            if not m:
                raise ValueError(f"Unexpected inventory URL: {url}")
            size, page = int(m.group(1)), int(m.group(2))
            return records[page * size:(page + 1) * size]
        return fetch

    def inventory(self, accession: str, req: dict, outdir: Path) -> dict:
        files = req.get("files")
        fetch = self.request_fetch(accession, files) if files is not None else self.fetch
        PI.build([accession], fetch, outdir)
        with (outdir / "projects.tsv").open(encoding="utf-8", newline="") as fh:
            project = next(csv.DictReader(fh, delimiter="\t"))
        with (outdir / "inventory.tsv").open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        queue = [r for r in rows if r["decision"] in LANES]
        # spectrum files that prideQC does not read (no reader, unsafe name, unknown size, ...)
        not_read = [r for r in rows if r["decision"] == "SKIP" and r["reason"] not in
                    ("SKIP_NOT_A_SPECTRUM_FILE", "SKIP_MZML_VENDOR_RAW_PREFERRED")]
        return {"file_list_source": "request" if files is not None else "pride_api",
                "verified": project.get("verified") == "True", "inventory_files": len(rows),
                "queue": queue, "spectrum_files_not_read": len(not_read),
                "not_read_reasons": sorted({r["reason"] for r in not_read})}

    # ------------------------------------------------------------ loop
    def loop_command(self, accession: str, stamp: str, lane: str, queue: Path) -> tuple[list, str, str]:
        c = self.cfg
        short = LANES[lane]
        loop_id = f"prideqc-pub-{accession.lower()}-{stamp.lower()}-{short}"
        prefix = f"{c['PRIDEQC_TAG_PREFIX']}-{accession.lower()}-{stamp.lower()}-{short}"
        cmd = [c["PRIDEQC_PYTHON"], str(self.source / "nextflow/bin/production_loop.py"),
               "--root", str(self.root), "--loop-id", loop_id, "--source", str(self.source),
               "--sif", c["PRIDEQC_SIF"], "--sif-sha256", c["PRIDEQC_SIF_SHA256"], "--queue", str(queue),
               "--batches", c["PRIDEQC_BATCHES"], "--first-batch", "1", "--tag-prefix", prefix,
               "--only-accession", accession, "--lane", lane,
               # one accession: take every file in one batch, never stop for a small batch,
               # and record failures instead of stopping (later batches retry download failures)
               "--min-files", "1", "--per-accession", "1000000", "--max-accessions", "1",
               "--min-success", "0", "--max-download-failure", "1",
               "--wait-active-hours", c["PRIDEQC_WAIT_ACTIVE_HOURS"]]
        for p in filter(None, (s.strip() for s in c["PRIDEQC_CONCURRENT_WITH"].split(","))):
            cmd += ["--concurrent-with", p]
        cmd += shlex.split(c["PRIDEQC_LOOP_ARGS"])   # last value wins: the config can override
        return cmd, loop_id, prefix

    def loop_result(self, loop_id: str) -> dict:
        log = self.root / "work/loops" / loop_id / "loop.jsonl"
        result, tags = "NO_LOOP_LOG", []
        if log.is_file():
            result = "NO_END_EVENT"   # loop killed before DONE/STOP
            for line in log.read_text(encoding="utf-8").splitlines():
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if r.get("event") == "CUT" and r.get("tag"):
                    tags.append(r["tag"])
                elif r.get("event") == "DONE":
                    result = "DONE"
                elif r.get("event") == "STOP":
                    result = str(r.get("reason", "STOP")).split()[0]
                elif r.get("event") == "DRY_RUN_STOP":
                    result = "DRY_RUN"
        return {"loop_id": loop_id, "loop_result": result, "tags": tags}

    # ------------------------------------------------------------ results
    def receipts(self, accession: str) -> dict[str, dict]:
        """Best receipt per file name (casefold) over every run tag under <root>/results.
        A success needs its mzQC on disk with the SHA-256 of the receipt."""
        best: dict[str, dict] = {}
        results = self.root / "results"
        for receipt in sorted(results.glob(f"*/{accession}/_run_outputs/ready/units/*/result.json")):
            try:
                d = json.loads(receipt.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if not isinstance(d, dict) or str(d.get("accession", "")).upper() != accession:
                continue
            name = Path(str(d.get("source_member") or d.get("source_archive") or "")).name
            if not name:
                continue
            tag = receipt.relative_to(results).parts[0]
            row = {"tag": tag, "status": d.get("status"), "failure_stage": d.get("failure_stage"),
                   "error_type": d.get("error_type")}
            if d.get("status") == "success" and d.get("mzqc_file"):
                mzqc = receipt.parent / "qc" / str(d["mzqc_file"])
                ok = mzqc.is_file() and (not d.get("mzqc_sha256") or sha256(mzqc) == d["mzqc_sha256"])
                row.update(mzqc=str(mzqc), mzqc_verified=ok)
                if not ok:
                    row["status"] = "mzqc_missing_or_changed"
            key = name.casefold()
            if key not in best or (row["status"] == "success" and best[key]["status"] != "success"):
                best[key] = row
        return best

    # ------------------------------------------------------------ one request
    def process(self, request_path: Path) -> dict:
        accession = request_path.stem
        stamp = self.clock().strftime("%Y%m%dT%H%M%SZ")
        run_dir = self.path("runs", f"{accession}-{stamp}")
        run_dir.mkdir(parents=True)
        request_path.replace(run_dir / "request.json")   # taken: a new request may now arrive
        self.event("START", accession=accession, run_dir=str(run_dir))
        self.set_state(accession, status="RUNNING", run_dir=str(run_dir))
        try:
            req = self.validate(json.loads((run_dir / "request.json").read_text(encoding="utf-8")), accession)
        except ValueError as err:
            return self.finish(accession, run_dir, status="FAILED", reason=f"BAD_REQUEST_{err}")
        attempts = int(req.get("_attempts", 0)) + 1
        try:
            inv = self.inventory(accession, req, run_dir / "inventory")
        except (OSError, ValueError, KeyError, StopIteration) as err:
            return self.retry_or_fail(accession, run_dir, req, attempts, f"INVENTORY_{type(err).__name__}")
        info = {k: v for k, v in inv.items() if k != "queue"}
        info["queue_files"] = len(inv["queue"])
        if not inv["verified"]:
            return self.retry_or_fail(accession, run_dir, req, attempts, "FILE_LIST_NOT_VERIFIED", **info)
        if not inv["queue"]:
            return self.finish(accession, run_dir, status="NO_QC_INPUTS", **info)

        loops = []
        for lane in LANES:
            if not any(r["decision"] == lane for r in inv["queue"]):
                continue
            cmd, loop_id, prefix = self.loop_command(accession, stamp, lane, run_dir / "inventory/queue.tsv")
            rc = self.runner(cmd, run_dir / f"loop-{LANES[lane]}.log")
            loops.append(dict(self.loop_result(loop_id), lane=lane, rc=rc, tag_prefix=prefix))
            self.event("LOOP", accession=accession, lane=lane, rc=rc, loop_result=loops[-1]["loop_result"])

        best = self.receipts(accession)
        files = []
        for r in inv["queue"]:
            b = best.get(r["file_name"].casefold(), {"status": "no_receipt"})
            files.append(dict(b, file_name=r["file_name"], lane=r["decision"]))
        ok = [f for f in files if f["status"] == "success"]
        result: dict[str, Any] = dict(loops=loops, qc_inputs=len(files), qc_success=len(ok), **info)
        if not ok:
            return self.finish(accession, run_dir, status="FAILED", reason="NO_QC_SUCCESS", files=files, **result)

        # Production folder: <dest>/<PXD>/<file>.mzQC, .obo and project.json, the same layout as the
        # full publish. --project-only never rewrites the archive-wide manifest.json and stats.
        dest = self.cfg["PRIDEQC_PUBLIC_QC_DEST"]
        cmd = [self.cfg["PRIDEQC_PYTHON"], str(HERE / "publish_public_qc.py"),
               "--results-root", str(self.root / "results"), "--dest", dest,
               "--accession", accession, "--project-only", "--workers", "4"]
        rc = self.runner(cmd, run_dir / "publish.log")
        published = self.published(accession)
        for f in files:
            f["published_mzqc"] = published.get(f["file_name"].casefold())
        done = [f for f in files if f["published_mzqc"]]
        result.update(publish={"dest": dest, "rc": rc}, published=len(done),
                      mzqc=[f["published_mzqc"] for f in done])
        if rc != 0 or len(done) < len(ok):
            # QC is done (receipts); the retry only publishes again (the loop finds nothing to run)
            return self.retry_or_fail(accession, run_dir, req, attempts, "PUBLISH_FAILED", files=files, **result)
        status = "COMPLETE" if len(done) == len(files) else "PARTIAL"
        return self.finish(accession, run_dir, status=status, files=files, **result)

    def published(self, accession: str) -> dict[str, str]:
        """File name (casefold) -> production mzQC path, for each run of <dest>/<PXD>/project.json
        whose mzQC is on disk with the SHA-256 of project.json."""
        target = Path(self.cfg["PRIDEQC_PUBLIC_QC_DEST"]) / accession
        try:
            doc = json.loads((target / "project.json").read_text(encoding="utf-8"))
            runs = doc["runs"]
        except (OSError, ValueError, KeyError, TypeError):
            return {}
        out = {}
        for r in runs:
            if not isinstance(r, dict) or not r.get("mzqc") or not r.get("sourceFile"):
                continue
            path = target / Path(str(r["mzqc"])).name
            if path.is_file() and sha256(path) == r.get("mzqcSha256"):
                out[str(r["sourceFile"]).casefold()] = str(path)
        return out

    def retry_or_fail(self, accession: str, run_dir: Path, req: dict, attempts: int, reason: str,
                      **info: Any) -> dict:
        if attempts >= int(self.cfg["PRIDEQC_MAX_ATTEMPTS"]):
            return self.finish(accession, run_dir, status="FAILED", reason=reason, attempts=attempts, **info)
        target = self.path("incoming", f"{accession}.json")
        not_before = self.clock() + dt.timedelta(hours=float(self.cfg["PRIDEQC_RETRY_HOURS"]))
        if not target.exists():   # a newer request replaces this retry
            write_json(target, dict(req, _attempts=attempts, _not_before=iso(not_before), _last_reason=reason))
        return self.finish(accession, run_dir, status="DEFERRED", reason=reason, attempts=attempts,
                           retry_after_utc=iso(not_before), **info)

    def finish(self, accession: str, run_dir: Path, **result: Any) -> dict:
        result = dict(result, accession=accession, run_dir=str(run_dir), finished_utc=iso(self.clock()))
        write_json(run_dir / "result.json", result)
        summary = {k: v for k, v in result.items() if k not in ("files", "accession")}
        self.set_state(accession, **summary)
        self.event("FINISH", accession=accession, status=result["status"], reason=result.get("reason"))
        return result

    # ------------------------------------------------------------ run
    def run(self, max_requests: int = 0) -> list[dict]:
        dest = Path(self.cfg["PRIDEQC_PUBLIC_QC_DEST"])
        if not dest.is_dir() or not os.access(dest, os.W_OK | os.X_OK):
            # e.g. the job runs on a node without the production mount: take no request
            raise ValueError(f"PRIDEQC_PUBLIC_QC_DEST is not a writable folder on this host: {dest}")
        self.dir.mkdir(parents=True, exist_ok=True)
        with self.path("run.lock").open("w") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                self.event("BUSY", reason="another runner holds run.lock; it takes the new requests")
                return []
            done: list[dict] = []
            seen: set[Path] = set()
            while not max_requests or len(done) < max_requests:
                due = [p for p in self.due_requests() if p not in seen]
                if not due:
                    break
                seen.add(due[0])   # a deferred request is not taken again in the same run
                done.append(self.process(due[0]))
            return done


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, default=os.environ.get("PRIDEQC_TRIGGER_CONFIG") or None,
                    help="KEY=VALUE config file (default: $PRIDEQC_TRIGGER_CONFIG)")
    sub = ap.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run", help="process due requests")
    r.add_argument("--max-requests", type=int, default=0)
    r.add_argument("ignored", nargs="*", help="ignored (a submit command may pass the accession)")
    s = sub.add_parser("submit", help="write manual requests (file list from the PRIDE API)")
    s.add_argument("accession", nargs="+")
    t = sub.add_parser("status", help="print state")
    t.add_argument("accession", nargs="?")
    args = ap.parse_args(argv)
    try:
        trigger = Trigger(read_config(args.config))
        if args.command == "run":
            results = trigger.run(args.max_requests)
            print(json.dumps({"processed": len(results),
                              "status": {r["accession"]: r["status"] for r in results}}, sort_keys=True))
            return 0 if all(r["status"] != "FAILED" for r in results) else 3
        if args.command == "submit":
            for a in args.accession:
                print(trigger.submit(a))
            return 0
        states = sorted(trigger.path("state").glob(f"{args.accession.upper() if args.accession else 'PXD*'}.json"))
        for p in states:
            print(p.read_text(encoding="utf-8").strip())
        return 0 if states or not args.accession else 1
    except (OSError, ValueError) as err:
        print(json.dumps({"trigger": "BLOCKED", "reason": f"{type(err).__name__}: {err}"}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
