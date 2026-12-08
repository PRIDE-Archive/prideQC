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
    run.lock              one runner at a time (a run without result.json under it was killed)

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
    DEFERRED       retried later (with backoff, up to PRIDEQC_MAX_ATTEMPTS): the API file list was not
                   verified yet, QC inputs are still retryable (download failure, no receipt, a loop
                   that stopped early, a file held by the backfill), the job was killed, or the
                   publish failed (then only the publish is retried, not QC)

A file larger than the loop --max-file-gb is never selected by a batch: it is listed as
excluded_too_large (not retried); the accession is then PARTIAL at best.

Commands:
    run                  recover requests of killed runs, process the due requests, then exit
    next-due             print the epoch second when the next waiting request is due (nothing: none)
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
    # 1 batch + 1 retry of download failures now; production_loop gives a file 3 download
    # receipts in total, so a deferred attempt (after an outage) still has one
    "PRIDEQC_BATCHES": "2",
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
PL = _load("prideqc_trigger_loop", "production_loop.py")
# loop results after which every QC input had its chance (others: the loop stopped early)
LOOP_FINISHED = ("DONE", "QUEUE_EXHAUSTED_OR_SMALL_BATCH")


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


def write_json_new(path: Path, data: Any) -> bool:
    """Create path atomically only if it does not exist (hard link of a complete temporary file).
    Returns False when the path exists: a newer request wins over this one."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.new-{os.getpid()}")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        os.link(tmp, path)
        return True
    except FileExistsError:
        return False
    finally:
        tmp.unlink()


def signature(path: Path) -> tuple | None:
    """Identity of one version of a request file (a new request is a new file)."""
    try:
        st = path.stat()
    except OSError:
        return None
    return (st.st_ino, st.st_mtime_ns, st.st_size)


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
        self.deferred: dict[Path, tuple | None] = {}
        self.loop_args = self.effective_loop_args()

    def effective_loop_args(self) -> Any:
        """The production_loop.py arguments of a trigger loop after the config overrides. Refuses
        --dry-run: a loop dry run would still be followed by a real production publish."""
        cmd, _, _ = self.loop_command("PXD000000", "check", "QUEUE_NATIVE_RAW", Path("queue.tsv"))
        try:
            args = PL.parser().parse_args([str(c) for c in cmd[2:]])
        except SystemExit as err:
            raise ValueError(f"PRIDEQC_LOOP_ARGS are not valid production_loop.py arguments: "
                             f"{self.cfg['PRIDEQC_LOOP_ARGS']}") from err
        if args.dry_run:
            raise ValueError("PRIDEQC_LOOP_ARGS must not contain --dry-run (the trigger publishes to production)")
        return args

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

    def next_due(self) -> float | None:
        """Epoch second at which the first waiting request is due (now if one is due already).
        A run without result.json (a killed job, recovered by the next run) is due now."""
        incoming, runs = self.path("incoming"), self.path("runs")
        times = [self.clock().timestamp() for r in (runs.iterdir() if runs.is_dir() else [])
                 if (r / "request.json").is_file() and not (r / "result.json").exists()]
        for p in incoming.glob("PXD*.json") if incoming.is_dir() else []:
            try:
                nb = json.loads(p.read_text(encoding="utf-8")).get("_not_before")
                t = dt.datetime.strptime(str(nb), "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc)  # noqa: UP017
                times.append(t.timestamp())
            except (OSError, ValueError, AttributeError):
                times.append(self.clock().timestamp())   # no or bad time: due now
        return min(times) if times else None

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
        attempts = req.get("_attempts", 0)
        if isinstance(attempts, bool) or not isinstance(attempts, int) or attempts < 0:
            raise ValueError("REQUEST_ATTEMPTS")
        if req.get("_last_reason") is not None and not isinstance(req["_last_reason"], str):
            raise ValueError("REQUEST_LAST_REASON")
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
        """Best receipt per standalone file name (casefold) over every run tag under <root>/results.
        A success needs its mzQC on disk with the SHA-256 of the receipt. ZIP member receipts are
        left out: the trigger lanes are standalone files, and a member with the same name is
        another run. Each row also counts the receipts of the file and whether all were
        download failures (production_loop.py retries those up to MAX_DOWNLOAD_RECEIPTS)."""
        best: dict[str, dict] = {}
        counts: dict[str, list] = {}
        results = self.root / "results"
        for receipt in sorted(results.glob(f"*/{accession}/_run_outputs/ready/units/*/result.json")):
            try:
                d = json.loads(receipt.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if not isinstance(d, dict) or str(d.get("accession", "")).upper() != accession:
                continue
            if d.get("source_kind") == "archive_member":
                continue
            name = Path(str(d.get("source_member") or d.get("source_archive") or "")).name
            if not name:
                continue
            key = name.casefold()
            counts.setdefault(key, []).append(d.get("status") != "success"
                                              and d.get("failure_stage") == "archive_preparation")
            tag = receipt.relative_to(results).parts[0]
            row = {"tag": tag, "status": d.get("status"), "failure_stage": d.get("failure_stage"),
                   "error_type": d.get("error_type")}
            if d.get("status") == "success" and d.get("mzqc_file"):
                mzqc = receipt.parent / "qc" / str(d["mzqc_file"])
                ok = mzqc.is_file() and (not d.get("mzqc_sha256") or sha256(mzqc) == d["mzqc_sha256"])
                row.update(mzqc=str(mzqc), mzqc_verified=ok)
                if not ok:
                    row["status"] = "mzqc_missing_or_changed"
            if key not in best or (row["status"] == "success" and best[key]["status"] != "success"):
                best[key] = row
        for key, row in best.items():
            row.update(receipts=len(counts[key]), download_failures_only=all(counts[key]))
        return best

    @staticmethod
    def retryable(f: dict) -> bool:
        """A QC input without QC that a later attempt can still run."""
        if f["status"] == "no_receipt":   # loop stopped early, task lost, or the backfill held the file
            return True
        return f["status"] != "success" and bool(f.get("download_failures_only")) \
            and int(f.get("receipts", 0)) < PL.MAX_DOWNLOAD_RECEIPTS

    # ------------------------------------------------------------ one request
    def claim(self, request_path: Path) -> tuple[Path, str]:
        """Move the request into a new run folder (unique also for two requests in one second)."""
        accession = request_path.stem
        base = self.clock().strftime("%Y%m%dT%H%M%SZ")
        for n in range(1, 1000):
            stamp = base if n == 1 else f"{base}-{n}"
            run_dir = self.path("runs", f"{accession}-{stamp}")
            try:
                run_dir.mkdir(parents=True)
                break
            except FileExistsError:
                continue
        else:
            raise OSError(f"no free run folder for {accession} at {base}")
        request_path.replace(run_dir / "request.json")   # taken: a new request may now arrive
        (run_dir / "stamp").write_text(stamp + "\n", encoding="utf-8")
        return run_dir, stamp

    def process(self, request_path: Path) -> dict:
        accession = request_path.stem
        run_dir, stamp = self.claim(request_path)
        self.event("START", accession=accession, run_dir=str(run_dir))
        self.set_state(accession, status="RUNNING", run_dir=str(run_dir))
        try:
            req = self.validate(json.loads((run_dir / "request.json").read_text(encoding="utf-8")), accession)
        except ValueError as err:
            return self.finish(accession, run_dir, status="FAILED", reason=f"BAD_REQUEST_{err}")
        attempts = req.get("_attempts", 0) + 1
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

        # A batch never selects a file above --max-file-gb (queue_to_manifest.select): such a
        # file is excluded explicitly instead of waiting for a receipt that cannot come.
        limit = int(self.loop_args.max_file_gb * 1e9)
        too_large = {r["file_name"].casefold() for r in inv["queue"]
                     if str(r.get("file_size_bytes", "")).isdigit() and int(r["file_size_bytes"]) > limit}
        lanes = [lane for lane in LANES if any(r["decision"] == lane and r["file_name"].casefold() not in too_large
                                               for r in inv["queue"])]
        loops = []
        if req.get("_last_reason") == "PUBLISH_FAILED":
            # QC finished in an earlier attempt: only publish again (receipts are checked again below)
            self.event("SKIP_QC", accession=accession, reason="PUBLISH_RETRY")
        else:
            for lane in lanes:
                cmd, loop_id, prefix = self.loop_command(accession, stamp, lane, run_dir / "inventory/queue.tsv")
                rc = self.runner(cmd, run_dir / f"loop-{LANES[lane]}.log")
                loops.append(dict(self.loop_result(loop_id), lane=lane, rc=rc, tag_prefix=prefix))
                self.event("LOOP", accession=accession, lane=lane, rc=rc, loop_result=loops[-1]["loop_result"])

        best = self.receipts(accession)
        files = []
        for r in inv["queue"]:
            key = r["file_name"].casefold()
            b = best.get(key, {"status": "excluded_too_large" if key in too_large else "no_receipt"})
            if key in too_large and b["status"] != "success":
                b = dict(b, status="excluded_too_large", max_file_gb=self.loop_args.max_file_gb)
            files.append(dict(b, file_name=r["file_name"], lane=r["decision"]))
        ok = [f for f in files if f["status"] == "success"]
        pending = [f["file_name"] for f in files if self.retryable(f)]
        stopped = sorted({lp["loop_result"] for lp in loops if lp["loop_result"] not in LOOP_FINISHED})
        result: dict[str, Any] = dict(loops=loops, qc_inputs=len(files), qc_success=len(ok),
                                      excluded_too_large=sorted(f["file_name"] for f in files
                                                                if f["status"] == "excluded_too_large"),
                                      qc_retryable=pending, **info)
        publish_ok = True
        if ok:
            publish_ok = self.publish(accession, run_dir, files, result)
        published = sum(1 for f in files if f.get("published_mzqc"))
        final = "PARTIAL" if published else "FAILED"
        if pending:
            # temporary: outage, controller failure, a file held by another loop, a lost task
            reason = "LOOP_" + "_".join(stopped) if stopped else "QC_RETRYABLE"
            return self.retry_or_fail(accession, run_dir, req, attempts, reason, final_status=final,
                                      files=files, **result)
        if not ok:
            return self.finish(accession, run_dir, status="FAILED", reason="NO_QC_SUCCESS", files=files, **result)
        if not publish_ok:
            return self.retry_or_fail(accession, run_dir, req, attempts, "PUBLISH_FAILED", final_status=final,
                                      files=files, **result)
        status = "COMPLETE" if published == len(files) else "PARTIAL"
        return self.finish(accession, run_dir, status=status, files=files, **result)

    def publish(self, accession: str, run_dir: Path, files: list, result: dict) -> bool:
        """Production folder: <dest>/<PXD>/<file>.mzQC, .obo and project.json, the same layout as
        the full publish. --project-only never rewrites the archive-wide manifest.json and stats.
        True when every QC success is in the production folder (SHA-256 of project.json)."""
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
        return rc == 0 and all(f["published_mzqc"] for f in files if f["status"] == "success")

    def published(self, accession: str) -> dict[str, str]:
        """Standalone file name (casefold) -> production mzQC path, for each run of
        <dest>/<PXD>/project.json whose mzQC and OBO are on disk with the SHA-256 of project.json.
        ZIP member runs are left out (another input that may share the name)."""
        target = Path(self.cfg["PRIDEQC_PUBLIC_QC_DEST"]) / accession
        try:
            doc = json.loads((target / "project.json").read_text(encoding="utf-8"))
            runs = doc["runs"]
        except (OSError, ValueError, KeyError, TypeError):
            return {}
        out = {}
        for r in runs:
            if not isinstance(r, dict) or not r.get("mzqc") or not r.get("sourceFile") or r.get("sourceArchive"):
                continue
            path = target / Path(str(r["mzqc"])).name
            obo = target / Path(str(r.get("obo") or "")).name if r.get("obo") else None
            if path.is_file() and sha256(path) == r.get("mzqcSha256") and obo is not None \
                    and obo.is_file() and sha256(obo) == r.get("oboSha256"):
                out[str(r["sourceFile"]).casefold()] = str(path)
        return out

    def retry_or_fail(self, accession: str, run_dir: Path, req: dict, attempts: int, reason: str,
                      final_status: str = "FAILED", delay_hours: float | None = None, **info: Any) -> dict:
        if attempts >= int(self.cfg["PRIDEQC_MAX_ATTEMPTS"]):
            return self.finish(accession, run_dir, status=final_status, reason=reason, attempts=attempts, **info)
        if delay_hours is None:   # backoff: RETRY_HOURS, then 2x, 4x, ...
            delay_hours = float(self.cfg["PRIDEQC_RETRY_HOURS"]) * 2 ** (attempts - 1)
        not_before = self.clock() + dt.timedelta(hours=delay_hours)
        retry = {k: v for k, v in req.items() if not k.startswith("_")}
        retry.update(_attempts=attempts, _not_before=iso(not_before), _last_reason=reason)
        target = self.path("incoming", f"{accession}.json")
        queued = write_json_new(target, retry)   # never replaces a newer request
        if queued:
            self.deferred[target] = signature(target)
        return self.finish(accession, run_dir, status="DEFERRED", reason=reason, attempts=attempts,
                           retry_after_utc=iso(not_before) if queued else None,
                           superseded_by_new_request=not queued, **info)

    def finish(self, accession: str, run_dir: Path, **result: Any) -> dict:
        result = dict(result, accession=accession, run_dir=str(run_dir), finished_utc=iso(self.clock()))
        write_json(run_dir / "result.json", result)
        summary = {k: v for k, v in result.items() if k not in ("files", "accession")}
        self.set_state(accession, **summary)
        self.event("FINISH", accession=accession, status=result["status"], reason=result.get("reason"))
        return result

    # ------------------------------------------------------------ recovery
    def recover(self) -> list[dict]:
        """Requests of runs that were killed (Slurm time limit, node failure): a run folder with
        request.json and no result.json. Called under run.lock, so no runner owns them. The
        controllers that their loops launched get an exit code, so later loops (also the
        backfill) do not wait for them; the request goes back to incoming (due now, one attempt
        used), unless a newer request is there."""
        out = []
        runs = self.path("runs")
        for run_dir in sorted(runs.iterdir()) if runs.is_dir() else []:
            if not (run_dir / "request.json").is_file() or (run_dir / "result.json").exists():
                continue
            accession = run_dir.name.split("-", 1)[0]
            if not ACCESSION.fullmatch(accession):
                continue
            stamp = (run_dir / "stamp").read_text().strip() if (run_dir / "stamp").is_file() \
                else run_dir.name.split("-", 1)[1]
            closed = []
            for short in LANES.values():
                loop_id = f"prideqc-pub-{accession.lower()}-{stamp.lower()}-{short}"
                for tag in self.loop_result(loop_id)["tags"]:
                    ctrl = self.root / "work/controllers" / tag
                    if (ctrl / "launch-attempt.txt").is_file() and not (ctrl / "controller.exitcode").exists():
                        (ctrl / "controller.interrupted").write_text(
                            f"{iso(self.clock())} trigger run killed: {run_dir}\n", encoding="utf-8")
                        (ctrl / "controller.exitcode").write_text("143\n", encoding="utf-8")
                        closed.append(tag)
            self.event("RECOVER", accession=accession, run_dir=str(run_dir), closed_controllers=closed)
            try:
                req = self.validate(json.loads((run_dir / "request.json").read_text(encoding="utf-8")), accession)
            except ValueError as err:
                out.append(self.finish(accession, run_dir, status="FAILED", reason=f"BAD_REQUEST_{err}"))
                continue
            out.append(self.retry_or_fail(accession, run_dir, req, req.get("_attempts", 0) + 1, "INTERRUPTED",
                                          delay_hours=0, closed_controllers=closed))
        return out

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
            self.recover()
            self.deferred = {}   # requests deferred by this run (recovered ones are due now)
            done: list[dict] = []
            while not max_requests or len(done) < max_requests:
                # a request this run deferred is not taken again; a new request for the same
                # accession (a new file version) is
                due = [p for p in self.due_requests()
                       if p not in self.deferred or signature(p) != self.deferred[p]]
                if not due:
                    break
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
    sub.add_parser("next-due", help="print the epoch second when the next request is due")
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
        if args.command == "next-due":
            due = trigger.next_due()
            if due is not None:
                print(int(due))
            return 0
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
