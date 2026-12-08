"""On-publication trigger: config, requests, inventory from the request file list, loop call,
result check under <root>/results, retries and locking."""
from __future__ import annotations

import datetime as dt
import fcntl
import hashlib
import importlib.util
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BIN = REPO / "nextflow/bin"


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, BIN / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


T = load("prideqc_nf_publication_trigger", "publication_trigger.py")
ACC = "PXD099001"
T0 = dt.datetime(2026, 12, 8, 10, 0, 0, tzinfo=dt.timezone.utc)  # noqa: UP017


class Clock:
    def __init__(self, t=T0):
        self.t = t

    def __call__(self):
        return self.t


def write_receipt(root, tag, name, status, unit="u0", **extra):
    """A receipt like a real batch: success with mzQC + OBO (SHA-256 in the receipt), or a failure
    (status "download_failed": a failed download, failure_stage archive_preparation)."""
    unit_dir = root / "results" / tag / ACC / "_run_outputs/ready/units" / unit
    (unit_dir / "qc").mkdir(parents=True)
    d = {"accession": ACC, "source_member": name, "status": status, "task_id": 1, "unit_id": unit, **extra}
    if status == "success":
        body = json.dumps({"mzQC": {"version": "1.0.0", "creationDate": "2026-12-08T10:00:00", "runQualities": [
            {"qualityMetrics": [{"accession": "MS:4000059", "name": "number of MS1 spectra", "value": 10}]}]}}).encode()
        obo = b"format-version: 1.2\n"
        (unit_dir / "qc" / f"{name}.mzQC").write_bytes(body)
        (unit_dir / "qc" / f"{name}.obo").write_bytes(obo)
        d.update(mzqc_file=f"{name}.mzQC", mzqc_sha256=hashlib.sha256(body).hexdigest(),
                 obo_file=f"{name}.obo", obo_sha256=hashlib.sha256(obo).hexdigest())
    elif status == "download_failed":
        d.update(status="failed", failure_stage="archive_preparation", error_type="HTTPError")
    else:
        d.update(failure_stage="analysis", error_type="ReaderError")
    (unit_dir / "result.json").write_text(json.dumps(d))


class FakeLoop:
    """Stands in for production_loop.py (writes loop.jsonl and receipts like a real batch).
    The publish command runs the real publish_public_qc.py unless publish_rc is set."""

    def __init__(self, root, outcome, publish_rc=None, stop="QUEUE_EXHAUSTED_OR_SMALL_BATCH"):
        self.root, self.outcome, self.publish_rc, self.calls, self.stop = root, outcome, publish_rc, [], stop

    def __call__(self, cmd, log):
        self.calls.append(cmd)
        if cmd[1].endswith("publish_public_qc.py"):
            if self.publish_rc is not None:
                return self.publish_rc
            return subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
        a = {cmd[i]: cmd[i + 1] for i in range(2, len(cmd) - 1)}
        loop_id, prefix, lane = a["--loop-id"], a["--tag-prefix"], a["--lane"]
        tag = f"{prefix}-b001-0515086-20261208-v1"
        loop = self.root / "work/loops" / loop_id
        loop.mkdir(parents=True)
        with (loop / "loop.jsonl").open("w") as fh:
            fh.write(json.dumps({"event": "CUT", "batch": 1, "tag": tag}) + "\n")
            fh.write(json.dumps({"event": "RESULT", "batch": 1, "verdict": "PASS"}) + "\n")
            fh.write(json.dumps({"event": "STOP", "reason": self.stop, "batch": 2}) + "\n")
        for i, (name, status) in enumerate(self.outcome.get(lane, [])):
            write_receipt(self.root, tag, name, status, unit=f"u{i}")
        return 0 if self.stop == "DONE" else 3


def files(*names, size=2_000_000_000):
    return [{"fileName": n, "fileType": "RAW" if not n.endswith(".txt") else "OTHER",
             "fileSizeBytes": size} for n in names]


class TriggerTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.root = self.base / "root"
        (self.root / "results").mkdir(parents=True)
        self.dest = self.base / "pride_qc"          # the production folder
        self.dest.mkdir()
        (self.dest / "manifest.json").write_text('{"projects": 10555}\n')
        self.cfg_path = self.base / "trigger.env"
        self.cfg_path.write_text(
            "# test config\n"
            f"PRIDEQC_ROOT={self.root}\n"
            f"PRIDEQC_SOURCE={self.base / 'src'}\n"
            f"export PRIDEQC_SIF='{self.base / 'x.sif'}'\n"
            "PRIDEQC_SIF_SHA256=abc\n"
            f"PRIDEQC_TRIGGER_DIR={self.base / 'trigger'}\n"
            f"PRIDEQC_PUBLIC_QC_DEST={self.dest}\n"
            "PRIDEQC_CONCURRENT_WITH=prideqc-prod-retry-raw, prideqc-prod-chain\n"
            'PRIDEQC_LOOP_ARGS="--max-file-gb 14 --min-success 0.5"\n')
        self.cfg = T.read_config(self.cfg_path, env={})
        self.clock = Clock()

    def trigger(self, outcome=None, fetch=None, publish_rc=None, stop="QUEUE_EXHAUSTED_OR_SMALL_BATCH", **cfg):
        loop = FakeLoop(self.root, outcome or {}, publish_rc, stop)
        return T.Trigger(dict(self.cfg, **cfg), runner=loop, fetch=fetch, clock=self.clock), loop

    # ---------------------------------------------------------------- config
    def test_config_required_placeholder_prefix_and_env_fallback(self):
        with self.assertRaisesRegex(ValueError, "PRIDEQC_ROOT"):
            T.read_config(None, env={})
        bad = self.base / "bad.env"
        bad.write_text(self.cfg_path.read_text().replace(f"PRIDEQC_ROOT={self.root}", 'PRIDEQC_ROOT="__SET_ME__"'))
        with self.assertRaisesRegex(ValueError, "PRIDEQC_ROOT"):
            T.read_config(bad, env={})
        env_only = T.read_config(None, env={k: self.cfg[k] for k in T.REQUIRED})
        self.assertEqual(env_only["PRIDEQC_ROOT"], str(self.root))
        with self.assertRaisesRegex(ValueError, "TAG_PREFIX"):
            T.read_config(self.cfg_path, env={"PRIDEQC_TAG_PREFIX": "pub-runs"})
        self.assertEqual(self.cfg["PRIDEQC_SIF"], str(self.base / "x.sif"))   # quotes and export removed
        bad.write_text("not a key value line\n")
        with self.assertRaisesRegex(ValueError, "Bad config line"):
            T.read_config(bad, env={})

    # ---------------------------------------------------------------- full runs
    def test_request_runs_loop_stages_results_and_publishes_to_production(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success"), ("b.raw", "failed")]})
        tr.submit(ACC, trigger="publication", files=files("a.raw", "b.raw", "notes.txt", "c.wiff"))
        [result] = tr.run()
        self.assertEqual(result["status"], "PARTIAL")
        self.assertEqual((result["qc_inputs"], result["qc_success"], result["published"]), (2, 1, 1))
        self.assertEqual(result["file_list_source"], "request")
        self.assertEqual(result["spectrum_files_not_read"], 1)   # c.wiff: no reader
        # the final mzQC is in the production folder, in the full-publish layout
        [mzqc] = result["mzqc"]
        self.assertEqual(Path(mzqc), self.dest / ACC / "a.raw.mzQC")
        self.assertTrue((self.dest / ACC / "a.raw.obo").is_file())
        doc = json.loads((self.dest / ACC / "project.json").read_text())
        self.assertEqual([r["sourceFile"] for r in doc["runs"]], ["a.raw"])
        self.assertEqual([r["sourceFile"] for r in doc["failedRuns"]], ["b.raw"])
        self.assertTrue(doc["runs"][0]["runTag"].startswith(f"prideqc-prod-pub-{ACC.lower()}-20261208t100000z-raw"))
        self.assertEqual((self.dest / "manifest.json").read_text(), '{"projects": 10555}\n')   # archive-wide: untouched
        self.assertIn(ACC, (self.dest / "stats/projects.ndjson").read_text())
        # staging copy stays under PRIDEQC_ROOT/results
        self.assertEqual(len(list((self.root / "results").rglob("a.raw.mzQC"))), 1)
        cmd = loop.calls[0]
        self.assertIn("production_loop.py", cmd[1])
        for flag, value in (("--only-accession", ACC), ("--lane", "QUEUE_NATIVE_RAW"), ("--min-files", "1"),
                            ("--root", str(self.root)), ("--batches", "2")):
            self.assertEqual(cmd[cmd.index(flag) + 1], value)
        self.assertEqual([cmd[i + 1] for i, c in enumerate(cmd) if c == "--concurrent-with"],
                         ["prideqc-prod-retry-raw", "prideqc-prod-chain"])
        self.assertEqual(cmd[-4:], ["--max-file-gb", "14", "--min-success", "0.5"])   # config wins (last)
        publish = loop.calls[1]
        self.assertEqual(Path(publish[1]), T.HERE / "publish_public_qc.py")   # the trigger checkout, not PRIDEQC_SOURCE
        self.assertIn("--project-only", publish)
        state = json.loads((tr.path("state", f"{ACC}.json")).read_text())
        self.assertEqual(state["status"], "PARTIAL")
        self.assertNotIn("files", state)
        run = json.loads((Path(result["run_dir"]) / "result.json").read_text())
        self.assertEqual({f["file_name"]: f["status"] for f in run["files"]}, {"a.raw": "success", "b.raw": "failed"})
        self.assertFalse(tr.path("incoming", f"{ACC}.json").exists())

    def test_complete_with_both_lanes(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")],
                                 "QUEUE_MZML_NO_VENDOR": [("other.mzML", "success")]})
        tr.submit(ACC, files=files("a.raw", "a.mzML", "other.mzML"))   # a.mzML: the .raw is read instead
        [result] = tr.run()
        self.assertEqual(result["status"], "COMPLETE")
        self.assertEqual([c[c.index("--lane") + 1] for c in loop.calls[:2]], ["QUEUE_NATIVE_RAW", "QUEUE_MZML_NO_VENDOR"])
        self.assertEqual(sorted(Path(m).name for m in result["mzqc"]), ["a.raw.mzQC", "other.mzML.mzQC"])
        self.assertEqual(result["publish"], {"dest": str(self.dest), "rc": 0})

    def test_failed_publish_is_retried_without_new_qc(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, publish_rc=1)
        tr.submit(ACC, files=files("a.raw"))
        [first] = tr.run()
        self.assertEqual((first["status"], first["reason"]), ("DEFERRED", "PUBLISH_FAILED"))
        self.assertTrue(tr.path("incoming", f"{ACC}.json").exists())
        self.clock.t = T0 + dt.timedelta(hours=7)
        loop.publish_rc, loop.outcome = None, {}     # publish works now
        calls = len(loop.calls)
        [second] = tr.run()
        self.assertEqual(second["status"], "COMPLETE")
        self.assertTrue((self.dest / ACC / "a.raw.mzQC").is_file())
        # the retry ran only the publisher: QC finished in the first attempt
        self.assertEqual([Path(c[1]).name for c in loop.calls[calls:]], ["publish_public_qc.py"])
        self.assertEqual(second["loops"], [])

    def test_no_writable_production_folder_takes_no_request(self):
        tr, loop = self.trigger(PRIDEQC_PUBLIC_QC_DEST=str(self.base / "not-mounted"))
        tr.submit(ACC, files=files("a.raw"))
        with self.assertRaisesRegex(ValueError, "not a writable folder"):
            tr.run()
        self.assertTrue(tr.path("incoming", f"{ACC}.json").exists())
        self.assertEqual(loop.calls, [])

    def test_no_qc_inputs_runs_nothing(self):
        tr, loop = self.trigger()
        tr.submit(ACC, files=files("x.wiff", "y.txt"))
        [result] = tr.run()
        self.assertEqual(result["status"], "NO_QC_INPUTS")
        self.assertEqual(loop.calls, [])

    def test_changed_mzqc_is_not_a_success(self):
        tr, _ = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]})
        tr.submit(ACC, files=files("a.raw"))
        tr.run()
        [mzqc] = list((self.root / "results").rglob("*.mzQC"))
        mzqc.write_text("changed")
        self.assertEqual(tr.receipts(ACC)["a.raw"]["status"], "mzqc_missing_or_changed")

    def test_earlier_backfill_success_counts(self):
        write_receipt(self.root, "prideqc-prod-retry-raw-b100-x", "a.raw", "success")
        tr, _ = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "failed")]})
        tr.submit(ACC, files=files("a.raw"))
        [result] = tr.run()
        self.assertEqual(result["status"], "COMPLETE")
        self.assertTrue((self.dest / ACC / "a.raw.mzQC").is_file())

    # ---------------------------------------------------------------- retries and bad input
    def test_unverified_api_list_is_deferred_then_failed(self):
        def fetch(url):   # count says 3 files, the listing has 1: not verified
            return 3 if url.endswith("/count") else [{"fileName": "a.raw", "fileSizeBytes": 10,
                                                      "fileCategory": {"value": "RAW"}}]
        tr, loop = self.trigger(fetch=fetch, PRIDEQC_MAX_ATTEMPTS="2")
        tr.submit(ACC)
        [first] = tr.run()
        self.assertEqual((first["status"], first["reason"]), ("DEFERRED", "FILE_LIST_NOT_VERIFIED"))
        self.assertEqual(first["file_list_source"], "pride_api")
        retry = json.loads(tr.path("incoming", f"{ACC}.json").read_text())
        self.assertEqual((retry["_attempts"], retry["_not_before"]), (1, "2026-12-08T16:00:00Z"))
        self.assertEqual(tr.run(), [])                       # not due yet
        self.clock.t = T0 + dt.timedelta(hours=7)
        [second] = tr.run()
        self.assertEqual(second["status"], "FAILED")
        self.assertFalse(tr.path("incoming", f"{ACC}.json").exists())
        self.assertEqual(loop.calls, [])

    def test_newer_request_replaces_a_retry(self):
        tr, _ = self.trigger(fetch=lambda url: (_ for _ in ()).throw(OSError("down")))
        tr.submit(ACC)
        newer = {"schema_version": 1, "accession": ACC, "trigger": "publication", "files": files("a.raw")}
        real_inventory = tr.inventory

        def inventory(acc, req, outdir):   # a new publication request arrives while this one runs
            T.write_json(tr.path("incoming", f"{ACC}.json"), newer)
            return real_inventory(acc, req, outdir)
        tr.inventory = inventory
        [result] = tr.run(max_requests=1)
        self.assertEqual(result["status"], "DEFERRED")
        self.assertEqual(json.loads(tr.path("incoming", f"{ACC}.json").read_text()), newer)

    def test_bad_request_fails_once(self):
        tr, _ = self.trigger()
        tr.path("incoming").mkdir(parents=True)
        tr.path("incoming", f"{ACC}.json").write_text(json.dumps({"schema_version": 1, "accession": "PXD000002"}))
        [result] = tr.run()
        self.assertEqual(result["status"], "FAILED")
        self.assertIn("BAD_REQUEST", result["reason"])
        self.assertEqual(tr.run(), [])

    def test_invalid_accession_rejected(self):
        tr, _ = self.trigger()
        with self.assertRaises(ValueError):
            tr.submit("PXD12; rm -rf /")

    def test_second_runner_is_busy(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]})
        tr.submit(ACC, files=files("a.raw"))
        with tr.path("run.lock").open("w") as held:
            fcntl.flock(held, fcntl.LOCK_EX)
            self.assertEqual(tr.run(), [])
        self.assertEqual(loop.calls, [])
        self.assertEqual(len(tr.run()), 1)

    def test_main_status_and_submit(self):
        self.assertEqual(T.main(["--config", str(self.cfg_path), "submit", ACC]), 0)
        self.assertEqual(T.main(["--config", str(self.cfg_path), "status", ACC]), 0)
        self.assertEqual(T.main(["--config", str(self.cfg_path), "status", "PXD000404"]), 1)
        self.assertEqual(T.main(["--config", str(self.base / "missing.env"), "status"]), 2)

    # ---------------------------------------------------------------- review fixes (PR 5)
    def test_killed_run_is_recovered_and_its_controller_closed(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]})
        tr.submit(ACC, files=files("a.raw"))
        run_dir, stamp = tr.claim(tr.path("incoming", f"{ACC}.json"))   # claimed, then the job was killed
        loop_dir = self.root / "work/loops" / f"prideqc-pub-{ACC.lower()}-{stamp.lower()}-raw"
        loop_dir.mkdir(parents=True)
        (loop_dir / "loop.jsonl").write_text(json.dumps({"event": "CUT", "tag": "dead-tag"}) + "\n")
        ctrl = self.root / "work/controllers/dead-tag"
        ctrl.mkdir(parents=True)
        (ctrl / "launch-attempt.txt").write_text("x")
        self.assertEqual(tr.next_due(), T0.timestamp())   # the killed run needs a job now
        [result] = tr.run()
        recovered = json.loads((run_dir / "result.json").read_text())
        self.assertEqual((recovered["status"], recovered["reason"]), ("DEFERRED", "INTERRUPTED"))
        self.assertEqual(recovered["closed_controllers"], ["dead-tag"])
        self.assertEqual((ctrl / "controller.exitcode").read_text(), "143\n")
        self.assertEqual(result["status"], "COMPLETE")     # retried in the same run (due now)
        self.assertNotEqual(result["run_dir"], str(run_dir))
        self.assertIsNone(tr.next_due())

    def test_next_due_is_the_retry_time(self):
        tr, _ = self.trigger(publish_rc=1, outcome={"QUEUE_NATIVE_RAW": [("a.raw", "success")]})
        self.assertIsNone(tr.next_due())
        tr.submit(ACC, files=files("a.raw"))
        self.assertEqual(tr.next_due(), T0.timestamp())
        [first] = tr.run()
        self.assertEqual(tr.next_due(), (T0 + dt.timedelta(hours=6)).timestamp())
        self.assertEqual(T.main(["--config", str(self.cfg_path), "next-due"]), 0)

    def test_stopped_loop_defers_and_publishes_what_is_done(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, stop="STOP_CONTROLLER_FAILED")
        tr.submit(ACC, files=files("a.raw", "b.raw"))
        [first] = tr.run()
        self.assertEqual((first["status"], first["reason"]), ("DEFERRED", "LOOP_STOP_CONTROLLER_FAILED"))
        self.assertEqual(first["qc_retryable"], ["b.raw"])
        self.assertTrue((self.dest / ACC / "a.raw.mzQC").is_file())   # published already
        self.clock.t = T0 + dt.timedelta(hours=7)
        loop.outcome, loop.stop = {"QUEUE_NATIVE_RAW": [("b.raw", "success")]}, "DONE"
        [second] = tr.run()
        self.assertEqual(second["status"], "COMPLETE")

    def test_download_failures_are_retried_until_the_loop_budget(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success"), ("b.raw", "download_failed")]},
                                stop="DONE")
        tr.submit(ACC, files=files("a.raw", "b.raw"))
        [first] = tr.run()
        self.assertEqual((first["status"], first["reason"]), ("DEFERRED", "QC_RETRYABLE"))
        retry = json.loads(tr.path("incoming", f"{ACC}.json").read_text())
        self.assertEqual(retry["_not_before"], "2026-12-08T16:00:00Z")
        for n in (1, 2):   # two more download failures: 3 receipts, production_loop gives up
            write_receipt(self.root, f"prideqc-prod-retry-raw-b10{n}-x", "b.raw", "download_failed")
        self.clock.t = T0 + dt.timedelta(hours=7)
        loop.outcome = {}
        [second] = tr.run()
        self.assertEqual(second["status"], "PARTIAL")
        self.assertEqual(second["qc_retryable"], [])

    def test_too_large_file_is_excluded_not_waited_for(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, stop="DONE")
        tr.submit(ACC, files=files("a.raw") + files("big.raw", size=14_000_000_001) + files("edge.raw", size=14_000_000_000))
        [result] = tr.run()
        self.assertEqual(result["excluded_too_large"], ["big.raw"])   # --max-file-gb 14 from the config
        self.assertEqual(result["qc_retryable"], ["edge.raw"])         # at the limit: a batch can take it
        self.assertEqual(T.Trigger(dict(self.cfg, PRIDEQC_LOOP_ARGS="")).loop_args.max_file_gb, 6.0)

    def test_zip_member_with_the_same_name_is_not_the_standalone_file(self):
        write_receipt(self.root, "prideqc-prod-arch-b001-x", "a.raw", "success",
                      source_kind="archive_member", source_archive="bundle.zip")
        tr, _ = self.trigger(stop="DONE")
        self.assertEqual(tr.receipts(ACC), {})
        tr.submit(ACC, files=files("a.raw"))
        [result] = tr.run()
        self.assertEqual(result["qc_success"], 0)

    def test_damaged_public_files_are_repaired_by_a_new_publish(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, stop="DONE")
        tr.submit(ACC, files=files("a.raw"))
        self.assertEqual(tr.run()[0]["status"], "COMPLETE")
        mzqc, obo = self.dest / ACC / "a.raw.mzQC", self.dest / ACC / "a.raw.obo"
        good_mzqc, good_obo = mzqc.read_bytes(), obo.read_bytes()
        mzqc.write_bytes(b"x" * len(good_mzqc))          # same size
        obo.write_bytes(b"y" * len(good_obo))
        self.assertEqual(tr.published(ACC), {})          # the OBO is checked too
        loop.outcome = {}
        tr.submit(ACC, files=files("a.raw"))
        self.assertEqual(tr.run()[0]["status"], "COMPLETE")
        self.assertEqual((mzqc.read_bytes(), obo.read_bytes()), (good_mzqc, good_obo))

    def test_loop_dry_run_is_refused(self):
        for args in ("--dry-run", "--dry"):
            with self.assertRaisesRegex(ValueError, "dry-run"):
                T.Trigger(dict(self.cfg, PRIDEQC_LOOP_ARGS=args))
        with self.assertRaisesRegex(ValueError, "not valid"):
            T.Trigger(dict(self.cfg, PRIDEQC_LOOP_ARGS="--no-such-option 1"))

    def test_bad_attempts_fail_that_request_and_the_queue_goes_on(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, stop="DONE")
        tr.path("incoming").mkdir(parents=True)
        tr.path("incoming", "PXD000002.json").write_text(json.dumps(
            {"schema_version": 1, "accession": "PXD000002", "_attempts": "many"}))
        tr.submit(ACC, files=files("a.raw"))
        results = {r["accession"]: r for r in tr.run()}
        self.assertEqual(results["PXD000002"]["reason"], "BAD_REQUEST_REQUEST_ATTEMPTS")
        self.assertEqual(results[ACC]["status"], "COMPLETE")

    def test_new_request_during_a_run_is_taken_and_gets_its_own_run(self):
        tr, loop = self.trigger({"QUEUE_NATIVE_RAW": [("a.raw", "success")]}, publish_rc=1, stop="DONE")
        tr.submit(ACC, files=files("a.raw"))
        real_finish = tr.finish

        def finish(accession, run_dir, **result):   # a new publication right after the deferral
            out = real_finish(accession, run_dir, **result)
            if result["status"] == "DEFERRED" and len(loop.calls) == 2:
                loop.publish_rc = None
                tr.submit(ACC, trigger="publication", files=files("a.raw"))
            return out
        tr.finish = finish
        first, second = tr.run()
        self.assertEqual((first["status"], second["status"]), ("DEFERRED", "COMPLETE"))
        self.assertNotEqual(first["run_dir"], second["run_dir"])   # same second: still two run folders

    def test_retry_never_replaces_a_request(self):
        target = self.base / "incoming" / f"{ACC}.json"
        self.assertTrue(T.write_json_new(target, {"a": 1}))
        self.assertFalse(T.write_json_new(target, {"a": 2}))
        self.assertEqual(json.loads(target.read_text()), {"a": 1})
        self.assertEqual(sorted(p.name for p in target.parent.iterdir()), [f"{ACC}.json"])

if __name__ == "__main__":
    unittest.main()
