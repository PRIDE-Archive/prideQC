"""production_chain.sbatch with a stub production_loop.py and stub Slurm commands (bash only)."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "nextflow/bin/production_chain.sbatch"

# Stub loop: appends the events in $STUB_EVENTS (JSON list) to its loop.jsonl, exits $STUB_RC.
LOOP = """import json, os, sys
a = sys.argv[1:]
root, loop_id = a[a.index("--root") + 1], a[a.index("--loop-id") + 1]
d = os.path.join(root, "work/loops", loop_id)
os.makedirs(d, exist_ok=True)
with open(os.path.join(d, "argv.json"), "w") as fh:
    json.dump(a, fh)
with open(os.path.join(d, "loop.jsonl"), "a") as fh:
    for e in json.loads(os.environ["STUB_EVENTS"]):
        fh.write(json.dumps(e) + "\\n")
sys.exit(int(os.environ.get("STUB_RC", "0")))
"""
SBATCH = """#!/usr/bin/env bash
printf '%s\\n' "$@" > "$STUB_DIR/sbatch.args"
[ -n "${STUB_SBATCH_FAIL:-}" ] && { echo "sbatch: error: QOSMaxSubmitJobPerUserLimit" >&2; exit 1; }
echo 4242
"""
SQUEUE = """#!/usr/bin/env bash
echo 7-00:00:00
"""


@unittest.skipIf(shutil.which("bash") is None, "needs bash")
class ProductionChainTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.root = self.base / "root"
        src = self.base / "src/nextflow/bin"
        src.mkdir(parents=True)
        (src / "production_loop.py").write_text(LOOP)
        self.stubs = self.base / "stubs"
        self.stubs.mkdir()
        for name, body in (("sbatch", SBATCH), ("squeue", SQUEUE)):
            (self.stubs / name).write_text(body)
            (self.stubs / name).chmod(0o755)
        self.chain = self.root / "work/chains/c1"

    def run_job(self, events, rc=0, first=5, **env):
        e = dict(os.environ, PATH=f"{self.stubs}:{os.environ['PATH']}", STUB_DIR=str(self.base),
                 PRIDEQC_SOURCE=str(self.base / "src"), CHAIN_ID="c1", CHAIN_ROOT=str(self.root),
                 CHAIN_FIRST_BATCH=str(first), CHAIN_BATCHES="2", STUB_EVENTS=json.dumps(events),
                 STUB_RC=str(rc), SLURM_JOB_ID="100", SLURM_JOB_PARTITION="datamover",
                 SLURM_JOB_ACCOUNT="pride", SLURM_CPUS_PER_TASK="2", SLURM_MEM_PER_NODE="12288", **env)
        (self.base / "sbatch.args").unlink(missing_ok=True)
        p = subprocess.run(["bash", str(SCRIPT), "--lane", "QUEUE_NATIVE_RAW"], env=e,
                           capture_output=True, text=True)
        return p.returncode

    def chain_events(self):
        return [json.loads(line) for line in (self.chain / "chain.jsonl").read_text().splitlines()]

    def sbatch_args(self):
        f = self.base / "sbatch.args"
        return f.read_text().splitlines() if f.exists() else None

    PASS_DONE = [{"event": "RESULT", "batch": 5, "verdict": "PASS"},
                 {"event": "RESULT", "batch": 6, "verdict": "PASS"}, {"event": "DONE"}]

    def test_done_submits_next_job_with_this_jobs_settings(self):
        self.chain.mkdir(parents=True)
        (self.chain / "sbatch-args").write_text("--time=3-00:00:00  # shorter\n")
        self.assertEqual(self.run_job(self.PASS_DONE), 0)
        args = self.sbatch_args()
        for a in ("--partition=datamover", "--account=pride", "--cpus-per-task=2", "--mem=12288M",
                  "--time=7-00:00:00", "--time=3-00:00:00", "--dependency=afterany:100"):
            self.assertIn(a, args)
        self.assertLess(args.index("--time=7-00:00:00"), args.index("--time=3-00:00:00"))   # file wins
        self.assertIn("CHAIN_FIRST_BATCH=7", [x for x in args if x.startswith("--export=")][0])
        self.assertEqual(self.chain_events()[-1]["event"], "SUBMIT_NEXT")

    def test_refused_submission_fails_the_job(self):
        self.assertEqual(self.run_job(self.PASS_DONE, STUB_SBATCH_FAIL="1"), 4)
        last = self.chain_events()[-1]
        self.assertEqual((last["event"], last["reason"]), ("CHAIN_STOP", "SUBMIT_FAILED"))

    def test_restart_ignores_the_log_of_an_earlier_job(self):
        self.assertEqual(self.run_job(self.PASS_DONE), 0)
        # same chain and first batch again; this time the loop dies before any event
        self.assertEqual(self.run_job([], rc=1), 1)
        self.assertIsNone(self.sbatch_args())
        last = self.chain_events()[-1]
        self.assertEqual((last["event"], last["reason"]), ("CHAIN_STOP", "NO_LOOP_LOG"))

    def test_done_with_a_crash_exit_code_does_not_continue(self):
        self.assertEqual(self.run_job(self.PASS_DONE, rc=1), 1)
        self.assertIsNone(self.sbatch_args())
        self.assertEqual(self.chain_events()[-1]["reason"], "LOOP_EXIT_1")

    def test_chain_stop_reaches_the_loop_at_once(self):
        self.assertEqual(self.run_job([{"event": "STOP", "reason": "STOP_FILE"}], rc=3), 3)
        loop_stop = self.root / "work/loops/c1-b005/STOP"
        self.assertTrue(loop_stop.is_symlink())
        self.assertFalse(loop_stop.exists())            # no chain STOP yet
        (self.chain / "STOP").write_text("")
        self.assertTrue(loop_stop.exists())             # the loop guard sees it with no delay


if __name__ == "__main__":
    unittest.main()
