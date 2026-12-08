"""publication_trigger_submit.sh with stub Slurm commands: one waiting job, earliest start wins."""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "nextflow/bin/publication_trigger_submit.sh"
STUB = """#!/usr/bin/env bash
echo "$(basename "$0") $*" >> "$STUB_DIR/calls"
case "$(basename "$0")" in
  squeue) case "$*" in *"-o %A"*) [ -n "${STUB_PENDING:-}" ] && echo "$STUB_PENDING" ;;
                     *"-o %S"*) echo "${STUB_START:-N/A}" ;; esac ;;
  sbatch) echo 555 ;;
esac
exit 0
"""


@unittest.skipIf(shutil.which("bash") is None or shutil.which("date") is None, "needs bash and date")
class TriggerSubmitTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        code = self.base / "code/nextflow/bin"
        code.mkdir(parents=True)
        (code / "publication_trigger.sbatch").write_text("#!/bin/bash\n")
        stubs = self.base / "stubs"
        stubs.mkdir()
        for name in ("squeue", "sbatch", "scontrol"):
            (stubs / name).write_text(STUB)
            (stubs / name).chmod(0o755)
        self.config = self.base / "trigger.env"
        self.config.write_text(f"PRIDEQC_TRIGGER_CODE={self.base / 'code'}\nPRIDEQC_TRIGGER_DIR={self.base / 't'}\n"
                               'PRIDEQC_TRIGGER_SBATCH_ARGS="--partition=datamover"\n')
        self.env = dict(os.environ, PATH=f"{stubs}:{os.environ['PATH']}", STUB_DIR=str(self.base), TZ="UTC")

    def submit(self, **env):
        (self.base / "calls").unlink(missing_ok=True)
        p = subprocess.run(["bash", str(SCRIPT), str(self.config), "PXD000001"], env=dict(self.env, **env),
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        return p.stdout.strip(), (self.base / "calls").read_text().splitlines()

    def test_new_publication_submits_now(self):
        out, calls = self.submit()
        self.assertEqual(out, "555")
        self.assertIn("--begin=now", calls[-1])
        self.assertIn("--partition=datamover", calls[-1])

    def test_retry_job_starts_at_the_retry_time(self):
        out, calls = self.submit(PRIDEQC_TRIGGER_BEGIN="1796745600")   # 2026-12-08T16:00:00Z
        self.assertIn("--begin=2026-12-08T16:00:00", calls[-1])

    def test_new_publication_pulls_a_delayed_job_forward(self):
        out, calls = self.submit(STUB_PENDING="77", STUB_START="2026-12-09T04:00:00")
        self.assertEqual(out, "pending:77")
        self.assertIn("scontrol update JobId=77 StartTime=now", calls)
        self.assertFalse(any(c.startswith("sbatch") for c in calls))

    def test_retry_never_delays_a_waiting_job(self):
        _, calls = self.submit(STUB_PENDING="77", STUB_START="2026-12-08T10:00:00",
                               PRIDEQC_TRIGGER_BEGIN="1796745600")
        self.assertFalse(any(c.startswith("scontrol") for c in calls))
        _, calls = self.submit(STUB_PENDING="77", STUB_START="2026-12-09T10:00:00",
                               PRIDEQC_TRIGGER_BEGIN="1796745600")
        self.assertIn("scontrol update JobId=77 StartTime=2026-12-08T16:00:00", calls)


if __name__ == "__main__":
    unittest.main()
