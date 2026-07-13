"""Machine-readable night record: ``datacalib/<night>/manifest.json`` (DESIGN.md §8).

The manifest is the machine-readable twin of the human run log: per-stage
status, duration, key metrics and the warnings emitted while the stage ran.
``pc status`` pretty-prints it, and ``pc run`` uses it to skip a night that is
already done under the same configuration (``--force`` / ``--from`` override).
"""

import hashlib
import json
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from phot_calib import __version__, logs

MANIFEST_NAME = "manifest.json"


def run_hash(params):
    """Short stable hash of the pipeline-affecting parameters of a run, so a
    re-run with different knobs is never mistaken for an up-to-date night."""
    payload = json.dumps(params, sort_keys=True, default=str)
    return hashlib.sha1(payload.encode("utf-8")).hexdigest()[:8]


class Manifest:
    """The night manifest: load/save, per-stage records, freshness check."""

    def __init__(self, path, night="", observatory="", config_hash=""):
        self.path = Path(path)
        self.data = {
            "pipeline": f"phot_calib {__version__}",
            "night": night,
            "observatory": observatory,
            "config_hash": config_hash,
            "updated": "",
            "stages": {},
        }

    @classmethod
    def load(cls, path):
        """Read an existing manifest; a missing/corrupt file yields an empty
        one (a corrupt manifest must never block a re-run)."""
        m = cls(path)
        try:
            m.data = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            pass
        return m

    def save(self):
        self.data["updated"] = datetime.now().isoformat(timespec="seconds")
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.data, indent=2), encoding="utf-8")

    def stage_status(self, name):
        return self.data.get("stages", {}).get(name, {}).get("status")

    def is_fresh(self, config_hash, stages):
        """True when every requested stage is 'done' under the same config
        hash — the night needs no re-run."""
        return self.data.get("config_hash") == config_hash and all(
            self.stage_status(name) == "done" for name in stages
        )

    @contextmanager
    def stage(self, name):
        """Record one stage: status/duration/warnings, saved on exit.

        The yielded dict is the stage record; the stage may add ``metrics``,
        ``groups``, ... to it. An exception marks the stage ``failed`` (and the
        manifest is still saved) before propagating.
        """
        rec = {"status": "running"}
        self.data["stages"][name] = rec
        t0 = time.monotonic()
        with logs.capture_warnings() as captured:
            try:
                yield rec
            except Exception:
                rec["status"] = "failed"
                rec["duration_s"] = round(time.monotonic() - t0, 1)
                rec["warnings"] = list(captured)
                self.save()
                raise
        rec["status"] = "done"
        rec["duration_s"] = round(time.monotonic() - t0, 1)
        rec["warnings"] = list(captured)
        self.save()

    def mark_skipped(self, name, reason):
        self.data["stages"][name] = {"status": "skipped", "reason": reason}
        self.save()

    def summary_lines(self):
        """Human summary for ``pc status``."""
        d = self.data
        # plain ASCII: Windows consoles on legacy codepages garble em-dashes
        lines = [
            f"{d.get('pipeline', 'phot_calib')} - night {d.get('night', '?')} "
            f"({d.get('observatory', '?')})",
            f"config {d.get('config_hash', '?')} - updated {d.get('updated', '?')}",
        ]
        warnings_ = []
        for name, rec in d.get("stages", {}).items():
            status = rec.get("status", "?")
            duration = f"{rec['duration_s']:.1f}s" if "duration_s" in rec else ""
            metrics = rec.get("metrics", {})
            info = " ".join(f"{k}={v}" for k, v in metrics.items())
            if status == "skipped" and rec.get("reason"):
                info = rec["reason"]
            lines.append(f"  {name:<11} {status:<8} {duration:>7}  {info}".rstrip())
            for w in rec.get("warnings", []):
                warnings_.append(f"  {name}: {w}")
        if warnings_:
            lines.append("warnings:")
            lines.extend(warnings_)
        return lines
