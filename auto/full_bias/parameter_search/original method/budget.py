"""Replay the pooled sampler's per-width time budget at batch boundaries."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pooled

BLANK = ("bsr", "abs_bsr", "bias", "bias_se", "se", "relative_se", "triple",
         "pair", "cube", "ideal", "dead", "ideal_se", "dead_se")


def classify(blocks, limits):
    limit = 3600 * limits["max_hours"]
    seconds = 0.
    status, hours = "pending", None
    for b in blocks:
        seconds += b["seconds"]
        if pooled.passed(b, limits):
            status, hours = "resolved", seconds/3600
            continue
        status, hours = "pending", None
        rel = b["rel"]
        if seconds >= 30 and b["influence"] <= limits["influence"] and 0 < rel < float("inf"):
            projected = max(seconds, seconds*(rel/limits["relative_se"])**2)
            if projected > limit:
                return "skipped", projected/3600
            hours = projected/3600
        if seconds >= limit:
            return "skipped", seconds/3600
    return status, hours
