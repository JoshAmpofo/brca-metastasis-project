"""
Prints an estimated peak RAM and wall-clock time for the calling script, based on the HARDWARE_TIER in config.yaml, before any heavy computation starts. Design Rule #8 from the implementation guide.

Inputs:
    - config/config.yaml (hardware.tier)

Outputs:
    - stdout message only

Must implement:
    - report(step_name: str, est_ram_gb: dict, est_minutes: dict) -> None
    -   where est_ram_gb/est_minutes are dicts keyed by tier1_4gb/tier2_16gb

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""

from __future__ import annotations

import os
import sys

# Match the scaffold's import convention: every script inserts src/utils on sys.path and
# imports these modules flat, so they must not rely on being part of a package.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from io_utils import load_config  # noqa: E402

TIERS = ("tier1_4gb", "tier2_16gb")


def current_tier(cfg: dict | None = None) -> str:
    cfg = cfg or load_config()
    tier = cfg.get("hardware", {}).get("tier", "tier1_4gb")
    if tier not in TIERS:
        raise ValueError(f"Unknown hardware tier {tier!r}; expected one of {TIERS}")
    return tier


def n_jobs(cfg: dict | None = None) -> int:
    """Parallelism from config, never a hardcoded -1 (Section 7)."""
    cfg = cfg or load_config()
    hw = cfg.get("hardware", {})
    key = "n_jobs_tier1" if current_tier(cfg) == "tier1_4gb" else "n_jobs_tier2"
    return int(hw.get(key, 2))


def available_ram_gb() -> float | None:
    """MemAvailable in GB, or None off Linux. Used only to warn, never to gate."""
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1_048_576
    except (OSError, ValueError, IndexError):
        return None
    return None


def report(step_name: str, est_ram_gb: dict, est_minutes: dict, cfg: dict | None = None) -> None:
    """Announce the expected cost of a heavy step before it starts.

    est_ram_gb / est_minutes are keyed by tier so a student on a 4 GB laptop and an
    advanced-compute user on 16 GB each see a number that applies to them.
    """
    cfg = cfg or load_config()
    tier = current_tier(cfg)
    ram = est_ram_gb.get(tier)
    minutes = est_minutes.get(tier)

    print("-" * 60)
    print(f"[hardware_guard] {step_name}")
    print(f"  tier          : {tier}  (n_jobs={n_jobs(cfg)})")
    if ram is not None:
        print(f"  est peak RAM  : ~{ram} GB")
    if minutes is not None:
        print(f"  est wall-clock: ~{minutes} min")

    actual = available_ram_gb()
    if actual is not None:
        print(f"  available RAM : {actual:.1f} GB")
        # Warn, don't raise: a tight estimate is not a reason to refuse to run.
        if ram is not None and actual < ram:
            print(f"  WARNING: estimate ({ram} GB) exceeds available RAM "
                  f"({actual:.1f} GB). Expect swapping; consider max_samples "
                  f"or tier1_4gb.")
    print("-" * 60)


def main():
    cfg = load_config()
    print(f"[hardware_guard] tier={current_tier(cfg)} n_jobs={n_jobs(cfg)} "
          f"available_ram={available_ram_gb()}")
    report(
        "self-test",
        est_ram_gb={"tier1_4gb": 1, "tier2_16gb": 2},
        est_minutes={"tier1_4gb": 1, "tier2_16gb": 1},
        cfg=cfg,
    )


if __name__ == "__main__":
    main()
