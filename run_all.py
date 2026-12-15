"""Run S1, S2, S3 in order (plots go to plots/s1, plots/s2, plots/s3), then the sanity tests.

    python run_all.py            # everything (~1-2 minutes on a normal laptop CPU)
    python run_all.py --no-tests # sims only
"""
import sys
import time

import pytest

from sims import s1_sizing, s2_planar, s3_envelope


def main():
    t0 = time.time()
    for name, mod in (("S1 sizing", s1_sizing), ("S2 planar control", s2_planar), ("S3 divert envelope", s3_envelope)):
        print(f"\n===== {name} =====")
        t = time.time()
        mod.main()
        print(f"({name} took {time.time() - t:.1f} s)")
    code = 0
    if "--no-tests" not in sys.argv:
        print("\n===== sanity tests =====")
        code = pytest.main(["-q", "tests"])
    print(f"\nAll done in {time.time() - t0:.0f} s. Plots are in plots/s1, plots/s2, plots/s3.")
    return int(code)


if __name__ == "__main__":
    sys.exit(main())
