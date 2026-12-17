Verification for Parity changes of the first mode of a strictly convex clamped plate

From this directory, run:

    python -B -I verify.py
    python -B -I verify_ranges.py

Requires Python and python-flint. Tested with Python 3.14 and python-flint 0.9.0.
Keep both scripts and the two trial data files in this directory.
Run with assertions enabled.

The point checker reads one rational polynomial per sector and test point. It verifies
the hinged count and, where needed, the trace bound for the second sector
eigenvalue. Exact polynomial integration with interval moments then encloses
the first sector eigenvalue by Temple's inequality. It checks 48 enclosures,
24 parity comparisons, all five crossing brackets and the positive compression
lower bound. The final line is:

    All 24 parity comparisons, five crossing brackets and compression lower bound passed.

The interval checker validates a contiguous cover of each of the three spans.
Its test on a cell is a strict sign of either the parity gap or the derivative
of that gap inside a crossing bracket. It rechecks the endpoint signs of
the five brackets. The final line is:

    Continuum parity and five unique crossings verified.
