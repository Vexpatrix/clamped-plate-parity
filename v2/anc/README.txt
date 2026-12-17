Parity changes of the first eigenfunction of a strictly convex clamped plate
Daniel Duncan, revision of 17 December 2026
All versions at https://doi.org/10.5281/zenodo.24799877

Quick start
-----------
Unpack the source archive. From its root, run pdfLaTeX twice on
clamped-plate-parity.tex with centre-lines.tex beside it. To check the
numerical proof, change to the anc directory and run

    python -B -I verify.py
    python -B -I verify_ranges.py

These two commands require only Python and python-flint. Keep assertions
enabled. For the reference environment, install python-flint==0.9.0 into a
Python 3.14 virtual environment. Isolated mode (-I) ignores user site packages.

The first command checks 48 sector enclosures at 24 points, the signs at
the ten endpoints of the five brackets, and the compression bound at 8.
The second checks 783 cells, including a derivative sign on each of the
five brackets, and rechecks the opposite endpoint signs. Both should exit
with code 0. Their last lines are, respectively,

    All 24 parity comparisons, five crossing brackets and compression lower bound passed.
    Continuum parity and five unique crossings verified.

Reference run
-------------
CPython 3.14.2, python-flint 0.9.0, FLINT 3.6.0 (includes Arb), Windows x64,
one thread, Intel Core i9-11900K. Ball precision is set to 155 decimal digits.
The point and cell runs including CSV export took 2.7 and 154 seconds on
this machine. Wall times vary. To check the library versions, use

    python -I -c "import flint; print(flint.__version__, flint.__FLINT_VERSION__)"

To regenerate the two supplied logs, run

    python -B -I verify.py --csv points-new.csv
    python -B -I verify_ranges.py --csv cells-new.csv

Choose unused output filenames. No CSV is read by either proof checker.
Only successful checks produce rows for export. The reference CSV files
were made with these options. SHA256SUMS gives file hashes relative to anc.

Inputs
------
trials.json contains two rational-decimal Legendre trials per point.
range-trials.json.gz contains the rational endpoints, reference parameters
and trials for the subdivision. A support record gives the additional
coefficients for affine interpolation in a^(-2). The two Python programs
supply all the comparison tests. The choice of a candidate threshold uses
a machine approximation. Acceptance uses interval inequalities only.

To limit the file size, coefficients on sign cells with ample margin are
rounded to fewer decimals. The crossing cells and the tightest sign cells
keep 17 significant digits. The checker reads every stored coefficient as
an exact decimal, so its bounds apply to the trials as stored.

Reading the logs
----------------
Both CSV files use the paper's dimensionless variables. The degree is 4 or 6.
The problem is buckling or compressed (vibration at load 9). EE and OE are
even in Y and respectively even or odd in X. With suffixes _lo and _hi,
decimal endpoints are rounded outward to 18 significant digits. Their
directions are checked against the exact dyadic endpoints by rational
arithmetic. Read endpoints as exact decimals, not binary floating point.
The screen summaries are rounded to nearest for orientation only.

points.csv has 24 rows. The column a gives the exact aspect ratio.
parity labels the lower sector. EE_lo, EE_hi and the corresponding OE
columns enclose the two first sector eigenvalues. The rho pairs enclose
the certified thresholds for the second eigenvalues. E_hi bounds the
nonnegative Temple error in (6). gap_lo and gap_hi enclose the signed
difference g = lambda_OE - lambda_EE. Table 1 scales this by 10^6.

cells.csv has one row for each closed interval [left,right]. All endpoints
are exact decimals. Within a family the interiors are disjoint. Each row
contains the following fields, with a sector prefix where appropriate.

    rho_lo, rho_hi    Enclosure of the threshold certified at right.
    mu_lo, mu_hi      Trial Rayleigh quotient over the whole cell.
    separation_lo     Positive lower bound for rho - mu.
    E_hi              Upper bound for the Temple error in (6).
    mu_diff_lo,       Enclosure of mu_OE - mu_EE, formed using a common
    mu_diff_hi        denominator before interval evaluation.
    gap_lo, gap_hi    Lower and upper bounds for g from (7), including
                      both error terms. Do not subtract independently
                      rounded sector columns to reconstruct this pair.
    slope_lo,         Enclosure of dg/d(log a) on a crossing bracket.
    slope_hi          Both fields are empty on ordinary sign cells.
    margin_lo         Positive lower bound in the direction being tested.

The test column determines which directed margin is certified.

    even    g > 0        gap_lo
    odd     g < 0       -gap_hi
    up      slope > 0    slope_lo
    down    slope < 0   -slope_hi

The gap bounds on the five slope cells contain zero. For those cells use
the two corresponding rows of points.csv to see the endpoint reversals.
The minima of margin_lo for sign and slope tests separately give Table 2
after downward rounding. Counts in order of increasing degree, buckling
first, are 303+1, 203+2 and 272+2 (sign cells + slope cells).

Optional ellipse comparison in Section 2
----------------------------------------
    python -B -I ellipse.py

This floating-point experiment uses NumPy 2.5.5 and SciPy 1.18.1 on the
reference machine. It is separate from verification of Theorem 1. It
compares the four reflection sectors for both quotients on 41 ellipses
at three basis sizes. On the largest basis the smallest OE minus EE
differences are about 0.10294 and 0.81053, both at 8. The final lines
list the largest-basis results for all sampled shapes.
