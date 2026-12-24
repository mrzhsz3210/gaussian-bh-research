# Reproduce the checks

The scripts cover different parts of the argument. Read [the overview](README.md) and the statements at each link before interpreting a successful run. Experimental searches are separated from the certificate checks. Do not use Python's optimization flag, disable C++ assertions or enable fast-math.

## Start at the repository root

The integrity check uses only Python 3. It reads files and does not execute their contents. The other steps below run the included programs. A 64-bit Python 3.12 environment is recommended. Use the corresponding Python executable on other platforms. These examples use PowerShell.

~~~powershell
python -B verify_files.py
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r advances/requirements.txt
$py = (Resolve-Path .venv/Scripts/python.exe).Path
$env:OPENBLAS_NUM_THREADS = "1"
$env:PYTHONUTF8 = "1"
~~~

## The v1.5.0 continuation

Use Python 3.12 with assertions. From the repository root, run the following in a clean environment. Choose a new path for each output directory.

~~~powershell
& $py -m pip install -r continuation/requirements.txt
& $py -B continuation/reproduce.py --all --logs .local/replay
~~~

This runs 47 calculations with the reference outputs in [logs](continuation/logs), three for [partial layers](continuation/through70/incidence.md), three for [quartets](continuation/quartets/quadruples.md), two for the [six-test endpoint](continuation/sixlimit/endpoint.md), and the Python stage of the [seven-test single-signal calculation](continuation/sixtrue.md). The first 47 output files can be compared by name. The additional groups check their reference logs inside the launcher. The Python stage checks the integer inequalities and regenerates inputs. To include the continuous proof, compile the standalone kernel on a little-endian platform with signed 128-bit integers. Keep overflow traps and assertions enabled.

~~~powershell
g++ -std=c++20 -O3 -UNDEBUG -ftrapv continuation/sixtrue/verify.cpp -o verify.exe
& $py -B continuation/reproduce.py --all --logs .local/full --exe ./verify.exe --workers 4
~~~

The continuous run replaces the quick stage and compares the sorted record of 852 jobs byte for byte with [continuous.txt](continuation/sixtrue/continuous.txt). It can take hours. To rerun just that stage, use the commands in [the chapter](continuation/sixtrue.md). Compiled binaries, scratch inputs and optimizer states are excluded from the release. The [reader guide](continuation/reader/README.md) covers the HTML and PDF builds. Numerical checks leave the analytic arguments open to review.

## Four through seven tests in v1.4.0

See the [detailed guide](certificates/audit.md) and [run record](certificates/logs/replay.txt). For this group install the specified dependencies in the environment above. Keep assertions enabled. Use g++ with C++17 and OpenMP for continuous rebuilds. Select a Lean 4.36.0 executable for the formal checks.

~~~powershell
& $py -m pip install -r certificates/requirements.txt
& $py -B certificates/dawn/recheck.py --only-hash
& $py -B certificates/run.py quick fine
~~~

The quick groups check the new calculations against recorded upstream bounds. To regenerate the underlying certificates, follow the groups in [the guide](certificates/audit.md). For example, the six-test center uses the original numerical kernels plus the six revised goals.

~~~powershell
& $py -B certificates/run.py base records
& $py -B certificates/run.py four
& $py -B certificates/run.py tables --lean lean
& $py -B certificates/run.py five-three five-four
& $py -B certificates/run.py gaps gaps-fine gaps-three gaps-top
& $py -B certificates/run.py six-three center sharpen control
& $py -B certificates/run.py high small extra seven
& $py -B certificates/run.py seven-lean --lean lean
& $py -B certificates/run.py two shift
& $py -B certificates/run.py lean --lean lean
~~~

Some groups take hours. The extracted source files, kernel inputs and logs are mapped in [origin.tsv](certificates/origin.tsv). The [mathematical derivations](certificates/README.md) specify where the estimates are used. A successful run has the scope of the selected checks only.

## Two duplicate pairs among six tests

Use the same environment as above. The finite audit requires only Python. The full suite uses NumPy and python-flint through the adjacent bounds modules. Execute the following at the repository root.

~~~powershell
& $py -B pairs/run.py --quick
& $py -B pairs/run.py
& $py -B bounds/check_six_band.py
~~~

The second command runs seven calculations in separate processes and compares their pass statements to the logs. They cover all seven symbols in the finite audit, the band and nearly coincident extension, the initial interval, and the level sweep through two thirds. The last three are run at 112 and 160 bits. The third command recomputes an earlier lower bound used in the strict band comparison. The all-level proof instead uses a separate pair of triples as the comparator. See [the assumptions](pairs/README.md) and [the analytical argument](pairs/all-levels.md).

For the detailed level bounds run each script directly, for example

~~~powershell
& $py -B pairs/initial.py --fine
& $py -B pairs/middle.py --verbose
& $py -B pairs/middle.py --fine --verbose
& $py -B pairs/paired6.py --fine --parts 2 --verbose
~~~

Keep the original directories together. The different numerical resolutions share analytical assumptions and code. Review these assumptions separately from the arithmetic checks.

## Earlier calculations in bounds

A C++17 compiler named g++ is needed for the full suite. The quick run uses the Python environment above. All commands below start at the repository root.

~~~powershell
& $py -B bounds/run.py --quick
& $py -B bounds/run.py --jobs 3
~~~

The quick command runs 10 checks, including finite prices but skipping the long continuous price calculations. The second runs 23 checks, including both resolutions of the four- and five-test certificates, the original three-null finite and tail sweeps, an exact level replay, both six-null matrices and the six-test level band, two-sided mixed upper bounds, rational recursions and the one- and two-signal witnesses. The numerical computations can take many minutes. Omit --jobs 3 to run sequentially on a machine with less RAM. Each program checks its own conditions and the runner compares its pass statements with the recorded ones. It does not require identical last digits from other builds of the numerical libraries.

Each check has a direct command. For example, to examine the five-test comparison in isolation use

~~~powershell
& $py -B bounds/check_five.py
& $py -B bounds/check_five_range.py
& $py -B bounds/check_three.py
& $py -B bounds/refine.py range
~~~

Read the [evidence map](bounds/README.md) for the analytical inputs and limitations. The full five-test range argument also uses the original three-null level sweeps, both included in the full command. All work under bounds is computer assisted. The supplied Lean modules listed below concern earlier, selected lemmas.

## Earlier update checks in advances

From the repository root, after the environment setup above, run

~~~powershell
& $py -B advances/run.py --quick
& $py -B advances/run.py
~~~

The quick run covers the five-test Fourier calculation, six-test bin inequalities, and the seven-test and mean-shift endpoint computations. The full run also checks the corrected affine envelope, supplementary results, floating-point diagnostics and the four-test input digest. These are **13 programs** in the full run, including the four quick checks. An exception or nonzero exit is a failure. The exact and interval tests check inequalities at runtime. The numerical diagnostics can vary in their last digits. See [what the checks cover](advances/README.md). The files under advances/logs and supplement/logs were generated on 14 December 2026.

For the mathematical details see [the English interval argument](advances/seven-extension.md), [one Gaussian signal](advances/one-signal.md), [the five-test calculation](advances/five-null.md) and [the Section 31 correction](review/paper/notes.md). The original review PDF is the historical twenty-page note.

## Original seven-test witness

~~~powershell
& $py -B review/run_checks.py --seven
~~~

This checks the bin inequalities, encloses the necessary bivariate probabilities, then computes the entire example separately by integration over planar cells. The asymptotic arguments also require the mathematical text. The finite-level witness and the moving-covariance construction have different parameters. The limiting lower bound in the [short proof](review/paper/seven-short.md) is not a uniform bound at every finite level.

## Review collection

~~~powershell
& $py -B review/run_checks.py
& $py -B review/run_checks.py --dense
~~~

The first command runs 11 programs including the seven-test checks. The second uses a finer grid for weak positive correlations. The reference output is in [review/logs](review/logs). The optional raw-archive comparison under review/audit is for holders of the exact historical input only. The public four-test verifier below works without any historical ZIP file or article PDF.

## Research collection

The numerical checks use Python with NumPy, SciPy and python-flint, plus a C++17 compiler named g++ with OpenMP. The exact versions used in the original working materials are in [requirements.txt](research/requirements.txt). Reserve several gigabytes for temporary files. The long-running programs use fresh temporary directories. The following commands assume the Python variable was set at the repository root.

~~~powershell
& $py -B research/round2/verify_all.py
& $py -B research/next/verify.py
& $py -B research/next/general/separate.py
& $py -B research/next/five4/obstruction.py
& $py -B research/next/five4/triple.py
& $py -B research/next/five4/uniform.py
& $py -B research/next/five4/region.py
~~~

The [first four-test implementation](research/round2/reproduce.md) and the [integer middle-range implementation](research/next/audit/audit.md) share analytic arguments. Agreement is useful for detecting software errors. Both remain subject to the underlying mathematical assumptions.

To validate the selected formal lemmas, use Lean 4.36.0 on PATH or pass its full executable path as the argument to the checker.

~~~powershell
& $py -B research/next/lean/check_lean.py
~~~

The [scope note](research/next/lean/README.md) lists the 8 modules and 19 axiom reports. The full probability theorems have not been checked end to end in Lean.

## What a pass means

Each verifier concerns stated inequalities, pointwise tables, or finite certificates. The limits, isoperimetric argument, conditional couplings, treatment of degeneracies and the correspondence between code and mathematical definitions require independent reading. A computer check does not establish scholarly priority. Reviewers should identify the exact release when reporting a discrepancy.
