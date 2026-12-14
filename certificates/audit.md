# Reproducing the December 14 calculations

**What this release establishes.** The computations check particular inequalities and their recorded numerical enclosures. A working proof also needs the reductions connecting those inequalities to the stated probabilistic model. Agreement of two runs tests reproducibility. Independent code provides a different check of the parts it implements. None of these substitutes for a review of the entire argument.

## Source and changes

The [signed input record](../record/dawn-input.json) identifies the submitted archive. Its full list covered 1,295 other files, and its earlier list covered 898 overlapping files. Both lists verified. The original archive is kept separately from the public edition. Its digest identifies the input without making the contents of a private archive available for inspection.

The public mathematical extract comprises 1,094 selected files. [origin.tsv](origin.tsv) maps each selected path to its input and public digests. [source-files.sha256](source-files.sha256) is the hash list for the public extract. Of those files 966 are byte-identical. The edits within that list are 126 Markdown files and the two replay entry points [night](night/recheck.py) and [dawn](dawn/recheck.py). These entry points read the selected public manifest. Mathematical code and data used by their checks retain their input bytes. New overview chapters, replay code and checks are covered separately by the [release manifest](../SHA256SUMS.txt).

The four-test [TeX file](dawn/tight/FourTests.tex) and [recompiled PDF](dawn/tight/FourTests.pdf) are edited derivatives outside that extract. The mathematical text of pages 1–9 is unchanged. The last page updates the public reproduction steps, table verification, project credit and AI disclosure. The earlier [review manuscript](../review/paper/notes.md) and the [source comparison](advance/comparison.md) explain overlaps with the work already released. Shared constructions are counted once.

## Environment and safe starting point

Use a fresh checkout of the tag or the release ZIP. Use a short extraction path on Windows. From the repository root, first run the file checks. A valid hash identifies a file, without validating the mathematics it contains.

~~~sh
python -B verify_files.py
python -m pip install -r certificates/requirements.txt
python -B certificates/dawn/recheck.py --only-hash
python -B certificates/run.py quick
~~~

The checks here used 64-bit Windows, Python 3.12.10, NumPy 2.4.2, SciPy 1.17.0, python-flint 0.9.0, g++ 16.2 with C++17 and OpenMP, and Lean 4.36.0. Some original notes describe another Python version. Keep Python and C++ assertions enabled. Use a separate Python environment. The public [runner](run.py) copies the required inputs to temporary storage. Its optional groups can be run separately. Several are long CPU calculations. Set the temporary directory outside the source tree.

### Short checks

- `quick` enumerates the six-test labels, rechecks signed residual prices, integrates the 49-cell example, tests its smooth perturbation, checks the three-null band, reads the stricter central logs and recomputes the new propagation constants. It relies on upstream central enclosures.
- `fine` doubles the left angular mesh and increases the radial integration resolution. See the [two resolutions](logs/wider-fine.txt).
- `base` runs the received short checks on a clean copy. `records` includes the earlier five-test and high-level certificate audits, with independent labelled comparisons. These options do not regenerate all continuous bounds.

### Full calculations by question

Prefix each group below with `python -B certificates/run.py`. Give the path to Lean after `--lean` when it is not on the executable search path. For example,
~~~sh
python -B certificates/run.py four
python -B certificates/run.py tables --lean lean
python -B certificates/run.py five-three five-four
python -B certificates/run.py gaps gaps-fine gaps-three gaps-top
python -B certificates/run.py six-three center sharpen
python -B certificates/run.py fine high seven
python -B certificates/run.py lean seven-lean --lean lean
~~~

|Group|Scope|
|---|---|
|`four`|Reconstruct the finite prices and recompute the continuous bounds of the 664 rows.|
|`tables`|Regenerate the Lean integer proofs from row one and compare the complete log.|
|`five-three`|Rebuild the 58 tail, 241 finite and 209 middle intervals for three true nulls.|
|`five-four`|Rebuild the 1,260 small-level rows, 80 central endpoints and 19 upper intervals. Also check the independent labelled states.|
|`gaps`, `gaps-fine`|Recompute the five-test interpolation, equicorrelation lift and plateau constants at the stated resolutions.|
|`gaps-three`, `gaps-top`|Rebuild the 209 lowered three-null targets and 19 high-level comparisons for five tests.|
|`six-three`|Check the earlier three-null tail and 436 finite intervals.|
|`center`|Recompute four- and five-null baseline bounds and successive refinements, including the wide-angle calculation.|
|`sharpen`|Rebuild all six stricter integer goals and check the exact central aggregation.|
|`control`|Repeat five grouped or separated calculations with explicit array initialization.|
|`high`|Rebuild the six- and seven-test upper intervals, then the six-test extension to 0.6235.|
|`seven`|Recompute the symmetric example, two interval covers, a second probability calculation and limiting ratio.|
|`seven-lean`|Check the 800 finite cases in Lean, including both possible first-rank passes.|
|`small`|Replay the earlier six-test cluster and path checks used in the small-level argument.|
|`two`|Run the two-sided checks and compare the full higher-dimensional witness output.|
|`shift`|Run the finite and small-level mean-shift calculations and the restricted one-factor comparisons.|
|`extra`|Recheck earlier geometry bounds, all-null examples and selected auxiliary estimates.|
|`lean`|Check supporting modules from several stages. Run `tables` separately.|

This is a map of the mathematical calculations. See [the verification record](logs/replay.txt) for the runs actually performed. The earlier release trees have their own [reproduction instructions](../REPRODUCING.md). Commands embedded in historical notes are relative to the appropriate mathematical subtree, usually `certificates` here.

## Which conclusions rely on which checks?

**Four tests.** The [integer reconstruction](dawn/tight/independent.log) checks 415,000 labelled states. The [full Lean record](logs/tables.txt) covers the same 664 rows. Its 42 batches finish with eight rows. SHA-256 of the concatenated generated sources is `8fc1b12f93c00f4c3292144cf54f320637e97d430adb5441be81162ff5e16a97`. The 88 axiom reports from twelve other modules in the dawn group are a separate count. None of these counts measures the fraction of the proof that has been formalized.

**Five tests.** The [small-level log](night/low/labelled.txt) and [central labelled log](night/audit/middle.txt) exercise discrete inequalities. The [central endpoint log](night/mid/audit.log) records hashes and error margins for the angular calculation. One needs the [interpolation estimates](night/mid/theory.md) as well. Box counts include parents that were subdivided. The extra 900 small-level integral comparisons are diagnostic samples. The [additional gap proof](five-gap.md) uses these original bounds plus lowered targets for [three nulls](logs/five-three.txt) and [high levels](logs/five-top.txt). Its [interpolator](interpolation.md) replaces the original curvature calculation for four nulls on the middle interval.

**Six tests.** The [new 32-table enumeration](logs/labels.txt) checks one finite layer. The [a](logs/sharpen-a.txt), [b](logs/sharpen-b.txt) and [gate](logs/sharpen-gate.txt) runs re-use the original arithmetic kernels with changed goals. The [exact sums](logs/sharpen-audit.txt) include unchanged branches. The [loss enumeration](logs/loss-labels.txt) uses explicit lists rather than the dynamic program in [wider.py](wider.py). A separate [correlation integral](rectangles.py) checks the two-pair witness without importing its Hermite calculation. The [smooth example](smooth.md) uses the resulting lower bound.

**Seven tests.** The [new symmetric construction](seven.md) uses the earlier path bound, two identical signal functions and a correction for their joint effect. [Conditional moments](logs/seven-check.txt) reproduce both interval logs. The [Lean check](logs/seven-formal.txt) is separate from the older one-switch calculation and covers the finite price bound only.

**Compiler diagnostic.** With g++ 16.2 the generated one-row five-null triple kernel can report that `quick` and `upper` may be read before initialization. It sets `nrows=1` and assigns both active entries in the first loop. A [control build](control.py) explicitly initializes the arrays and replays the baseline, strict and stronger grouped calculations. The [control log](logs/control.txt) compares 137, 59 and 57 output lines respectively. The diagnostic also appears when building that kernel during preparation of two separated calculations. The additional control runs both separated calculations with explicit initializers in their own kernel too. Those 20 and 21 output lines also match. The original mathematical kernel is retained.

## Exploratory work

The search heuristics choose candidates. The tables can be verified without assuming the optimizer found a global optimum. In particular the [negative equicorrelation lower bound](dawn/search/null.md) needs a single admissible matrix. The signed residual prices are fixed integers. The verifier proves their sufficiency.

Supporting folders include earlier bounds and auxiliary lemmas, some of which overlap or have been superseded. Floating search histories, incomplete extensions and private comparison material are excluded. Selected scaling arguments in [night](night/README.md) and the [ordinary mean-shift notes](two-sided.md) have a different scope from the finite central theorem. The long asymptotic argument has no explicit six-test cutoff. Its analytic limiting steps warrant independent review. No claim of complete formal verification, peer acceptance or priority is attached to this release.
