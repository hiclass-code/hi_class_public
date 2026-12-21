# hi_class: Horndeski in the Cosmic Linear Anisotropy Solving System

<!-- ![hi_class logo](docs/hi_class_logo.gif) -->
<!-- <img src="docs/hi_class_logo.gif" alt="hi_class logo" width="140" align="right"> -->
<!-- <img src="docs/hi_class_logo.gif" alt="hi_class logo" width="140"> -->

hi_class extends the CLASS Boltzmann code to cover Horndeski and related scalar-tensor models of dark energy and modified gravity.

hi_class v3.4.5.1 is based on CLASS v3.4.5 and retains its standard functionality, input parameters and outputs, with additional support for modified gravity.

CLASS is developed by Julien Lesgourgues, Thomas Tram and Nils Schoeneberg, with contributions from many others. Upstream CLASS is distributed under LGPL-3.0-or-later.

- Website: https://hiclass-code.net
- Documentation: https://github.com/hiclass-code/hi_class_public/wiki
- CLASS website: https://class-code.net

## hi_class authors

- Emilio Bellini
- Ignacy Sawicki
- Miguel Zumalacarregui

## Installation

### From PyPI

```bash
python -m pip install hiclassy
```

This installs the Python wrapper and builds the C core. You need Python 3.9 or newer, `make`, and C and C++ compilers (e.g. `gcc` and `g++`). Pip installs the Python dependencies and compiles the source package locally.

### From source

```bash
git clone https://github.com/hiclass-code/hi_class_public.git
cd hi_class_public
```

To build the C executable only:

```bash
make -j class
```

To build and install the Python wrapper only:

```bash
python -m pip install .
```

To build both:

```bash
make -j
```

If the build selects the wrong compilers, set `CC` and `CXX` explicitly. For example, with GCC 14 installed, use `CC=gcc-14 CXX=g++-14 make -j class` or `CC=gcc-14 CXX=g++-14 python -m pip install .`.

## Quick start

Use the Python interface:

```python
from hiclassy import HiClass

cosmo = HiClass()
cosmo.set({"output": "mPk"})
cosmo.compute()
print(cosmo.get_pk_all(0.1, 0., pk_output="linear"))  # k in 1/Mpc, P in Mpc³
cosmo.struct_cleanup()
```

The default build combines generated CLASS bindings with the Python `HiClass` interface. To adapt a CLASS script, replace `from classy import Class` with `from hiclassy import HiClass` and construct `HiClass()`. See the [Python wrapper guide](https://github.com/hiclass-code/hi_class_public/wiki/Python-wrapper) for modified gravity methods.

To run the standalone executable from the repository root, choose one input file per run.

```bash
mkdir -p output
./class hi_class.ini
./class gravity_models/galileon_5.ini
```

For scalar modified gravity, use a flat background and synchronous gauge. Full dynamics is the default (`method_qs_smg = fully_dynamic`). If you select `automatic` for a beyond-Horndeski model with nonzero α_H, compare the observables you need against full dynamics, especially the Weyl potential.

### Input files and precision settings

Start with `default.ini` for a short example of common CLASS parameters. Use `explanatory.ini` as a reference for standard CLASS inputs and `hi_class.ini` for modified gravity parameters. The `gravity_models/` directory contains examples for individual models.

You can pass a separate precision file alongside your input file. For example, run

```bash
./class default.ini cl_permille.pre
```

For unlensed TT at 2 ≤ ℓ ≤ 150, try `low_ell_TT.pre`. Define each precision key only once across the two files. For example, remove `perturbations_sampling_stepsize` from a copy of `hi_class.ini` before using that copy with this precision file.

## Citing hi_class

If you use hi_class, please cite:

- M. Zumalacarregui, E. Bellini, I. Sawicki, J. Lesgourgues, P. Ferreira, "hi_class: Horndeski in the Cosmic Linear Anisotropy Solving System", JCAP 1708 (2017) no.08, 019, https://arxiv.org/abs/1605.06102
- E. Bellini, I. Sawicki, M. Zumalacarregui, "hi_class: Background Evolution, Initial Conditions and Approximation Schemes", https://arxiv.org/abs/1909.01828

Please also cite CLASS II (Approximation schemes) and any other CLASS papers relevant to your work.

- CLASS I: Overview, http://arxiv.org/abs/1104.2932
- CLASS II: Approximation schemes, http://arxiv.org/abs/1104.2933

## Plotting utilities

The package includes the Class Plotting Utility `CPU.py` for plotting Cl's, P(k), and related outputs, including model comparisons. Run:

```bash
python CPU.py --help
```

A MATLAB helper is available in `plot_CLASS_output.m`.

## Development

We recommend developing from the GitHub repository:

https://github.com/hiclass-code/hi_class_public

For hi_class-specific updates, see this repository and the `gravity_models/` examples.

### Compare numerical results across revisions

Run from the repository root with Python 3, NumPy, Git, tar and the usual
CLASS build tools. Both builds run in temporary directories. The current
side includes local edits and non-ignored new files. No checkout is required.

```bash
# Compare against the previous commit (first parent after a merge)
python3 scripts/compare_versions.py

# Compare uncommitted changes against the last commit
python3 scripts/compare_versions.py HEAD

# Select a commit, tag or branch and specific inputs
python3 scripts/compare_versions.py master --models galileon_3 brans_dicke
```

#### While merging master into a feature branch

After resolving and staging conflicts, **before committing the merge**,
`HEAD` still points to the feature branch tip and `MERGE_HEAD` identifies
the incoming master commit. The script defaults to `HEAD^1`, which at
this stage is one commit earlier than the feature branch tip.

```bash
# Check all current examples against the pre-merge feature branch
python3 scripts/compare_versions.py HEAD --all --full

# Check the DHOST-only example against the pre-merge DHOST branch
python3 scripts/compare_versions.py HEAD --full --models minimal_dhost

# Check master's examples against incoming master, excluding branch-only models
python3 scripts/compare_versions.py MERGE_HEAD --full --models $(git ls-tree -r --name-only MERGE_HEAD gravity_models | grep '\.ini$')
```

**Once the two-parent merge commit is HEAD**, Git removes `MERGE_HEAD`.
Use the first parent for the pre-merge feature branch and the second
parent for incoming master.

```bash
python3 scripts/compare_versions.py HEAD^1 --all --full
python3 scripts/compare_versions.py HEAD^2 --full --models $(git ls-tree -r --name-only HEAD^2 gravity_models | grep '\.ini$')

# Alternatively, select branch-specific examples
python3 scripts/compare_versions.py HEAD^1 --models gravity_models/mgclass_*.ini
python3 scripts/compare_versions.py HEAD^1 --models minimal_dhost --keep
```

The default set covers Brans–Dicke, cubic Galileon, quartic Galileon with
massive neutrinos, tracker quintessence and `propto_omega_bh`. Both binaries
use the **current** input files. Choose models supported by both revisions.
The script standardizes output settings to compare the level-3 background,
matter power at z = 0 up to k = 0.1/Mpc, and TT through ell = 100.
`--full` raises the limits to 10/Mpc and ell = 2500 and adds polarization
and lensing. Additional tables such as cold matter plus baryon power are
also checked. Use self-contained input files as each run has a fresh directory.

The summary table shows maximum fractional differences per output file and
the column responsible for each background or angular-spectrum maximum.
An asterisk marks a file outside tolerance. Parenthesized notes describe
column changes relative to the reference. The script compares shared
columns by name, matching duplicate labels by occurrence. Renaming a column
counts as removing one and adding another. A table needs a shared coordinate
and at least one shared data column.

For each background data column, the script ignores a pair when both
magnitudes are below `--background-floor` (default `1e-20`) in the units
printed by CLASS. Set `--background-floor 0` to disable
this filter. Grids, spectra and non-finite checks are unaffected.

By default other shared values must agree exactly at the precision written by CLASS.
Use e.g. `--rtol 1e-6 --atol 1e-12` to allow `atol + rtol * scale` per value.
The scale is the absolute reference value, except for TE, Tφ and Eφ, which
use the geometric mean of the corresponding reference auto-spectra when
available. A change from zero with zero scale is reported as `inf`, even
when covered by the absolute tolerance.

Use `--grid-rtol 1e-8` to allow small fractional shifts in continuous
coordinates when comparing corresponding rows. The default is exact grid
matching. Multipoles must always match exactly. No interpolation is applied.
A nonzero exit status indicates an out-of-tolerance result, invalid or
missing data, or a build or run failure. `REF ERR` and `CUR ERR` identify
which binary failed to produce the required outputs.
Use `--keep` to retain the builds, inputs, logs and outputs for inspection.

## Weyl power and growth conventions

Write `W = (phi + psi)/2` and `Q_W(k,z) = k**4 P_W(k,z)`.
HiClass returns `Q_W` in `1/Mpc`, with k in `1/Mpc`. It is the power
spectrum of `k**2 W`, not the dimensionless power per logarithmic interval.

The clients `emu_like` and `hi_fast` accept q in `h/Mpc` and retain the
historical numerical normalization `S_W(q,z) = h**3 Q_W(h*q,z)` for
compatibility with existing datasets. This is not matter power in
`(Mpc/h)**3`; new `emu_like` Weyl headers label it `h^3/Mpc`.
Ratio targets additionally divide by their stored reference spectrum.

For every species, `f = (1/2) d ln P / d ln a = -(1+z)/(2P) dP/dz`.
For Weyl, P denotes the rescaled Weyl power; its growth can be negative.
Both clients differentiate HiClass power with second-order differences and
`dz = 1e-3`. They use a forward stencil near z=0. `emu_like` also uses a
backward stencil at the native upper time boundary; `hi_fast` reserves
coverage for its upper stencil. The fixed h normalization cancels in f.

Weyl requires a HiClass build exposing `pk_weyl`, `pk_weyl_lin`,
`get_pk_weyl`, and `get_pk_weyl_lin`. Both clients request `wPk`
automatically. `emu_like` follows the configured nonlinear setting and
rejects nonlinear Weyl requests; `hi_fast` explicitly uses linear power.
The unchanged `get_Weyl_pk_and_k_and_z` remains a comparison accessor, not
the source of client-side extrapolation.

Below the native k_min, the leading-order prescription is
`Q_W(k,z) = (k/k_min)**n_s Q_W(k_min,z)`. It assumes a k-independent Weyl
source at leading order and a single adiabatic analytic primordial power
law with `alpha_s = beta_s = 0`. Other primordial setups remain usable
within the native grid but are rejected below k_min. There is no high-k
or redshift extrapolation, and k must be strictly positive. Agreement
between implementations does not by itself establish this asymptotic
approximation's accuracy for every modified-gravity model.

Regenerating datasets updates targets and reference tables; existing
trained emulator weights are not changed by these code updates.

## Support

For support, please open an issue in the repository or refer to the [wiki](https://github.com/hiclass-code/hi_class_public/wiki).
