# SPIN manuscript (LLNCS)

The main text defines a regional SPIN encoder with packet width $p$, then
specializes it to Scalable SPIN ($p=1$) for the asymptotic theorem and
Turbo SPIN ($p=4$) for finite RS-packet certificates and fast transposed
encoding.
The [Turbo replay guide](../lean/ladder_plans/README.md) covers all seven
certified message lengths from 2^14 to 2^26 in steps of two exponents.

## Version 2 measurements

[Turbo performance and reproduction notes](TURBO_PERFORMANCE.md) describe
the SPIN 0.4.5 measurements on Peach. The [encoder](data/turbo_forward_v045.json),
[Silent OT](data/libote_turbo_ot_v045.json), [PCS and Flock](data/turbo_applications_v045.json)
runs use one SPIN snapshot. The [store-policy controls](data/turbo_pcs_controls_v045.json)
use the same executable as the main PCS run. The [joint OT comparison](data/local_ot_pairs_v045.csv)
also includes a November libOTe build with an earlier SPIN encoder.
The September Ligerito rows are retained.

From the repository root, check the manuscript tables without running a benchmark.

```sh
python -B research/paper/check_turbo_measurements.py
python -B research/paper/build_application_tables.py --check
```

The [RS measurements](data/forward_rs_k20.json) use the same Ryzen 9 7950X
as the SPIN 0.4.5 forward run. Both expand 16 MiB to 32 MiB. Full-length
RS takes 16.62 ms against 2.041 ms for Turbo. The ordinary RS figure
averages two process medians of 51 calls. The prefix API rows check
sensitivity to the input policy. The JSON preserves receipt hashes and
the historical November Turbo result. The original RS binaries and raw
runs are outside this checkout.

The [application evidence map](../artifact/APPLICATION_RESULTS.md) describes
the remaining inputs to the PCS and Flock tables.
The generator hashes tracked JSON and Python inputs with LF line endings,
including the local Flock receipt. Digests of external raw measurements
retain the original file bytes.

The asymptotic construction uses the shared Golay--BA-3 outer, the 39/4
growth constant, and the same 64-bit, 22-bit-state uniform-mixer inner as
Turbo. Its 11% distance proof is in `structured_proof.tex`
and `structured_uniform_appendix.tex`. The earlier IMT asymptotic argument
remains in `structured_imt_appendix.tex` as uncompiled research history.
The [reproduction guide](../artifact/REPRODUCING.md#current-scalable-spin-theorem)
gives the separate numerical replay commands and states their analytic scope.

## Earlier BCH–IMT material

Version 2 retains one historical quarter-rate comparison in the implementation
appendix. The [performance ledger](PRECOMPUTED_PERFORMANCE.md), finite
BCH–IMT appendices, figure generators and old OT reports document earlier
experiments. The main PDF no longer inputs those appendices. The legacy
evidence tests need the author-side receipts and pinned dependencies, including
the IMT parameter grid. A clean checkout does not include these files.

## Typesetting

The paper uses Springer's unmodified LLNCS 2.26 class and `splncs04.bst`,
vendored here from the [official CTAN package](https://ctan.org/pkg/llncs)
(copyright Springer, CC BY 4.0). The
[Eurocrypt 2027 submission instructions](https://eurocrypt.iacr.org/2027/papersubmission.php)
require default LLNCS fonts, margins and spacing, visible page numbers, and
anonymous submissions. No keywords are included. The text and appendices have
not been shortened to meet the length limits. The non-submission draft includes
a table of contents after the abstract; submission mode omits it. The draft
date was removed to use the conference front matter.

The historical September 29 Flock measurements used the compact-layout implementation:
94/351 ms for SPIN and 215/571 ms for Ligerito at 16k/65k compressions
(2.29x/1.63x throughput). The two-process measurements, proof sizes and
provenance are pinned in `data/flock_integrated_20260929.json` and imported
into `data/application_results.json`. Its `historical_flock` entry preserves
the preceding campaign. The current table retains the September Ligerito
rows and replaces the SPIN rows with the December Turbo measurements.
To reimport the September data, run:

```powershell
python -B research/paper/build_application_tables.py --flock-summary research/paper/data/flock_integrated_20260929.json
```

The blog builder reads the same application data. The Bolt--Flock projection
uses the updated surrounding-prover residual while retaining its original
commitment measurements and opening calibration.

## Compile the paper

TeX Live 2026 is installed natively on this Windows machine. From PowerShell:

```powershell
Set-Location research/paper
latexmk -pdf -interaction=nonstopmode -halt-on-error '-outdir=../../output/pdf' '-jobname=spin_codes_draft' main.tex
```

This builds the author version for ePrint. To build the anonymous version from
that same directory, use:

```powershell
latexmk -pdf -interaction=nonstopmode -halt-on-error '-outdir=../../output/pdf' '-jobname=spin_codes_submission' submission.tex
```

For another checkout or Linux, start at the repository root and run:

```sh
cd research/paper
latexmk -pdf -interaction=nonstopmode -halt-on-error '-outdir=../../output/pdf' '-jobname=spin_codes_draft' main.tex
```

Both builds write to the repository's `output/pdf/` directory. Quote the complete
`-outdir=...` and `-jobname=...` arguments in PowerShell. LaTeX dependencies are
BibTeX, latexmk, PGFPlots, and placeins; building the paper does not require the
numerical evidence. Repeating the command rebuilds changed inputs as needed.

`main.tex` defaults to `\submissionfalse`, showing authors, affiliations,
repository links, the repository citation, and the contents list.
`submission.tex` selects anonymous mode without editing that default. It clears
PDF author metadata and suppresses identifying repository links and the citation.
Prior papers remain cited in the third person.

Return to the repository root before running the checks below:

```sh
cd ../..
```

## Reproduction checks

Start at the repository's [artifact guide](../artifact/README.md) for the
one-command checks and [paper-to-code map](../artifact/PAPER_MAP.md).
The historical wrapper `python -B research/artifact/reproduce.py paper` first
checks retained evidence, then builds under `research/output/pdf/`. It requires
local research inputs. Use the direct build above for the ePrint PDF under
`output/pdf/`; that build has no numerical-evidence dependency.

The earlier [revision plan](REVISION_PLAN.md) is historical; it predates
the Scalable SPIN and Turbo SPIN presentation. The root-level restructure
plan is also historical.

The pre-restart root-level TeX draft is preserved in
`../old/paper_draft_pre_spin_2026-08-31/`. Its `ARCHIVE_MANIFEST.md` records
the moved files, byte lengths, and SHA-256 hashes.

### Historical BCH–IMT checks

The checks below apply to the previous manuscript and require local evidence.
Check finite integration from the repository root.

```text
python -B research/paper/check_finite_integration.py
```

Reproduce or check the IMT Q1 slices and matched certificate curve from the retained
pinned Q1 grid and full-certificate receipts (no grid search or numerical proof replay):

```text
python -B research/paper/build_imt_parameter_figures.py
python -B research/paper/build_imt_parameter_figures.py --check
```

The generator authenticates both the no-constant state grid (130 geometries)
and the adaptive-length grid (110 cells), with their replay receipts and maps,
then writes native PGFPlots
inputs under `research/paper/figures/`. Each input records the Q1 producer's SHA-256.
The selected BCH-256 plot compares Q1 with the full certificate for the exact
same maps at five lengths. It does not certify the different smaller-outer
diagnostic maps. See the [reproduction guide](../artifact/REPRODUCING.md) for
the evidence-package boundary and separate replay instructions.

Earlier revisions were also compiled with TeX Live in WSL Ubuntu. Their old
checkout and output paths are historical; use the commands above for this tree.
The archived manuscript sources remain unchanged.
