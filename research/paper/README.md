# SPIN manuscript (LLNCS)

The main text defines a regional SPIN encoder with packet width $p$, then
specializes it to Scalable SPIN ($p=1$) for the asymptotic theorem and
Turbo SPIN ($p=4$) for finite RS-packet certificates and fast transposed
encoding. Accumulator SPIN and Random SPIN are supporting warm-up
constructions with analytic proofs in the supporting appendix.

Version 2 certifies, measures and applies only Turbo SPIN. Version 1 also
described a BCH--IMT instantiation (finite certificates, engineering curves,
an optimized encoder and its tables); those sections were removed from the
manuscript, and the paper's IMT generators and checks below are kept only as
history for that version.

Turbo SPIN has Lean-checked certificates at K = 2^14, 2^16, ..., 2^26 (relative
distance above 0.10, setup-failure margins above 52 bits) and a distinct finite
proof appendix; it is not covered by the Scalable SPIN asymptotic theorem.
Current measurement sources:

- Transposed encoding (`tab:turbo-performance`): SPIN 0.4.3, in-place public API,
  0.442 / 2.841 / 213.8 ms at K = 2^18 / 2^20 / 2^26. Provenance and harness in
  [the timing ledger](REGULAR_OT_PERFORMANCE.md) and `bench/`.
- Ordinary encoding, setup and memory, and the same-host comparison with BAA, EC
  and RAA (Appendix `app:implementation`): SPIN 0.4.4, `data/turbo_spin044_encoder_comparison_20261201.csv`.
- Silent OT (libOTe master `1acd63e3`, SPIN 0.4.4): regular noise 1.290 ms per
  sender batch at K = 2^18 (203 million hashed OTs/s); stationary noise about
  219 million at K = 2^15..2^17 with 5,000 bytes per batch.
  `data/libote_turbo_ot_20261201.json`; the same ledger gives the protocol.
- PCS and Flock: [the application evidence map](../artifact/APPLICATION_RESULTS.md).
  Run `python -B research/paper/build_application_tables.py --check` from the
  repository root to check their tables without benchmarking.

Unless stated otherwise, run commands from the repository root.

The asymptotic construction uses the shared Golay--BA-3 outer, the 39/4
growth constant, and the same 64-bit, 22-state uniform-mixer inner as the
larger Turbo profiles. Its 11% distance proof is in `structured_proof.tex`
and `structured_uniform_appendix.tex`.
The [reproduction guide](../artifact/REPRODUCING.md#current-scalable-spin-theorem)
gives the separate numerical replay commands and states their analytic scope.

The paper uses Springer's unmodified LLNCS 2.26 class and `splncs04.bst`,
vendored here from the [official CTAN package](https://ctan.org/pkg/llncs)
(copyright Springer, CC BY 4.0). The
[Eurocrypt 2027 submission instructions](https://eurocrypt.iacr.org/2027/papersubmission.php)
require default LLNCS fonts, margins and spacing, visible page numbers, and
anonymous submissions. No keywords are included. The text and appendices have
not been shortened to meet the length limits. The non-submission draft includes
a table of contents after the abstract; submission mode omits it. The draft
date was removed to use the conference front matter.

The September 29 Flock refresh uses the integrated compact-layout implementation:
94/351 ms for SPIN and 215/571 ms for Ligerito at 16k/65k compressions
(2.29x/1.63x throughput). The two-process measurements, proof sizes and
provenance are pinned in `data/flock_integrated_20260929.json` and imported
into `data/application_results.json`. Its `historical_flock` entry preserves
the preceding campaign. Regenerate with:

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

The version-1 BCH--IMT checks (`check_finite_integration.py`,
`check_imt_integration.py`, `build_imt_*.py`) need local generated evidence
that a clean checkout does not include. They do not check any result in the
current manuscript.

Earlier revisions were also compiled with TeX Live in WSL Ubuntu. Their old
checkout and output paths are historical; use the commands above for this tree.
The archived manuscript sources remain unchanged.
