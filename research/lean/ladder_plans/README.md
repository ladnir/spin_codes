# Replay the Turbo SPIN distance certificates

Start in `research/lean` in a fresh checkout. The exponent e selects K = 2^e.
The seven plans use the same 22-bit state map. Each plan supplies
the geometry and one- and two-group parameters in `config.json` and
the remaining occupation ranges in `tail_plan.json`.

## Generate one endpoint

Use Python 3.11 or newer with NumPy and python-flint. The smallest
example was generated with Python 3.14, NumPy 2.4.4 and python-flint 0.9.0.

```sh
python -m pip install numpy python-flint
python -B scripts/replay_turbo22.py 14
```

The script reads [Map22.lean](../SpinCodes/UniformMixer/Map22.lean),
checks the map digest, and enumerates the packet profiles and one- and
two-packet inputs. It copies the selected plans to `.lake/turbo/ladder/g14/`
and runs the producers without repeating the parameter search. It checks
the shell counts by a second counting method, verifies that the ranges
partition occupations 3 through K/128, and compares the generated theorem
name and margin with the table below.

The generated Lean sources live under `SpinCodes/Turbo/Generated/` and
in the ignored per-tilt modules in `SpinCodes/Turbo/`. Intermediate data
live under `.lake/turbo/`. Retain these together when resuming. To replay
changed generators or plans, use a fresh checkout so old cached numerical
results cannot enter the new run. Run one exponent at a time.

## Check the theorem

Install Lean through elan. Use the toolchain and mathlib revision pinned
in this directory. Fetch the mathlib cache once, then build the specific
endpoint. For example, from the same directory run

```sh
lake exe cache get
lake build +SpinCodes.Turbo.Generated.G14.Endpoint
```

The Python producers are untrusted. Only the Lean build checks the proof.
Inspect the final `#print axioms` output for `Spin.Turbo.G14Final.g14_endpoint`.
The recorded builds use only `propext`, `Classical.choice`, and `Quot.sound`.
For another size replace 14 in both commands and in the theorem name.
A bare `lake build` selects the historical default target.

| e | Cutoff floor(2K/10) | Certified margin in bits |
|---:|---:|---:|
| 14 | 3276 | 64.25152 |
| 16 | 13107 | 62.34042 |
| 18 | 52428 | 60.36266 |
| 20 | 209715 | 58.36785 |
| 22 | 838860 | 56.3691 |
| 24 | 3355443 | 54.36978 |
| 26 | 13421772 | 52.32161 |

## Large builds

The generated source alone reaches several hundred MB per length.
Use a high-memory machine and limit concurrent Lean jobs. The historical
builds used a 14,000 MB per-process limit for most modules. The largest
G26 modules used a 60,000 MB limit. See the
[build record](../REVISED_SPIN_PROOF_PLAN.md#L3746) for the exact settings.

Some large integer checks require larger kernel numeral limits. These
Bash examples scope each override to the affected module build. Run the
corresponding Python generation command first and build the endpoint
after these modules. Allow sufficient memory for the large G26 checks.

```sh
# G24
LEAN_NAT_MAX_SIZE=1073741824 lake build +SpinCodes.Turbo.Generated.G24Tail.TailP15MQ0

# G26
LEAN_NAT_MAX_SIZE=4294967296 lake build +SpinCodes.Turbo.Generated.G26Tail.TailP18MQ0
LEAN_NAT_MAX_SIZE=17179869184 lake build +SpinCodes.Turbo.Generated.G26Tail.TailP19MQ0
LEAN_NAT_MAX_SIZE=17179869184 lake build +SpinCodes.Turbo.Generated.G26Tail.TailP20MQ0
LEAN_NAT_MAX_SIZE=4294967296 lake build +SpinCodes.Turbo.Generated.G26Tail.TailP21MQ0
```
