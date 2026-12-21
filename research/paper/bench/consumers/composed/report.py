"""Check output digests and summarize paired wall times in milliseconds."""
from pathlib import Path
from statistics import median
import sys


def main(root):
    refs = root / "inputs"
    if not (refs / "1048576-ref.txt").exists():
        refs = root.parent / "epoch/checks"
    audits = list((root / "audit").glob("*.log"))
    assert len(audits) == 42
    for log in audits:
        k = log.name.split("-")[0]
        lines = log.read_text().splitlines()
        values = [line for line in lines if line.startswith("audit ")]
        assert lines[-1] == "verified" and len(values) == 8
        assert values == (refs / f"{k}-ref.txt").read_text().splitlines(), log

    results = {}
    for log in sorted((root / "confirm").glob("*.log")):
        k, delay, mode, tx, rx, msg, out, run = log.stem.split("-")
        lines = log.read_text().splitlines()
        times = [float(row.split()[1]) for row in lines if row.startswith("wall ")]
        assert lines[-1] == "verified"
        assert len(times) == (31 if int(k) == 2**20 else 21), log
        group = results.setdefault((int(k), int(delay)), {}).setdefault(mode, [])
        assert int(run) == len(group) + 1
        group.append(median(times))

    modes = ["prior", "prototype", "asm", "cpp"]
    assert len(results) == 7
    print("K RTT_us", *modes)
    for (k, delay), cases in sorted(results.items()):
        assert set(cases) == set(modes) and all(len(v) == 4 for v in cases.values())
        print(k, delay, *(f"{median(cases[m]):.3f}" for m in modes))


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "."))

