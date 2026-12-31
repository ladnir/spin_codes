"""Check the v2 Turbo SPIN, Reed--Solomon and Silent OT tables without benchmarking."""

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def table(file, label):
    text = (ROOT / file).read_text(encoding="utf-8")
    body = text.split(r"\label{tab:" + label + "}", 1)[1].split(r"\bottomrule", 1)[0]
    rows = {}
    for line in body.split(r"\midrule", 1)[1].splitlines():
        if "&" in line:
            key, *cells = line.strip().removesuffix(r"\\").split("&")
            rows[key.strip()] = [cell.strip() for cell in cells]
    return rows


def samples(filename):
    with (DATA / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def power(e):
    return "$2^{" + str(e) + "}$"


def check_encoders():
    times = table("implementation.tex", "turbo-performance")
    bounds = table("turbo_spin.tex", "turbo-margins")
    deviations = []
    runs = defaultdict(list)
    for row in samples("turbo_transpose_v045.csv"):
        runs[int(row["K"])].append(row)
    assert len(times) == len(bounds) == len(runs) == 7
    for e, calls in zip(range(14, 27, 2), [2001, 2001, 1001, 301, 101, 31, 11]):
        k = 2**e
        rows = runs[k]
        assert len(rows) == 8 and all(int(r["calls"]) == calls for r in rows)
        assert len({(r["seed"], r["checksum"]) for r in rows}) == 4
        assert [r["seed"] for r in rows[:4]] == [r["seed"] for r in rows[4:][::-1]]
        values = [float(r["median_us"]) for r in rows]
        us = median(values)
        deviations.extend(abs(x / us - 1) for x in values)
        groups, distance, margin = (cell.strip("$") for cell in bounds[power(e)])
        assert int(groups) == k // 128 and int(distance) == 2 * k // 10 + 1
        places = 4 if e <= 18 else {20: 3, 22: 2, 24: 2, 26: 1}[e]
        assert times[power(e)] == [margin, f"{us / 1000:.{places}f}", f"{us * 1000 / (2*k):.2f}"], e

    assert f"{100 * max(deviations):.1f}\\%" in (ROOT / "implementation.tex").read_text(encoding="utf-8")
    app = "implementation_appendix.tex"
    paired = table(app, "ordinary-encoding")
    comparison = table(app, "transposed-comparison")
    baseline = (ROOT / "figures/transposed_comparison.tex").read_text(encoding="utf-8")
    for name, cells in comparison.items():
        if name != "Turbo SPIN":
            assert " & ".join([name, *cells]) in baseline, name
    modes = defaultdict(list)
    for row in samples("turbo_comparison_v045.csv"):
        modes[row["mode"], int(row["K"])].append(float(row["median_us"]) / 1000)
    assert len(modes) == 9 and all(len(v) == 3 for v in modes.values())
    assert comparison["Turbo SPIN"][-3:] == [
        f"{median(modes['tin', 2**e]):.3f}" for e in (16, 18, 20)]
    fresh = json.loads((DATA / "turbo_forward_v045.json").read_text(encoding="utf-8"))
    for name in ("forward.cpp", "cmp_bench.cpp", "turbo_transpose_bench.cpp", "measure045.sh"):
        source = (ROOT / "bench" / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(source).hexdigest() == fresh["sha256"][name], name
    medians = {}
    for e in (16, 18, 20, 22):
        rows = [r for r in fresh["runs"] if r["K"] == 2**e]
        assert [r["process"] for r in rows] == [1, 2, 3]
        assert len({r["fwd_checksum"] for r in rows}) == 1
        for key in ("fwd_us", "tout_us", "tin_us"):
            medians[e, key] = median(r[key] for r in rows) / 1000
    for key, label in (("fwd_us", "Forward"), ("tout_us", "Transpose, separate"),
                       ("tin_us", "Transpose, in place")):
        assert paired[label] == [f"{medians[e, key]:.3f}" for e in (16, 18, 20, 22)], label

    rs = json.loads((DATA / "forward_rs_k20.json").read_text(encoding="utf-8"))
    assert rs["n"] == 2 * rs["k"] == 2**21 and rs["record_bits"] == 128
    cases = rs["reed_solomon"]["cases"]
    for case in cases.values():
        assert abs(mean(r["median_ms"] for r in case["processes"]) - case["mean_of_medians_ms"]) < 1e-6
    forward = table("implementation.tex", "forward-rs")
    fast = medians[20, "fwd_us"]
    ordinary = cases["ordinary_produced"]["mean_of_medians_ms"]
    assert forward["Turbo SPIN"][0] == f"{fast:.3f}"
    assert forward["Full-length RS"][0] == f"{ordinary:.2f}"
    assert f"{ordinary / fast:.2f}" in (ROOT / "implementation.tex").read_text(encoding="utf-8")
    for name, distance in (("Turbo SPIN", rs["n"] // 10 + 1),
                           ("Full-length RS", rs["n"] - rs["k"] + 1)):
        count = f"{distance:,}".replace(",", "{,}")
        assert forward[name][1] == "$" + count + "$", name


def check_ot():
    data = json.loads((DATA / "libote_turbo_ot_v045.json").read_text(encoding="utf-8"))
    records = data["results"]
    deviations = []
    for key, record in records.items():
        totals = record["process_totals_ms"]
        ms = record["median_of_process_medians"]["total_ms"]
        assert len(totals) == 3 and median(totals) == ms, key
        deviations.extend(abs(t / ms - 1) for t in totals)
    assert max(deviations) <= 0.030
    assert r"3.0\%" in (ROOT / "applications_appendix.tex").read_text(encoding="utf-8")

    def run(config, phase="total_ms", party="sender", digits=3):
        x = records[config + "/" + party]["median_of_process_medians"][phase]
        return f"{x:.{digits}f}"

    app = "applications_appendix.tex"
    sizes = table(app, "spin-ot-sizes")
    wire = data["wire_bytes_per_batch"]
    for e in (13, 14, 15, 16, 17, 18, 20):
        rates = [run(f"{m}_nt_{e}", "million_ot_per_s", digits=1) for m in ("reg", "sta")]
        counts = [f"{wire[m][str(e)]:,}".replace(",", "{,}") for m in ("regular", "stationary")]
        assert sizes[power(e)] == rates + counts, e
    paired = table(app, "spin-ot")
    for e in (18, 20):
        assert paired["$K=" + power(e)[1:]] == [run(f"reg_nt_paired_{e}", party=p) for p in ("sender", "receiver")]
    for label, configs, phases in [
        ("spin-regular-current", ["reg_nt_18", "reg_nt_20"],
         ["expansion_ms", "compress_ms", "hash_ms", "total_ms", "million_ot_per_s"]),
        ("spin-stationary-ot", ["sta_cached_18", "sta_nt_18"],
         ["leaves_ms", "compress_refresh_ms", "hash_ms", "total_ms"]),
    ]:
        rows = table(app, label)
        for row, phase in zip(rows.values(), phases, strict=True):
            assert row == [run(c, phase, digits=1 if phase == "million_ot_per_s" else 3)
                           for c in configs], (label, phase, row)


def check_followups():
    """Check the earlier controls independently of the pinned campaign."""
    def receipt(name):
        return json.loads((DATA / (name + "_20261221.json")).read_text(encoding="utf-8"))

    old = receipt("libote_turbo_ot")
    new = receipt("libote_turbo_ot_pr")
    assert new["check_digests"] == old["check_digests"]
    assert new["results"].keys() == old["results"].keys()
    for key, record in new["results"].items():
        samples = record["process_totals_ms"]
        assert len(samples) == 3 and record["K"] == old["results"][key]["K"]
        assert median(samples) == record["median_of_process_medians"]["total_ms"]

    followup = receipt("turbo_pcs_stream")
    summary = receipt("turbo_stream")["pcs"]
    original = receipt("turbo_applications")["pcs"]
    assert followup["pcs"].keys() == original.keys()
    for key, record in followup["pcs"].items():
        source = summary[record["case"]]["stream_inner"]
        assert record["proof_bytes"] == original[key]["proof_bytes"] == source["proof_bytes"]
        assert record["checksum"] == source["checksum"]
        samples = followup["samples"][key]
        assert samples["elapsed_ns"] == source["elapsed_ns"]
        assert samples["encoding_ns"] == source["encoding_ns"]
        for field, values in samples.items():
            assert len(values) == record["samples"] == source["verified"] == 14
            name = "total" if field == "elapsed_ns" else field.removesuffix("_ns")
            assert median(values) / 1e6 == record[name + "_ms"]
        assert samples["elapsed_ns"] == [a + b for a, b in
            zip(samples["commit_ns"], samples["open_ns"], strict=True)]


def check_snapshot():
    def receipt(name):
        return json.loads((DATA / (name + "_v045.json")).read_text(encoding="utf-8"))

    controls = receipt("turbo_pcs_controls")
    pin = receipt("turbo_forward")["spin_snapshot_sha256"]
    assert len(bytes.fromhex(pin)) == 32 and controls["spin_snapshot_sha256"] == pin
    ot = receipt("libote_turbo_ot")
    old_ot = json.loads((DATA / "libote_turbo_ot_pr_20261221.json").read_text(encoding="utf-8"))
    assert ot["results"] == old_ot["results"] and ot["check_digests"] == old_ot["check_digests"]
    assert ot["sources"]["spin"] == receipt("turbo_forward")["spin_commit"]
    assert ot["sources"]["spin"] == receipt("turbo_applications")["sources"]["spin_codes"]
    assert controls["binary_sha256"] == receipt("turbo_applications")["sources"]["pcs_binary_sha256"]
    wire = (ROOT / "bench/wire.py").read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(wire).hexdigest() == ot["sources"]["wire_probe_sha256"]
    for name in ("libote_turbo_ot", "turbo_applications"):
        assert receipt(name)["sources"]["spin_snapshot_sha256"] == pin
    patch = (ROOT / "bench/pcs_fresh.patch").read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(patch).hexdigest() == controls["patch_sha256"]
    prose = (ROOT / "pcs.tex").read_text(encoding="utf-8")
    for shape, profile in (("square", "k16-w1"), ("rect", "k18-w1")):
        rows = [controls["cases"][f"{shape}-{policy}"] for policy in ("streaming", "cached", "fresh")]
        assert len({r["checksum"] for r in rows}) == 1
        assert {r["proof_bytes"] for r in rows} == {receipt("turbo_applications")["pcs"][profile]["proof_bytes"]}
        t = [f"${r['elapsed_ms']:.0f}$" for r in rows]
        assert f"{t[0]}, {t[1]} and {t[2]}" in prose



def check_local_pairs():
    """Each sample times both endpoints together, including local handoff."""
    rows = samples("local_ot_pairs_v045.csv")
    assert len(rows) == 96
    groups = defaultdict(list)
    for row in rows:
        assert len(bytes.fromhex(row["raw_sha256"])) == 32
        groups[row["noise"], row["code"], int(row["k"]), row["build"]].append(row)
    results = table("applications_appendix.tex", "local-ot-pairs")
    labels = {"ba8": r"BA-3 ($\sigma=8$)", "ba32": r"BA-3 ($\sigma=32$)",
              "rm": "Chosen-block RM", "spin": "SPIN"}
    for mode in ("regular", "stationary"):
        for code, label in labels.items():
            expected = []
            for e in (18, 20):
                for build in ("old", "current"):
                    records = groups[mode, code, 2**e, build]
                    assert sorted(int(r["process"]) for r in records) == [1, 2, 3]
                    ms = median(int(r["total_ns"]) for r in records) / 1e6
                    expected.append(f"{ms:.2f}")
            assert results[mode.title() + ", " + label] == expected
    for e in (18, 20):
        geometry = ("n", "partitions", "leaves", "base_ot", "sent", "returned")
        assert len({tuple(row[k] for k in geometry) for row in rows
                    if row["noise"] == "regular" and row["code"] in ("ba8", "ba32", "spin")
                    and row["build"] == "current" and int(row["k"]) == 2**e}) == 1

    def ms(e, code, build="current", field="total_ns"):
        return median(int(r[field]) for r in groups["regular", code, 2**e, build]) / 1e6

    intro = (ROOT / "introduction.tex").read_text(encoding="utf-8")
    abstract = (ROOT / "abstract.tex").read_text(encoding="utf-8")
    appendix = " ".join((ROOT / "applications_appendix.tex").read_text(encoding="utf-8").split())
    apps = (ROOT / "applications.tex").read_text(encoding="utf-8")
    sender = json.loads((DATA / "libote_turbo_ot_v045.json").read_text(encoding="utf-8"))["results"]
    for e in (18, 20):
        record = sender[f"reg_nt_{e}/sender"]["median_of_process_medians"]
        sender_rate = f"${record['million_ot_per_s']:.0f}$"
        joint_rate = f"${2**e / (1000 * ms(e, 'spin')):.1f}$"
        assert all(sender_rate in text and joint_rate in text for text in (intro, apps))
        assert f"${ms(e, 'spin'):.2f}" + r"$\,ms" in apps
        if e == 18:
            assert sender_rate in abstract
        best = min(ms(e, code) for code in ("ba8", "ba32", "rm"))
        assert best == ms(e, "ba8")
        assert f"${best / ms(e, 'spin'):.2f}" + r"\times$" in intro
    speedup = f"${ms(20, 'ba8') / ms(20, 'spin'):.2f}"
    assert any(speedup + suffix in abstract for suffix in (r"\times$", "$ times"))
    assert f"${ms(20, 'spin'):.2f}" + r"$\,ms" in abstract
    for field in ("total_ns", "hash_ns"):
        before, after = (ms(20, "ba8", b, field) for b in ("old", "current"))
        assert f"from ${before:.2f}$ to ${after:.2f}" + r"$\,ms" in appendix
    for name, digest in [("compare.cpp", "d71a6959b27e4013499380dd50fea12bc9746ca7a4fe995f1ced57a2c2cd0389"),
                         ("link.py", "ede41b454770359deb13af773763f648d3871bed24f3656ed1bfb056b345e78d"),
                         ("measure.sh", "79b6fc73dc56ab290367bf3b3b1573aade9a91d09b7cd29c609c90b9351e165f")]:
        source = (ROOT / "bench/local_ot_pairs" / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(source).hexdigest() == digest, name


def check_application_claims():
    """Recompute headline numbers and the sequential proof-transfer comparison."""
    def data(name):
        return json.loads((DATA / name).read_text(encoding="utf-8"))

    def prose(name):
        return " ".join((ROOT / name).read_text(encoding="utf-8").split())

    spin = data("turbo_applications_v045.json")
    baseline = data("application_results.json")["flock"]
    square = spin["pcs"]["k16-w1"]
    fast = data("ligerito_standalone.json")["rows"]["fast100"]
    apps = prose("applications.tex")
    appendix = prose("flock.tex")
    assert f"${fast['total_ms'] / square['total_ms']:.1f}$ times as long" in apps
    opening_gap = fast["open_ms"] - square["open_ms"]
    prover_gap = fast["total_ms"] - square["total_ms"]
    assert f"${100 * opening_gap / prover_gap:.0f}" + r"\%$" in apps
    ratios = []
    for log in ("14", "16"):
        reference = baseline[log]["native-fast100"]
        measured = spin["flock"][log]
        ratio = reference["total_ms"] / measured["total_ms"]
        ratios.append(f"${ratio:.2f}")
        for text in (apps, appendix):
            assert ratios[-1] + r"\times$" in text
    ratio_range = ratios[1] + "$--" + ratios[0]
    for file in ("abstract.tex", "introduction.tex"):
        text = prose(file)
        assert any(form in text for form in (
            ratio_range + r"\times$", "by a factor of " + ratio_range + "$"
        )), file
        assert f"${square['total_ms']:.0f}" + r"$\,ms" in text

    large = spin["flock"]["16"]
    other = baseline["16"]["native-fast100"]
    prover_saving = other["total_ms"] - large["total_ms"]
    assert f"${prover_saving:.1f}" + r"$\,ms" in apps
    saving = prover_saving - (large["verify_ms"] - other["verify_ms"])
    extra_bits = 8 * (large["proof_bytes"] - other["proof_bytes"])
    for number, unit in ((extra_bits / (1000 * saving), "Mbit/s"),
                         (saving - extra_bits / 1e6, "ms"),
                         (extra_bits / 1e5 - saving, "ms")):
        assert f"${number:.0f}" + r"$\," + unit in appendix


if __name__ == "__main__":
    check_snapshot()
    check_application_claims()
    check_followups()
    check_encoders()
    check_ot()
    check_local_pairs()
    print("Turbo, Reed--Solomon and application tables agree with the saved measurements.")
