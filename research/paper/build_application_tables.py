"""Author-side table generator; requires local measurement inputs.

Not part of the core-code artifact. Committed TeX tables build without these
inputs. This script never runs benchmarks.
"""
import argparse
import hashlib
import json
from pathlib import Path
from bolt_communication import communication_estimate
import precomputed_results

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "application_results.json"
BOLT_DATA = ROOT / "data" / "bolt_opening_projection.json"
BOLT_COMMIT_DATA = ROOT / "data" / "bolt_x86_commitment.json"
LIGERITO_DATA = ROOT / "data" / "ligerito_standalone.json"
# Turbo SPIN receipt (PCS and Flock SPIN rows); keep the Ligerito and Bolt inputs fixed.
TURBO_DATA = ROOT / "data" / "turbo_applications_20261221.json"
PATHS = {
    "encoding": "results/spin-brakedown/peach-paired/summary.json",
    "pcs": "results/spin-brakedown/peach-security/summary.json",
    "bolt": "results/bolt-one-thread/summary.json",
    "flock": "results/flock-spin/native-current-comparison/summary.json",
}


def import_results(source):
    records, receipts = {}, {}
    for key, name in PATHS.items():
        raw = (source / name).read_bytes()
        records[key] = json.loads(raw)
        receipts[key] = {"path": name, "sha256": hashlib.sha256(raw).hexdigest()}
    enc = records["encoding"]
    return {
        "source_repository": "hypercat",
        "source_revision": "015a4f8",
        "flock_revision": "2d667ca",
        "receipts": receipts,
        "encoding": {
            "method": enc["method"],
            "source_revision": enc["spin_revision"],
            "runs": {k: v for k, v in enc["runs"].items()
                     if k.startswith("fused-") or k.startswith("confirm-fused-")},
        },
        "pcs": {
            "scope": records["pcs"]["scope"],
            "budget": records["pcs"]["budget"],
            "rows": {k: records["pcs"]["stages"]["pooled_optimized"][k]
                     for k in ("k16-w2", "k18-w2")},
        },
        "bolt": records["bolt"],
        "flock": {
            log: {backend: records["flock"][log]["backends"][backend]["mean_process_medians"]
                  for backend in ("spin", "native-fast100")}
            for log in ("14", "16")
        },
    }


def import_imt(data, source):
    raw = source.read_bytes()
    result = json.loads(raw)
    assert result["verified_proofs"] == 168
    assert set(result["pcs"]["rows"]) == {"k16-w2", "k18-w2"}
    data["source_revision"] = "f98b02a"
    data["flock_revision"] = "e15d047"
    data["historical_receipts"] = data.get("historical_receipts", data["receipts"])
    data["receipts"] = {
        "imt": {"path": "results/imt-20260916/final-summary.json",
                "sha256": hashlib.sha256(raw).hexdigest(),
                "run_receipt_sha256": result["receipt_sha256"]},
        "bolt": data["historical_receipts"]["bolt"],
    }
    data["encoding"] = {"method": result["method"]["encoding_method"],
                        "source_revision": "f98b02a", "prefix": "imt",
                        "runs": result["encoding"]}
    data["pcs"].update(result["pcs"])
    data["flock"] = result["flock"]
    data["measurement_method"] = result["method"]
    return data


def import_bolt(source):
    name = "tools/standalone/opening-results/projection.json"
    raw = (source / name).read_bytes()
    projection = json.loads(raw)
    case = next(c for c in projection["cases"] if c["input_mib"] == 512)
    fields = ("input_mib", "phase_medians_ms",
              "one_opening_amortized_limit_projection_ms",
              "one_opening_non_amortized_projection_ms",
              "mulperm_leading_work_projection_ms")
    return {
        "source_repository": "bolt-rs",
        "source_revision": "9b45089",
        "receipt": {"path": name, "sha256": hashlib.sha256(raw).hexdigest()},
        **{key: projection[key] for key in
           ("label", "scope", "model", "amortization", "omitted", "proxy_scope")},
        "case": {key: case[key] for key in fields},
        "flock_cases": [
            {key: c[key] for key in
             ("input_mib", "phase_medians_ms", "commit_measured_ms",
              "two_openings", "flock")}
            for c in projection["cases"] if c["input_mib"] in (32, 128)
        ],
    }


def lf_sha256(raw):
    """Hash tracked text as stored in Git, independent of checkout line endings."""
    return hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()


def import_flock(data, source):
    raw = source.read_bytes()
    result = json.loads(raw)
    assert set(result["flock"]) == {"14", "16"}
    for log, backends in result["flock"].items():
        assert set(backends) == {"spin", "native-fast100"}
        for row in backends.values():
            assert row["compressions"] == 2**int(log)
            assert len(row["runs"]) == 2 and row["proof_bytes"] > 0
    data.setdefault("historical_flock", {
        "source_revision": data["source_revision"],
        "flock_revision": data["flock_revision"],
        "measurement_method": data["measurement_method"]["flock_method"],
        "rows": data["flock"],
    })
    data["flock"] = result["flock"]
    data["flock_provenance"] = result["provenance"]
    data["measurement_method"]["flock_method"] = result["method"]
    (ROOT / "data" / source.name).write_bytes(raw)
    data["receipts"]["flock"] = {
        "path": "data/" + source.name,
        "sha256": lf_sha256(raw),
    }
    return data


def spin_flock(data, log):
    """SPIN Flock row: the Turbo receipt when present, else the historical row."""
    if "turbo" in data:
        return data["turbo"]["flock"][log]
    return data["flock"][log]["spin"]


def spin_pcs(data):
    """SPIN standalone PCS rows as (key, label) pairs and their source."""
    if "turbo" in data:
        rows = data["turbo"]["pcs"]
        return [(rows["k16-w1"], "square"), (rows["k18-w1"], "longer rows")]
    rows = data["pcs"]["rows"]
    return [(rows["k16-w2"], "square"), (rows["k18-w2"], "longer rows")]


def flock_projection(data, case, commitment):
    log = {32: "14", 128: "16"}[case["input_mib"]]
    spin = spin_flock(data, log)
    outer = spin["total_ms"] - spin["commit_ms"] - spin["open_ms"]
    p = case["phase_medians_ms"]
    shared = (2 * p["row_evaluations"] + p["random_column_fold"]
              + 2 * p["one_sumcheck"] + p["inner_message_proxy"]
              + p["inner_syndrome_proxy"])
    assert abs(shared - case["two_openings"]["shared_amortized_limit_ms"]) < 1e-8
    total = outer + commitment + shared
    # Retain the opening calibration and refresh only Bolt commitment.
    # The surrounding Flock residual comes from the current SPIN campaign.
    return total


def render(data, bolt, ligerito, bolt_commit):
    tables = {}
    # The encoding table needs retained author-side runs; leave the committed
    # table unchanged when they are not present.
    try:
        optimized = precomputed_results.load()
    except (ValueError, FileNotFoundError):
        optimized = None
    if optimized is not None:
        rows = []
        for direction, label in (("forward", "Ordinary"), ("transpose", "Transposed")):
            values = [optimized[k, direction]['median_ms'] for k in (16, 18, 20)]
            rows.append(label + " & " + " & ".join(f"{v:.3f}" for v in values) + r" \\")
        tables["ordinary_encoding"] = rows
    rows = []
    for r, label in spin_pcs(data):
        rows.append(f"SPIN--Brakedown ({label}) & {r['commit_ms']:.0f} & "
                    f"{r['open_ms']:.0f} & {r['total_ms']:.0f} & "
                    f"{r['verify_ms']:.0f} & {r['proof_bytes']/2**20:.1f}" + r" \\")
    for key, label in (("fast100", "Fast100"), ("slim100", "Slim100")):
        r = ligerito["rows"][key]
        rows.append(f"Ligerito ({label}) & {r['commit_ms']:.0f} & "
                    f"{r['open_ms']:.0f} & {r['total_ms']:.0f} & "
                    f"{r['verify_ms']:.0f} & {r['opening_bytes']/2**20:.1f}" + r" \\")
    commitment = bolt_commit["cases"]["512"]["commit_ms"]
    opening = bolt["case"]["one_opening_amortized_limit_projection_ms"]
    total = commitment + opening
    size = communication_estimate()["estimated_mib"]
    rows.append(r"Bolt-max (amortized)$^{*}$ & "
                + f"{commitment:.0f} & ${opening:.0f}^{{*}}$ & "
                + f"${total:.0f}^{{*}}$ & --- & ${size:.1f}^{{*}}$" + r" \\")
    tables["pcs_standalone"] = rows
    case = bolt["case"]
    rows = []
    for r, label in spin_pcs(data):
        value = r["open_ms"]
        rows.append(f"SPIN--Brakedown ({label}) & Measured & {value:.0f}" + r" \\")
    for key, label in (("fast100", "Fast100"), ("slim100", "Slim100")):
        value = ligerito["rows"][key]["open_ms"]
        rows.append(f"Ligerito ({label}) & Measured & {value:.0f}" + r" \\")
    for label, key in (("amortized limit", "one_opening_amortized_limit_projection_ms"),
                       ("non-amortized", "one_opening_non_amortized_projection_ms")):
        rows.append(f"Bolt-max ({label}) & Calibrated projection & {case[key]:.0f}" + r" \\")
    tables["pcs_opening"] = rows
    rows = []
    cases = {c["input_mib"]: c for c in bolt["flock_cases"]}
    for log in ("14", "16"):
        for backend, label in (("spin", "SPIN--Brakedown"), ("native-fast100", "Ligerito")):
            r = spin_flock(data, log) if backend == "spin" else data["flock"][log][backend]
            rows.append(f"${2**int(log):,}$ & {label} & {r['total_ms']:.0f} & "
                        f"{r['verify_ms']:.0f} & {r['proof_bytes']/2**20:.1f}" + r" \\")
        case = cases[{"14": 32, "16": 128}[log]]
        rows.append(f"${2**int(log):,}$ & Bolt (projection) & "
                    f"{flock_projection(data, case, bolt_commit['cases'][str(case['input_mib'])]['commit_ms']):.0f} & --- & ---" + r" \\")
    tables["flock_comparison"] = rows
    digest = lf_sha256(DATA.read_bytes())
    turbo_digest = lf_sha256(TURBO_DATA.read_bytes()) if TURBO_DATA.is_file() else None
    bolt_digest = lf_sha256(BOLT_DATA.read_bytes())
    bolt_commit_digest = lf_sha256(BOLT_COMMIT_DATA.read_bytes())
    communication_digest = lf_sha256((ROOT / "bolt_communication.py").read_bytes())
    ligerito_digest = lf_sha256(LIGERITO_DATA.read_bytes())
    outputs = {ROOT / "tables" / (name + ".tex"):
            f"% Generated by build_application_tables.py; data SHA-256 {digest}\n"
            + (f"% Turbo SPIN receipt SHA-256 {turbo_digest}\n"
               if turbo_digest and name in ("pcs_standalone", "pcs_opening", "flock_comparison")
               else "")
            + (f"% Optimized precomputed runs SHA-256 {precomputed_results.RAW_PIN}\n"
               if name == "ordinary_encoding" else "")
            + (f"% Bolt projection SHA-256 {bolt_digest}\n"
               if name in ("pcs_standalone", "pcs_opening", "flock_comparison") else "")
            + (f"% Bolt x86 commitment SHA-256 {bolt_commit_digest}\n"
               if name in ("pcs_standalone", "flock_comparison") else "")
            + (f"% Bolt communication model LF SHA-256 {communication_digest}\n"
               if name == "pcs_standalone" else "")
            + (f"% Ligerito data SHA-256 {ligerito_digest}\n"
               if name in ("pcs_standalone", "pcs_opening") else "")
            + "\n".join(rows) + "\n\\bottomrule\n" for name, rows in tables.items()}
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Import the pinned summaries from Hypercat")
    parser.add_argument("--imt-summary", type=Path, help="Refresh SPIN and Flock from the final IMT campaign")
    parser.add_argument("--flock-summary", type=Path, help="Refresh only Flock from the integrated comparison summary")
    parser.add_argument("--bolt-source", type=Path, help="Import the pinned Bolt opening projection")
    parser.add_argument("--ligerito-source", type=Path, help="Import the standalone Ligerito summary JSON")
    parser.add_argument("--check", action="store_true", help="Check generated tables without writing")
    args = parser.parse_args()
    if not BOLT_COMMIT_DATA.is_file():
        parser.error("Missing local author input: paper/data/bolt_x86_commitment.json. "
                     "This input is outside the core-code artifact; "
                     "the committed TeX tables can be compiled without it.")
    if (args.source or args.imt_summary or args.flock_summary or args.bolt_source or args.ligerito_source) and args.check:
        parser.error("Import and --check are separate operations")
    if args.source:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(import_results(args.source), indent=2) + "\n", encoding="utf-8")
    data = json.loads(DATA.read_text(encoding="utf-8"))
    if TURBO_DATA.is_file():
        turbo = json.loads(TURBO_DATA.read_text(encoding="utf-8"))
        assert set(turbo["pcs"]) == {"k16-w1", "k18-w1"} and set(turbo["flock"]) == {"14", "16"}
        assert all(r["samples"] == 14 for r in turbo["pcs"].values())
        assert all(r["samples"] == 18 for r in turbo["flock"].values())
        assert all(r["queries"] == 2045 for r in turbo["pcs"].values())
        data["turbo"] = turbo
    if args.imt_summary:
        data = import_imt(data, args.imt_summary)
        DATA.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    if args.flock_summary:
        data = import_flock(data, args.flock_summary)
        DATA.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    if "flock_provenance" in data:
        receipt = data["receipts"]["flock"]
        raw = (ROOT / receipt["path"]).read_bytes()
        assert lf_sha256(raw) == receipt["sha256"]
        record = json.loads(raw)
        assert data["flock"] == record["flock"]
        assert data["flock_provenance"] == record["provenance"]
        assert data["measurement_method"]["flock_method"] == record["method"]
    if args.bolt_source:
        BOLT_DATA.write_text(json.dumps(import_bolt(args.bolt_source), indent=2) + "\n", encoding="utf-8")
    bolt = json.loads(BOLT_DATA.read_text(encoding="utf-8"))
    bolt_commit = json.loads(BOLT_COMMIT_DATA.read_text(encoding="utf-8"))
    assert bolt_commit["threads"] == 1 and bolt_commit["width"] == 128
    assert bolt_commit["variant"] == "bolt-max-xor-d8" and bolt_commit["hash"] == "sha256"
    assert set(bolt_commit["cases"]) == {"32", "128", "512"}
    if args.ligerito_source:
        raw = args.ligerito_source.read_bytes()
        record = json.loads(raw)
        record["source_summary_sha256"] = hashlib.sha256(raw).hexdigest()
        LIGERITO_DATA.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    ligerito = json.loads(LIGERITO_DATA.read_text(encoding="utf-8"))
    assert ligerito["input_bytes"] == 2**29
    assert all(r["trials"] == 10 for r in ligerito["rows"].values())
    case = bolt["case"]
    phases = case["phase_medians_ms"]
    expected = (phases["row_evaluations"] + phases["random_column_fold"]
                + 2 * phases["one_sumcheck"] + phases["inner_message_proxy"]
                + phases["inner_syndrome_proxy"])
    assert abs(expected - case["one_opening_amortized_limit_projection_ms"]) < 1e-8
    assert abs(expected + case["mulperm_leading_work_projection_ms"]
               - case["one_opening_non_amortized_projection_ms"]) < 1e-8
    for row in data["pcs"]["budget"]:
        a, n, t = row["e"] + 1, row["n"], row["queries"]
        assert 3 * row["e"] < row["assumed_distance"]
        assert (a * n**t + (n-a)**t * 2**128) * 2**100 <= 2**128 * n**t
    row = data["pcs"]["budget"][0]
    a, n, t = row["e"] + 1, row["n"], 2110
    assert 2 * (a * n**t + (n-a)**t * 2**128) * 2**102 < 2**128 * n**t
    for path, content in render(data, bolt, ligerito, bolt_commit).items():
        if args.check:
            assert path.read_text(encoding="utf-8") == content, f"Stale table: {path}"
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")
    print("Application tables and exact conditional parameter bounds checked.")


if __name__ == "__main__":
    main()
