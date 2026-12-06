#!/usr/bin/env python3
"""Fail-closed aggregation for three independent Mn event replicas.

The parser emits atom-event rows, but all uncertainty estimates here use the
replica as the independent statistical unit.  The implementation is standard
library only and is intended to run under the server's Python 3.12 runtime.
"""

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path


ELEMENTS = ("Co", "Cr", "Fe", "Mn", "Ni")
CUTOFFS = (("3p0", "3.0"), ("3p2", "3.2"), ("3p5", "3.5"))
OFFSETS = (-10.0, -5.0, 0.0, 5.0, 10.0)
OFFSET_BITS = {value: 1 << index for index, value in enumerate(OFFSETS)}
ALL_OFFSET_BITS = (1 << len(OFFSETS)) - 1
SHA256_PATTERN = re.compile(r"^[0-9a-f]{64}$")
REQUIRED_FILES = (
    "input_receipt.json",
    "postrun_qc.json",
    "mn_solid_attempts.csv",
    "mn_attempt_features.csv",
    "mn_frame_context.csv",
    "POSTPROCESS_COMPLETE.json",
    "POSTPROCESS_EXIT.json",
)


class ContractError(RuntimeError):
    pass


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_json(path):
    try:
        with path.open(encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError) as error:
        raise ContractError("cannot read valid JSON %s: %s" % (path, error))


def read_csv(path):
    try:
        handle = path.open(newline="", encoding="utf-8")
    except OSError as error:
        raise ContractError("cannot open CSV %s: %s" % (path, error))
    return handle, csv.DictReader(handle)


def parse_float(value, label):
    try:
        result = float(value)
    except (TypeError, ValueError):
        raise ContractError("invalid number for %s: %r" % (label, value))
    if not math.isfinite(result):
        raise ContractError("non-finite number for %s" % label)
    return result


def parse_int(value, label):
    try:
        return int(value)
    except (TypeError, ValueError):
        raise ContractError("invalid integer for %s: %r" % (label, value))


def normalized_offset(value):
    number = parse_float(value, "offset_ps")
    for expected in OFFSETS:
        if abs(number - expected) < 1e-8:
            return expected
    raise ContractError("unexpected feature offset %.12g ps" % number)


def mean(values):
    return sum(values) / len(values) if values else None


def sample_sd(values):
    if len(values) < 2:
        return None
    center = mean(values)
    return math.sqrt(sum((value - center) ** 2 for value in values) / (len(values) - 1))


def ci95_half_width(values):
    if len(values) < 2:
        return None
    # Exact two-sided Student-t multipliers for the only intended ensemble
    # sizes, with a conservative normal approximation beyond 30 replicas.
    multipliers = {
        2: 12.7062047364,
        3: 4.30265272975,
        4: 3.18244630528,
        5: 2.7764451052,
        6: 2.57058183564,
        7: 2.44691184879,
        8: 2.36462425101,
        9: 2.30600413503,
        10: 2.26215716274,
    }
    multiplier = multipliers.get(len(values), 1.96)
    return multiplier * sample_sd(values) / math.sqrt(len(values))


def value_or_blank(value):
    if value is None:
        return ""
    return "%.12g" % value


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def verify_checksum_file(directory):
    checksum_path = directory / "postprocess_outputs.sha256"
    if not checksum_path.is_file():
        raise ContractError("missing checksum receipt %s" % checksum_path)
    listed = {}
    with checksum_path.open(encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                raise ContractError("malformed checksum line %d in %s" % (line_number, checksum_path))
            digest, name = parts[0], parts[1].lstrip(" *")
            if not SHA256_PATTERN.match(digest):
                raise ContractError("invalid checksum at line %d in %s" % (line_number, checksum_path))
            if Path(name).name != name or name in listed:
                raise ContractError("unsafe or duplicate checksum filename %r" % name)
            listed[name] = digest
    for name in REQUIRED_FILES:
        if name not in listed:
            raise ContractError("checksum receipt does not cover %s" % name)
        path = directory / name
        if not path.is_file():
            raise ContractError("checksummed file is missing: %s" % path)
        observed = sha256_file(path)
        if observed != listed[name]:
            raise ContractError("checksum mismatch for %s" % path)


def validate_receipt(directory, replica):
    receipt = load_json(directory / "input_receipt.json")
    if receipt.get("schema_version") != "mn_event_input_receipt_v1":
        raise ContractError("%s input receipt schema mismatch" % replica)
    if receipt.get("replica") != replica:
        raise ContractError("%s input receipt replica mismatch" % replica)
    inputs = receipt.get("inputs")
    if not isinstance(inputs, dict):
        raise ContractError("%s input receipt has no inputs object" % replica)
    provenance = {"replica": replica}
    for name in ("trajectory", "interfaces", "reference_events"):
        item = inputs.get(name)
        if not isinstance(item, dict) or not item.get("path"):
            raise ContractError("%s receipt lacks %s path" % (replica, name))
        digest = item.get("sha256", "")
        if not SHA256_PATTERN.match(digest):
            raise ContractError("%s receipt has invalid %s sha256" % (replica, name))
        provenance[name + "_path"] = item["path"]
        provenance[name + "_sha256"] = digest
    parser_sha = receipt.get("parser_sha256", "")
    if not SHA256_PATTERN.match(parser_sha):
        raise ContractError("%s receipt has invalid parser_sha256" % replica)
    provenance["parser_sha256"] = parser_sha
    return provenance


def validate_replica_qc(directory, replica):
    qc = load_json(directory / "postrun_qc.json")
    if qc.get("schema_version") != "mn_event_conditioned_qc_v1":
        raise ContractError("%s QC schema mismatch" % replica)
    if qc.get("replica") != replica:
        raise ContractError("%s QC replica mismatch" % replica)
    if qc.get("status") != "PASS":
        raise ContractError("%s QC is not PASS" % replica)
    if qc.get("event_reconciliation_pass") is not True:
        raise ContractError("%s QC event reconciliation is not PASS" % replica)
    if qc.get("frames_processed") != qc.get("expected_frames"):
        raise ContractError("%s QC frame count is incomplete" % replica)
    if qc.get("step_increment") != 5000 or qc.get("timestep_ps") != 0.001:
        raise ContractError("%s QC cadence contract mismatch" % replica)
    complete = load_json(directory / "POSTPROCESS_COMPLETE.json")
    exit_record = load_json(directory / "POSTPROCESS_EXIT.json")
    if complete.get("status") != "POSTPROCESS_COMPLETE" or complete.get("invoked_lammps") is not False:
        raise ContractError("%s POSTPROCESS_COMPLETE record is invalid" % replica)
    if exit_record.get("exit_code") != 0 or exit_record.get("invoked_lammps") is not False:
        raise ContractError("%s POSTPROCESS_EXIT record is invalid" % replica)
    return qc


def load_attempts(directory, replica, qc):
    path = directory / "mn_solid_attempts.csv"
    handle, reader = read_csv(path)
    attempts = {}
    observed_outcomes = defaultdict(int)
    try:
        for row in reader:
            if row.get("replica") != replica:
                raise ContractError("%s attempt row replica mismatch" % replica)
            attempt_id = parse_int(row.get("attempt_id"), "%s attempt_id" % replica)
            if attempt_id in attempts:
                raise ContractError("%s duplicate attempt_id %d" % (replica, attempt_id))
            if row.get("front") not in ("lower", "upper"):
                raise ContractError("%s invalid attempt front" % replica)
            if parse_int(row.get("feature_rows"), "feature_rows") != 5:
                raise ContractError("%s attempt %d lacks five feature rows" % (replica, attempt_id))
            attempts[attempt_id] = {
                "atom_id": parse_int(row.get("atom_id"), "atom_id"),
                "front": row["front"],
                "outcome": row.get("outcome", ""),
                "feature_complete": parse_int(row.get("feature_complete"), "feature_complete"),
                "available_feature_rows": parse_int(
                    row.get("available_feature_rows"), "available_feature_rows"),
            }
            if attempts[attempt_id]["available_feature_rows"] < 0 or attempts[attempt_id]["available_feature_rows"] > 5:
                raise ContractError("%s attempt %d has invalid available feature count" % (replica, attempt_id))
            expected_complete = 1 if attempts[attempt_id]["available_feature_rows"] == 5 else 0
            if attempts[attempt_id]["feature_complete"] != expected_complete:
                raise ContractError("%s attempt %d feature_complete is inconsistent" % (replica, attempt_id))
            observed_outcomes[attempts[attempt_id]["outcome"]] += 1
    finally:
        handle.close()
    if len(attempts) != qc.get("attempts_total"):
        raise ContractError("%s attempt count disagrees with QC" % replica)
    if dict(observed_outcomes) != qc.get("outcome_counts"):
        raise ContractError("%s outcome counts disagree with QC" % replica)
    if not attempts:
        raise ContractError("%s contains no Mn solid attempts" % replica)
    return attempts


def load_context(directory, replica, qc):
    path = directory / "mn_frame_context.csv"
    handle, reader = read_csv(path)
    context = {}
    try:
        for row in reader:
            if row.get("replica") != replica:
                raise ContractError("%s frame context replica mismatch" % replica)
            front = row.get("front")
            if front not in ("lower", "upper"):
                raise ContractError("%s frame context has invalid front" % replica)
            key = (parse_int(row.get("step"), "context step"), front)
            if key in context:
                raise ContractError("%s duplicate frame context %r" % (replica, key))
            total = parse_int(row.get("band_total"), "band_total")
            counts = {element: parse_int(row.get("band_" + element), "band_" + element)
                      for element in ELEMENTS}
            if total <= 0 or sum(counts.values()) != total:
                raise ContractError("%s invalid band composition at %r" % (replica, key))
            context[key] = (total, counts)
    finally:
        handle.close()
    expected_steps = range(0, qc["expected_frames"] * qc["step_increment"], qc["step_increment"])
    expected_keys = {(step, front) for step in expected_steps for front in ("lower", "upper")}
    if set(context) != expected_keys:
        raise ContractError("%s frame context does not cover both fronts at every accepted frame" % replica)
    return context


def new_neighbor_stat():
    return {"rows": 0, "total_neighbors": 0, "element_neighbors": 0,
            "band_total": 0, "band_element": 0}


def new_structure_stat():
    return {"n": 0, "sum_distance": 0.0, "sum_q4": 0.0, "sum_q6": 0.0,
            "ptm_fcc": 0, "ptm_hcp": 0, "ptm_other": 0,
            "cna_fcc": 0, "cna_hcp": 0, "cna_bcc": 0,
            "cna_ico": 0, "cna_other": 0}


def scan_features(directory, replica, attempts, context, qc):
    neighbor_stats = defaultdict(new_neighbor_stat)
    structure_stats = defaultdict(new_structure_stat)
    masks = defaultdict(int)
    available_by_attempt = defaultdict(int)
    rows_seen = 0
    available_seen = 0
    path = directory / "mn_attempt_features.csv"
    handle, reader = read_csv(path)
    try:
        for row in reader:
            rows_seen += 1
            if row.get("replica") != replica:
                raise ContractError("%s feature row replica mismatch" % replica)
            attempt_id = parse_int(row.get("attempt_id"), "feature attempt_id")
            if attempt_id not in attempts:
                raise ContractError("%s feature references unknown attempt %d" % (replica, attempt_id))
            attempt = attempts[attempt_id]
            if row.get("front") != attempt["front"] or parse_int(row.get("atom_id"), "feature atom_id") != attempt["atom_id"]:
                raise ContractError("%s feature/attempt identity mismatch" % replica)
            offset = normalized_offset(row.get("offset_ps"))
            bit = OFFSET_BITS[offset]
            if masks[attempt_id] & bit:
                raise ContractError("%s duplicate feature offset for attempt %d" % (replica, attempt_id))
            masks[attempt_id] |= bit
            available = parse_int(row.get("available"), "feature available")
            if available not in (0, 1):
                raise ContractError("%s invalid feature availability" % replica)
            if not available:
                continue
            available_seen += 1
            available_by_attempt[attempt_id] += 1
            feature_step = parse_int(row.get("feature_step"), "feature_step")
            context_key = (feature_step, attempt["front"])
            if context_key not in context:
                raise ContractError("%s feature lacks matched frame context %r" % (replica, context_key))
            band_total, band_counts = context[context_key]
            base = (attempt["front"], attempt["outcome"], offset)
            structure = structure_stats[base]
            structure["n"] += 1
            structure["sum_distance"] += parse_float(row.get("signed_distance_x50_A"), "signed distance")
            structure["sum_q4"] += parse_float(row.get("q4"), "q4")
            structure["sum_q6"] += parse_float(row.get("q6"), "q6")
            ptm = parse_int(row.get("ptm"), "ptm")
            structure["ptm_fcc" if ptm == 1 else "ptm_hcp" if ptm == 2 else "ptm_other"] += 1
            cna = parse_int(row.get("cna"), "cna")
            cna_key = {1: "cna_fcc", 2: "cna_hcp", 3: "cna_bcc", 4: "cna_ico"}.get(cna, "cna_other")
            structure[cna_key] += 1
            for cutoff_label, cutoff_value in CUTOFFS:
                coordination = parse_int(row.get("coord_" + cutoff_label), "coord_" + cutoff_label)
                element_counts = {
                    element: parse_int(row.get("n_%s_%s" % (element, cutoff_label)),
                                       "n_%s_%s" % (element, cutoff_label))
                    for element in ELEMENTS
                }
                if coordination < 0 or sum(element_counts.values()) != coordination:
                    raise ContractError("%s neighbor counts do not sum to coordination" % replica)
                for element in ELEMENTS:
                    stat = neighbor_stats[base + (cutoff_value, element)]
                    stat["rows"] += 1
                    stat["total_neighbors"] += coordination
                    stat["element_neighbors"] += element_counts[element]
                    stat["band_total"] += band_total
                    stat["band_element"] += band_counts[element]
    finally:
        handle.close()
    if rows_seen != qc.get("feature_rows_expected"):
        raise ContractError("%s feature row count disagrees with QC" % replica)
    if available_seen != qc.get("feature_rows_available"):
        raise ContractError("%s available feature row count disagrees with QC" % replica)
    for attempt_id in attempts:
        if masks[attempt_id] != ALL_OFFSET_BITS:
            raise ContractError("%s attempt %d lacks the exact five offsets" % (replica, attempt_id))
        if available_by_attempt[attempt_id] != attempts[attempt_id]["available_feature_rows"]:
            raise ContractError("%s attempt %d available rows disagree with attempt table" %
                                (replica, attempt_id))
    return neighbor_stats, structure_stats


def outcome_rows(all_attempts):
    outcomes_by_front = defaultdict(set)
    for attempts in all_attempts.values():
        for attempt in attempts.values():
            outcomes_by_front[attempt["front"]].add(attempt["outcome"])
    by_replica = []
    for replica in sorted(all_attempts):
        attempts = all_attempts[replica]
        for front in ("lower", "upper"):
            front_attempts = [item for item in attempts.values() if item["front"] == front]
            denominator = len(front_attempts)
            for outcome in sorted(outcomes_by_front[front]):
                selected = [item for item in front_attempts if item["outcome"] == outcome]
                by_replica.append({
                    "replica": replica,
                    "front": front,
                    "outcome": outcome,
                    "n_attempts": len(selected),
                    "n_atoms": len({item["atom_id"] for item in selected}),
                    "front_attempts_total": denominator,
                    "fraction_of_front_attempts": value_or_blank(len(selected) / denominator if denominator else None),
                    "feature_complete_count": sum(item["feature_complete"] == 1 for item in selected),
                })
    ensemble = []
    grouped = defaultdict(list)
    for row in by_replica:
        if row["fraction_of_front_attempts"] != "":
            grouped[(row["front"], row["outcome"])].append(float(row["fraction_of_front_attempts"]))
    for key in sorted(grouped):
        values = grouped[key]
        ensemble.append({
            "front": key[0],
            "outcome": key[1],
            "n_replicas": len(values),
            "mean_fraction": value_or_blank(mean(values)),
            "sd_fraction": value_or_blank(sample_sd(values)),
            "ci95_half_width": value_or_blank(ci95_half_width(values)),
        })
    return by_replica, ensemble


def neighbor_rows(replica_stats):
    by_replica = []
    for replica in sorted(replica_stats):
        for key in sorted(replica_stats[replica]):
            front, outcome, offset, cutoff, element = key
            stat = replica_stats[replica][key]
            band_fraction = stat["band_element"] / stat["band_total"] if stat["band_total"] else None
            neighbor_fraction = stat["element_neighbors"] / stat["total_neighbors"] if stat["total_neighbors"] else None
            alpha = None
            if neighbor_fraction is not None and band_fraction is not None and band_fraction > 0:
                alpha = 1.0 - neighbor_fraction / band_fraction
            by_replica.append({
                "replica": replica, "front": front, "outcome": outcome,
                "offset_ps": value_or_blank(offset), "cutoff_A": cutoff,
                "neighbor_element": element, "n_attempts": stat["rows"],
                "total_neighbors": stat["total_neighbors"],
                "element_neighbors": stat["element_neighbors"],
                "neighbor_fraction": value_or_blank(neighbor_fraction),
                "matched_band_fraction": value_or_blank(band_fraction),
                "warren_cowley_alpha": value_or_blank(alpha),
            })
    grouped = defaultdict(lambda: {"neighbor_fraction": [], "alpha": []})
    for row in by_replica:
        key = (row["front"], row["outcome"], row["offset_ps"],
               row["cutoff_A"], row["neighbor_element"])
        if row["neighbor_fraction"] != "":
            grouped[key]["neighbor_fraction"].append(float(row["neighbor_fraction"]))
        if row["warren_cowley_alpha"] != "":
            grouped[key]["alpha"].append(float(row["warren_cowley_alpha"]))
    ensemble = []
    for key in sorted(grouped):
        fractions = grouped[key]["neighbor_fraction"]
        alphas = grouped[key]["alpha"]
        ensemble.append({
            "front": key[0], "outcome": key[1], "offset_ps": key[2],
            "cutoff_A": key[3], "neighbor_element": key[4],
            "n_replicas": len(alphas),
            "qualification": "THREE_REPLICA" if len(alphas) == 3 else "PENDING_INSUFFICIENT_REPLICAS",
            "mean_neighbor_fraction": value_or_blank(mean(fractions)),
            "sd_neighbor_fraction": value_or_blank(sample_sd(fractions)),
            "mean_warren_cowley_alpha": value_or_blank(mean(alphas)),
            "sd_warren_cowley_alpha": value_or_blank(sample_sd(alphas)),
            "ci95_alpha_half_width": value_or_blank(ci95_half_width(alphas)),
        })
    return by_replica, ensemble


def neighbor_contrast_rows(neighbor_by_replica):
    pairs = (
        ("RETAINED_AT_TERMINAL", "REMELTED_AFTER_CONFIRMATION"),
        ("RETAINED_AT_TERMINAL", "FAILED_BEFORE_CONFIRMATION"),
        ("REMELTED_AFTER_CONFIRMATION", "FAILED_BEFORE_CONFIRMATION"),
    )
    indexed = {}
    for row in neighbor_by_replica:
        key = (row["replica"], row["front"], row["outcome"], row["offset_ps"],
               row["cutoff_A"], row["neighbor_element"])
        indexed[key] = row
    dimensions = sorted({(row["replica"], row["front"], row["offset_ps"],
                          row["cutoff_A"], row["neighbor_element"])
                         for row in neighbor_by_replica})
    by_replica = []
    for replica, front, offset, cutoff, element in dimensions:
        for outcome_a, outcome_b in pairs:
            key_a = (replica, front, outcome_a, offset, cutoff, element)
            key_b = (replica, front, outcome_b, offset, cutoff, element)
            if key_a not in indexed or key_b not in indexed:
                continue
            row_a, row_b = indexed[key_a], indexed[key_b]
            alpha_a, alpha_b = row_a["warren_cowley_alpha"], row_b["warren_cowley_alpha"]
            fraction_a, fraction_b = row_a["neighbor_fraction"], row_b["neighbor_fraction"]
            if alpha_a == "" or alpha_b == "" or fraction_a == "" or fraction_b == "":
                continue
            by_replica.append({
                "replica": replica, "front": front,
                "contrast": outcome_a + "-minus-" + outcome_b,
                "offset_ps": offset, "cutoff_A": cutoff, "neighbor_element": element,
                "delta_neighbor_fraction": value_or_blank(float(fraction_a) - float(fraction_b)),
                "delta_warren_cowley_alpha": value_or_blank(float(alpha_a) - float(alpha_b)),
            })
    grouped = defaultdict(lambda: {"fraction": [], "alpha": []})
    for row in by_replica:
        key = (row["front"], row["contrast"], row["offset_ps"],
               row["cutoff_A"], row["neighbor_element"])
        grouped[key]["fraction"].append(float(row["delta_neighbor_fraction"]))
        grouped[key]["alpha"].append(float(row["delta_warren_cowley_alpha"]))
    ensemble = []
    for key in sorted(grouped):
        fractions = grouped[key]["fraction"]
        alphas = grouped[key]["alpha"]
        ensemble.append({
            "front": key[0], "contrast": key[1], "offset_ps": key[2],
            "cutoff_A": key[3], "neighbor_element": key[4],
            "n_replicas": len(alphas),
            "qualification": "THREE_REPLICA" if len(alphas) == 3 else "PENDING_INSUFFICIENT_REPLICAS",
            "mean_delta_neighbor_fraction": value_or_blank(mean(fractions)),
            "sd_delta_neighbor_fraction": value_or_blank(sample_sd(fractions)),
            "mean_delta_warren_cowley_alpha": value_or_blank(mean(alphas)),
            "sd_delta_warren_cowley_alpha": value_or_blank(sample_sd(alphas)),
            "ci95_delta_alpha_half_width": value_or_blank(ci95_half_width(alphas)),
        })
    return by_replica, ensemble


def structure_rows(replica_stats):
    by_replica = []
    for replica in sorted(replica_stats):
        for key in sorted(replica_stats[replica]):
            front, outcome, offset = key
            stat = replica_stats[replica][key]
            n = stat["n"]
            row = {
                "replica": replica, "front": front, "outcome": outcome,
                "offset_ps": value_or_blank(offset), "n_attempts": n,
                "mean_signed_distance_x50_A": value_or_blank(stat["sum_distance"] / n),
                "mean_q4": value_or_blank(stat["sum_q4"] / n),
                "mean_q6": value_or_blank(stat["sum_q6"] / n),
            }
            for field in ("ptm_fcc", "ptm_hcp", "ptm_other", "cna_fcc", "cna_hcp",
                          "cna_bcc", "cna_ico", "cna_other"):
                row[field + "_fraction"] = value_or_blank(stat[field] / n)
            by_replica.append(row)
    metrics = [
        "mean_signed_distance_x50_A", "mean_q4", "mean_q6",
        "ptm_fcc_fraction", "ptm_hcp_fraction", "ptm_other_fraction",
        "cna_fcc_fraction", "cna_hcp_fraction", "cna_bcc_fraction",
        "cna_ico_fraction", "cna_other_fraction",
    ]
    grouped = defaultdict(lambda: defaultdict(list))
    for row in by_replica:
        key = (row["front"], row["outcome"], row["offset_ps"])
        for metric in metrics:
            if row[metric] != "":
                grouped[key][metric].append(float(row[metric]))
    ensemble = []
    for key in sorted(grouped):
        row = {"front": key[0], "outcome": key[1], "offset_ps": key[2],
               "n_replicas": len(grouped[key]["mean_q4"]),
               "qualification": "THREE_REPLICA" if len(grouped[key]["mean_q4"]) == 3
                                else "PENDING_INSUFFICIENT_REPLICAS"}
        for metric in metrics:
            values = grouped[key][metric]
            row["ensemble_" + metric] = value_or_blank(mean(values))
            row["sd_" + metric] = value_or_blank(sample_sd(values))
        ensemble.append(row)
    return by_replica, ensemble


def write_evidence_matrix(output):
    rows = [
        {"claim_id": "MD-MN-EVENT-01", "evidence_role": "CALCULATED",
         "status": "AVAILABLE", "claim_boundary": "Mn solid-attempt fate distributions; replica is the independent unit",
         "artifact": "mn_outcome_by_replica.csv;mn_outcome_ensemble.csv"},
        {"claim_id": "MD-MN-LOCAL-02", "evidence_role": "CALCULATED",
         "status": "AVAILABLE", "claim_boundary": "Event-conditioned Mn-X neighbor enrichment and Warren-Cowley alpha; associative evidence only",
         "artifact": "mn_event_conditioned_neighbors_by_replica.csv;mn_event_conditioned_neighbors_ensemble.csv;mn_neighbor_contrasts_ensemble.csv"},
        {"claim_id": "MD-MN-ORDER-03", "evidence_role": "CALCULATED",
         "status": "AVAILABLE", "claim_boundary": "PTM/CNA/q4/q6 evolution conditioned on Mn attempt outcome",
         "artifact": "mn_structure_by_replica.csv;mn_structure_ensemble.csv"},
        {"claim_id": "MD-MN-CAUSE-04", "evidence_role": "PENDING",
         "status": "NOT_ESTABLISHED", "claim_boundary": "A causal Mn-X incorporation barrier is not proven by observational MD conditioning alone",
         "artifact": "requires preregistered perturbation or sensitivity study"},
        {"claim_id": "EPMA-MD-DIRECTION-05", "evidence_role": "PENDING",
         "status": "OUTSIDE_THIS_PACKAGE", "claim_boundary": "EPMA and MD may be compared only by segregation direction/ranking, not numerical equality",
         "artifact": "paper integration step"},
    ]
    write_csv(output / "evidence_matrix.csv", list(rows[0]), rows)


def write_output_checksums(output):
    names = sorted(path.name for path in output.iterdir()
                   if path.is_file() and path.name != "ensemble_outputs.sha256")
    with (output / "ensemble_outputs.sha256").open("w", encoding="utf-8", newline="\n") as handle:
        for name in names:
            handle.write("%s  %s\n" % (sha256_file(output / name), name))


def parse_replica_arguments(values):
    result = []
    seen = set()
    for value in values:
        if "=" not in value:
            raise ContractError("--replica must use NAME=PATH")
        name, path_text = value.split("=", 1)
        if not name or not path_text or name in seen:
            raise ContractError("invalid or duplicate replica argument %r" % value)
        seen.add(name)
        result.append((name, Path(path_text)))
    if len(result) != 3:
        raise ContractError("exactly three independent replicas are required")
    return sorted(result)


def run(arguments):
    output = arguments.output
    if output.exists():
        print("Refusing to overwrite existing output path: %s" % output, file=sys.stderr)
        return 2
    output.mkdir(parents=False)
    errors = []
    replicas = []
    provenance_rows = []
    all_attempts = {}
    all_neighbor_stats = {}
    all_structure_stats = {}
    try:
        replicas = parse_replica_arguments(arguments.replica)
        parser_hashes = set()
        trajectory_hashes = set()
        for replica, directory in replicas:
            if not directory.is_dir():
                raise ContractError("replica directory does not exist: %s" % directory)
            verify_checksum_file(directory)
            provenance = validate_receipt(directory, replica)
            qc = validate_replica_qc(directory, replica)
            attempts = load_attempts(directory, replica, qc)
            context = load_context(directory, replica, qc)
            neighbor_stats, structure_stats = scan_features(directory, replica, attempts, context, qc)
            provenance_rows.append(provenance)
            parser_hashes.add(provenance["parser_sha256"])
            trajectory_hashes.add(provenance["trajectory_sha256"])
            all_attempts[replica] = attempts
            all_neighbor_stats[replica] = neighbor_stats
            all_structure_stats[replica] = structure_stats
        if len(parser_hashes) != 1:
            raise ContractError("replicas were processed by different parser hashes")
        if len(trajectory_hashes) != 3:
            raise ContractError("replica trajectory hashes are not three distinct inputs")

        by_replica_outcomes, ensemble_outcomes = outcome_rows(all_attempts)
        by_replica_neighbors, ensemble_neighbors = neighbor_rows(all_neighbor_stats)
        by_replica_contrasts, ensemble_contrasts = neighbor_contrast_rows(by_replica_neighbors)
        by_replica_structure, ensemble_structure = structure_rows(all_structure_stats)

        write_csv(output / "replica_provenance.csv", list(provenance_rows[0]), provenance_rows)
        write_csv(output / "mn_outcome_by_replica.csv", list(by_replica_outcomes[0]), by_replica_outcomes)
        write_csv(output / "mn_outcome_ensemble.csv", list(ensemble_outcomes[0]), ensemble_outcomes)
        write_csv(output / "mn_event_conditioned_neighbors_by_replica.csv",
                  list(by_replica_neighbors[0]), by_replica_neighbors)
        write_csv(output / "mn_event_conditioned_neighbors_ensemble.csv",
                  list(ensemble_neighbors[0]), ensemble_neighbors)
        if by_replica_contrasts and ensemble_contrasts:
            write_csv(output / "mn_neighbor_contrasts_by_replica.csv",
                      list(by_replica_contrasts[0]), by_replica_contrasts)
            write_csv(output / "mn_neighbor_contrasts_ensemble.csv",
                      list(ensemble_contrasts[0]), ensemble_contrasts)
        write_csv(output / "mn_structure_by_replica.csv", list(by_replica_structure[0]), by_replica_structure)
        write_csv(output / "mn_structure_ensemble.csv", list(ensemble_structure[0]), ensemble_structure)
        write_evidence_matrix(output)
    except (ContractError, OSError, KeyError) as error:
        errors.append(str(error))

    qc = {
        "schema_version": "mn_event_conditioned_ensemble_qc_v1",
        "status": "PASS" if not errors else "FAIL",
        "replicas": [name for name, unused in replicas],
        "replica_count": len(replicas),
        "statistical_unit": "replica",
        "atom_events_are_independent_replicates": False,
        "errors": errors,
    }
    with (output / "ensemble_qc.json").open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(qc, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    write_output_checksums(output)
    if errors:
        print("Aggregation failed: %s" % "; ".join(errors), file=sys.stderr)
        return 2
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replica", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--output", required=True, type=Path)
    arguments = parser.parse_args()
    return run(arguments)


if __name__ == "__main__":
    sys.exit(main())
