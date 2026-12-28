"""Select one global threshold from blank controls, then evaluate selected-target CER.

The threshold is the smallest 0.01-grid value that accepts none of the
calibration blank samples. Frozen odd blank identifiers are calibration and
even identifiers are held-out validation. This selection step reads no target
labels. No threshold is selected from the CER frontier or validation outcomes.
"""
from pathlib import Path
import csv
import json
import math

from compute_character_error import TARGET_ORDER, REFERENCE, edit_counts

ROOT = Path(__file__).resolve().parent


def read_csv(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(name, rows):
    with (ROOT / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def selected_blank_controls():
    boxes = {row["target_id"]: tuple(int(row[k]) for k in ("x0", "y0", "x1", "y1"))
             for row in read_csv("recognition_assets/targets.csv")}
    centers = {name: ((x0 + x1) / 2, (y0 + y1) / 2)
               for name, (x0, y0, x1, y1) in boxes.items()}
    geometry = set()
    for name in TARGET_ORDER:
        x0, y0, x1, y1 = boxes[name]
        w, h = x1 - x0, y1 - y0
        nearest = min(math.dist(centers[name], center) for key, center in centers.items()
                      if key != name)
        radius = min(8, min(w, h) // 2, math.floor(nearest / 2))
        geometry.add((w, h, radius))
    rows = [
        row for row in read_csv("all_target_blank_controls.csv")
        if (int(row["width"]), int(row["height"]), int(row["radius"])) in geometry
    ]
    if len(rows) != 632:
        raise ValueError("Expected 632 matching-geometry blank samples.")
    calibration = [row for row in rows if int(row["blank_id"]) % 2 == 1]
    validation = [row for row in rows if int(row["blank_id"]) % 2 == 0]
    return calibration, validation


def accepted_count(rows, threshold):
    return sum(float(row["abs_ZNCC"]) >= threshold for row in rows)


def select_threshold(calibration):
    for hundredths in range(101):
        threshold = hundredths / 100
        if accepted_count(calibration, threshold) == 0:
            return threshold
    raise ValueError("No admissible threshold on the declared grid.")


def target_rates(decisions, threshold):
    rates = []
    for panel in range(-1, 8):
        indexed = {
            row["target"]: row for row in decisions if int(row["panel"]) == panel
        }
        rows = [indexed[target] for target in TARGET_ORDER]
        if "".join(row["expected"] for row in rows) != REFERENCE:
            raise ValueError("Reference sequence mismatch.")
        accepted = [
            row for row in rows if float(row["abs_ZNCC"]) >= threshold
        ]
        hypothesis = "".join(row["best_class"] for row in accepted)
        substitutions, deletions, insertions = edit_counts(REFERENCE, hypothesis)
        correct = sum(row["best_class"] == row["expected"] for row in accepted)
        rates.append(dict(
            threshold=threshold,
            panel=panel,
            antenna=rows[0]["antenna"],
            carrier_MHz=rows[0]["carrier_MHz"],
            reference=REFERENCE,
            hypothesis=hypothesis,
            accepted=len(accepted),
            correct=correct,
            incorrect=len(accepted) - correct,
            unresolved=len(rows) - len(accepted),
            substitutions=substitutions,
            deletions=deletions,
            insertions=insertions,
            CER_percent=round(100 * (substitutions + deletions + insertions) / len(rows), 1),
        ))
    return rates


def export_decisions(decisions, calibration, validation, threshold):
    suffix = f"{round(100 * threshold):03d}"
    selected = []
    for panel in range(-1, 8):
        rows = [r for r in decisions if int(r["panel"]) == panel]
        indexed = {r["target"]: r for r in rows}
        if len(rows) != len(indexed):
            raise ValueError(f"Duplicate target IDs in panel {panel}.")
        for target in TARGET_ORDER:
            row = indexed[target]
            output = row["best_class"] if float(row["abs_ZNCC"]) >= threshold else "unresolved"
            record = {k: row[k] for k in ("panel", "antenna", "carrier_MHz", "target", "radius", "expected")}
            record.update(output=output, best_class=row["best_class"], abs_ZNCC=row["abs_ZNCC"],
                          threshold=threshold, correct=int(output == row["expected"]))
            selected.append(record)
    write_csv(f"selected_target_decisions_{suffix}.csv", selected)
    partitions = []
    for partition, samples in (("calibration", calibration), ("validation", validation)):
        for row in samples:
            record = dict(partition=partition)
            for key in ("panel", "width", "height", "radius", "blank_id", "x0", "y0", "abs_ZNCC", "best_class"):
                record[key] = row[key]
            record.update(threshold=threshold, accepted=int(float(row["abs_ZNCC"]) >= threshold))
            partitions.append(record)
    write_csv(f"selected_blank_partition_{suffix}.csv", partitions)


def calibrate_and_score():
    calibration, validation = selected_blank_controls()
    threshold = select_threshold(calibration)
    summary = dict(
        threshold=threshold,
        calibration_samples=len(calibration),
        calibration_accepts=accepted_count(calibration, threshold),
        validation_samples=len(validation),
        validation_accepts=accepted_count(validation, threshold),
        calibration_false_accept_budget=0.0,
        threshold_grid_step=0.01,
    )
    (ROOT / "global_calibration.json").write_text(json.dumps(summary, indent=2))

    # The target-labelled decisions are accessed only after threshold selection.
    decisions = read_csv("all_target_decisions.csv")
    rates = target_rates(decisions, threshold)
    write_csv("global_calibrated_cer.csv", rates)
    export_decisions(decisions, calibration, validation, threshold)
    primary = []
    for row in rates:
        entry = {k: row[k] for k in ("panel", "antenna", "carrier_MHz", "reference", "hypothesis")}
        entry["reference_characters"] = len(REFERENCE)
        for key in ("substitutions", "deletions", "insertions"):
            entry[key] = row[key]
        entry["edit_distance"] = row["substitutions"] + row["deletions"] + row["insertions"]
        entry["CER_percent"] = row["CER_percent"]
        entry["threshold"] = threshold
        primary.append(entry)
    write_csv("character_error_rates.csv", primary)

    frontier = []
    thresholds = sorted(set([i / 100 for i in range(30, 91, 5)] + [threshold]))
    for value in thresholds:
        capture_rates = target_rates(decisions, value)[1:]
        edits = sum(
            row["substitutions"] + row["deletions"] + row["insertions"]
            for row in capture_rates
        )
        frontier.append(dict(
            threshold=value,
            calibration_false_accepts=accepted_count(calibration, value),
            calibration_samples=len(calibration),
            validation_false_accepts=accepted_count(validation, value),
            validation_samples=len(validation),
            correct=sum(row["correct"] for row in capture_rates),
            incorrect=sum(row["incorrect"] for row in capture_rates),
            unresolved=sum(row["unresolved"] for row in capture_rates),
            targets=88,
            CER_percent=round(edits * 100 / 88, 2),
        ))
    write_csv("threshold_frontier.csv", frontier)
    return primary


if __name__ == "__main__":
    calibrate_and_score()
