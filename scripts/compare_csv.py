#!/usr/bin/env python3
"""Compare two CSV files with absolute and relative tolerances.

Usage:
    compare_csv.py REFERENCE ACTUAL [--atol FLOAT] [--rtol FLOAT]

Numeric columns pass when |ref - actual| <= atol + rtol * |ref|.
Non-numeric columns must match exactly. Prints a per-row diff table and exits
with status 0 on match, 1 on mismatch or error.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


def parse_float(value: str) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def load_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path}: CSV has no header")
        fieldnames = [name.strip() for name in reader.fieldnames]
        rows: list[dict[str, str]] = []
        for index, row in enumerate(reader, start=2):
            normalized = {
                (key.strip() if key is not None else ""): (value or "").strip()
                for key, value in row.items()
            }
            # Skip fully empty trailing rows.
            if all(value == "" for value in normalized.values()):
                continue
            rows.append(normalized)
        return fieldnames, rows


def format_cell(value: str) -> str:
    return value if value != "" else "<empty>"


def compare(
    reference: tuple[list[str], list[dict[str, str]]],
    actual: tuple[list[str], list[dict[str, str]]],
    *,
    atol: float,
    rtol: float,
) -> int:
    ref_fields, ref_rows = reference
    act_fields, act_rows = actual
    mismatches = 0

    if ref_fields != act_fields:
        print("MISMATCH: column headers differ")
        print(f"  reference: {ref_fields}")
        print(f"  actual:    {act_fields}")
        return 1

    if len(ref_rows) != len(act_rows):
        print(
            f"MISMATCH: row count differs (reference={len(ref_rows)}, actual={len(act_rows)})"
        )
        mismatches += 1

    row_count = max(len(ref_rows), len(act_rows))
    header = (
        f"{'row':>4}  {'column':<20}  {'reference':<16}  {'actual':<16}  "
        f"{'abs_diff':<14}  {'rel_diff':<14}  status"
    )
    print(header)
    print("-" * len(header))

    for row_index in range(row_count):
        ref_row = ref_rows[row_index] if row_index < len(ref_rows) else None
        act_row = act_rows[row_index] if row_index < len(act_rows) else None
        if ref_row is None or act_row is None:
            missing = "actual" if ref_row is not None else "reference"
            print(
                f"{row_index + 1:>4}  {'<row>':<20}  "
                f"{'<present>' if ref_row else '<missing>':<16}  "
                f"{'<present>' if act_row else '<missing>':<16}  "
                f"{'-':<14}  {'-':<14}  MISMATCH (missing {missing})"
            )
            mismatches += 1
            continue

        for field in ref_fields:
            ref_value = ref_row.get(field, "")
            act_value = act_row.get(field, "")
            ref_num = parse_float(ref_value)
            act_num = parse_float(act_value)

            if ref_num is not None and act_num is not None:
                abs_diff = abs(ref_num - act_num)
                scale = max(abs(ref_num), abs(act_num), 1e-300)
                rel_diff = abs_diff / scale
                limit = atol + rtol * abs(ref_num)
                ok = abs_diff <= limit
                abs_text = f"{abs_diff:.6e}"
                rel_text = f"{rel_diff:.6e}"
            else:
                abs_diff = math.nan
                rel_diff = math.nan
                ok = ref_value == act_value
                abs_text = "-" if ok else "n/a"
                rel_text = "-" if ok else "n/a"

            status = "ok" if ok else "MISMATCH"
            if not ok:
                mismatches += 1
            print(
                f"{row_index + 1:>4}  {field:<20}  {format_cell(ref_value):<16}  "
                f"{format_cell(act_value):<16}  {abs_text:<14}  {rel_text:<14}  {status}"
            )

    print()
    if mismatches == 0:
        print(f"PASS: {len(ref_rows)} row(s) matched within atol={atol:g}, rtol={rtol:g}")
        return 0
    print(
        f"FAIL: {mismatches} value(s) mismatched (atol={atol:g}, rtol={rtol:g})"
    )
    return 1


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Reference (golden) CSV file")
    parser.add_argument("actual", type=Path, help="Actual CSV file to compare")
    parser.add_argument("--atol", type=float, default=1e-12, help="Absolute tolerance")
    parser.add_argument("--rtol", type=float, default=1e-9, help="Relative tolerance")
    args = parser.parse_args(argv)

    if args.atol < 0 or args.rtol < 0:
        print("error: tolerances must be non-negative", file=sys.stderr)
        return 2

    try:
        reference = load_csv(args.reference)
        actual = load_csv(args.actual)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    return compare(reference, actual, atol=args.atol, rtol=args.rtol)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
