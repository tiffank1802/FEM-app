#!/usr/bin/env python3
"""Compute observed convergence order from a CSV table.

Usage:
    convergence_table.py TABLE.csv [--h-column h] [--error-column error]
                        [--expect ORDER] [--tol TOL]

The table must contain an h (mesh size) column and an error column. For each
consecutive row pair the observed order is:

    p = log(e_prev / e_curr) / log(h_prev / h_curr)

When --expect is given, the script exits nonzero if any observed order differs
from the expected value by more than --tol (default 0.1).
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


def load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path}: CSV has no header")
        rows = []
        for row in reader:
            normalized = {
                (key.strip() if key is not None else ""): (value or "").strip()
                for key, value in row.items()
            }
            if all(value == "" for value in normalized.values()):
                continue
            rows.append(normalized)
        return rows


def as_float(row: dict[str, str], column: str, path: Path, row_number: int) -> float:
    if column not in row:
        raise ValueError(f"{path}: missing column '{column}'")
    try:
        value = float(row[column])
    except ValueError as exc:
        raise ValueError(
            f"{path}: row {row_number} column '{column}' is not numeric: {row[column]!r}"
        ) from exc
    if not math.isfinite(value):
        raise ValueError(f"{path}: row {row_number} column '{column}' is not finite")
    return value


def compute_orders(rows: list[dict[str, str]], h_column: str, error_column: str, path: Path) -> list[dict[str, float | None]]:
    results: list[dict[str, float | None]] = []
    for index, row in enumerate(rows, start=2):
        h = as_float(row, h_column, path, index)
        error = as_float(row, error_column, path, index)
        if h <= 0:
            raise ValueError(f"{path}: row {index} h must be > 0 (got {h})")
        if error < 0:
            raise ValueError(f"{path}: row {index} error must be >= 0 (got {error})")
        order: float | None = None
        if results:
            prev = results[-1]
            h_prev = float(prev["h"])
            e_prev = float(prev["error"])
            if error > 0 and e_prev > 0 and h != h_prev:
                order = math.log(e_prev / error) / math.log(h_prev / h)
        results.append({"h": h, "error": error, "order": order})
    return results


def print_table(results: list[dict[str, float | None]]) -> None:
    header = f"{'level':>5}  {'h':>14}  {'error':>14}  {'order':>10}"
    print(header)
    print("-" * len(header))
    for level, row in enumerate(results, start=1):
        order = row["order"]
        order_text = f"{order:>10.4f}" if order is not None else f"{'-':>10}"
        print(f"{level:>5}  {row['h']:>14.6e}  {row['error']:>14.6e}  {order_text}")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path, help="CSV file containing h and error columns")
    parser.add_argument("--h-column", default="h", help="Column name for mesh size (default: h)")
    parser.add_argument("--error-column", default="error", help="Column name for error (default: error)")
    parser.add_argument("--expect", type=float, help="Expected convergence order")
    parser.add_argument("--tol", type=float, default=0.1, help="Tolerance for --expect (default: 0.1)")
    args = parser.parse_args(argv)

    if args.tol < 0:
        print("error: --tol must be non-negative", file=sys.stderr)
        return 2

    try:
        rows = load_rows(args.table)
        if len(rows) < 2:
            raise ValueError(f"{args.table}: need at least two rows to compute an order")
        results = compute_orders(rows, args.h_column, args.error_column, args.table)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    print_table(results)

    if args.expect is None:
        return 0

    failures = 0
    for level, row in enumerate(results[1:], start=2):
        order = row["order"]
        if order is None:
            print(f"FAIL: level {level} has no computable order")
            failures += 1
            continue
        if abs(order - args.expect) > args.tol:
            print(
                f"FAIL: level {level} order {order:.4f} differs from expected {args.expect:.4f} "
                f"by more than tol {args.tol:.4f}"
            )
            failures += 1

    if failures:
        print(f"FAIL: {failures} order check(s) did not match expected {args.expect:.4f}")
        return 1

    print(f"PASS: observed orders match expected {args.expect:.4f} within tol {args.tol:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
