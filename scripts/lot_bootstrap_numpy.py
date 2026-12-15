"""Create paired lot-bootstrap indices using NumPy default_rng(42).
Input CSV contains one lot identifier per holdout row, in holdout order.
Output: one comma-separated line of 1-based row positions per repetition.
Lot order is lexicographic; the original grouping order was not documented.
"""
import argparse
import csv
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input')
    parser.add_argument('output')
    args = parser.parse_args()
    with open(args.input, encoding='utf-8-sig', newline='') as f:
        lots = [row['Lot'] for row in csv.DictReader(f)]
    assert len(lots) == 879 and all(lots)
    groups = {}
    for index, lot in enumerate(lots, 1):
        groups.setdefault(lot, []).append(index)
    groups = [groups[k] for k in sorted(groups)]
    assert len(groups) == 437
    rng = np.random.default_rng(42)
    with open(args.output, 'w', encoding='ascii', newline='') as f:
        for _ in range(2000):
            sampled = rng.integers(0, len(groups), size=len(groups))
            f.write(','.join(str(i) for k in sampled for i in groups[k]) + '\n')
    print('NumPy version:', np.__version__)


if __name__ == '__main__':
    main()
