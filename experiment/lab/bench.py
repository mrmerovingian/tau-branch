"""Prepare 32 randomized pairs or score ONE fully calibrated run set. No raw hardware control."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random

N = 32
SIGMA = 0.02
LIMIT = 2 * SIGMA / math.sqrt(N)
FIELDS = ("pair", "order", "release", "y0", "p0", "k", "gamma", "s", "Z",
          "gain", "zero", "integrated_abs_residual", "y_read")

def schedule(seed):
    rnd = random.Random(seed)
    for pair in range(1, N + 1):
        modes = ["0.60", "0.70"]
        rnd.shuffle(modes)
        for order, mode in enumerate(modes, 1):
            yield [str(pair), str(order), mode]

def analyse(rows, seed):
    expected = list(schedule(seed))
    if len(rows) != len(expected):
        raise ValueError("Exactly 32 intact pairs are required. Retain all records.")
    groups = {"0.60": [], "0.70": []}
    for n, (row, planned) in enumerate(zip(rows, expected), 1):
        if len(row) != len(FIELDS) or row[:3] != planned:
            raise ValueError(f"Row {n} does not match the assigned order and schema.")
        values = list(map(float, row[3:]))
        if not all(map(math.isfinite, values)):
            raise ValueError(f"Non-finite value in row {n}.")
        release = float(planned[2])
        bounds = [(0.995,1.005), (.008,.012), (.997,1.003), (0,.005),
                  ((.591 if release==.6 else .691),(.609 if release==.6 else .709)),
                  (1.995,2.005), (.99,1.01), (-.005,.005), (0,.004020025)]
        for key, value, (low,high) in zip(FIELDS[3:-1],values[:-1],bounds):
            if not low <= value <= high:
                raise ValueError(f"Row {n}, {key} outside tolerance. Reassess the whole plan.")
        groups[planned[2]].append(values[-1])
    a, b = [math.fsum(g)/N for g in groups.values()]
    return {"pairs": N, "mean_060": a, "mean_070": b, "limit": LIMIT,
            "signed_lower_bounds": [a-LIMIT, -b-LIMIT],
            "decision": "opposite signs" if a > LIMIT and b < -LIMIT else "inconclusive",
            "scope": "Switching analogue only, conditional on calibration and independent Gaussian errors."}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["plan","score"])
    parser.add_argument("file",type=Path)
    parser.add_argument("--seed",type=int,required=True)
    parser.add_argument("--calibrated",action="store_true",help="Confirm all calibration checks in bench.md.")
    args = parser.parse_args()
    if args.action == "plan":
        with args.file.open("x",newline="",encoding="utf8") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(FIELDS)
            for row in schedule(args.seed):
                w.writerow(row+[""]*(len(FIELDS)-3))
    else:
        if not args.calibrated:
            parser.error("Read bench.md and confirm independent calibration before scoring.")
        try:
            with args.file.open(encoding="utf-8-sig",newline="") as f:
                r=csv.reader(f)
                if tuple(next(r,[]))!=FIELDS:
                    parser.error("Header must match the original plan.")
                result=analyse(list(r),args.seed)
        except (ValueError,OverflowError) as error:
            parser.error(str(error))
        result.update(seed=args.seed,sha256=hashlib.sha256(args.file.read_bytes()).hexdigest())
        print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
