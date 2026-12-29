#!/usr/bin/env python3
"""Median time of one gb-qc command, from the execution trace of a run.

    summarise_task_times.py runs/dataset_qc/published/pipeline_info/execution_trace_<stamp>.txt

Prints the median Nextflow `realtime` (task script wall clock, without queueing or
staging) of EVALUATE_CLASSES (`gb-qc evaluate-classes`, one split per task), of
EVALUATE_SPLITS (`gb-qc evaluate-splits`, one split pair per task) and of both: the
"median of about 14 s" for each command of the Introduction. A cached task keeps the
time of the run that executed it. Standard library only.
"""

import argparse
import csv
import re
import statistics

PROCESSES = {"EVALUATE_CLASSES": "evaluate-classes", "EVALUATE_SPLITS": "evaluate-splits"}
UNITS = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}


def seconds(value):
    """Seconds in a Nextflow duration such as '1m 4s' or '850ms'."""
    parts = re.findall(r"([\d.]+)(ms|s|m|h|d)", value)
    if not parts:
        raise SystemExit(f"not a duration: {value!r}")
    return sum(float(number) * UNITS[unit] for number, unit in parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("trace", help="execution_trace_<stamp>.txt of a dataset_qc run")
    args = parser.parse_args()

    times = {command: [] for command in PROCESSES.values()}
    with open(args.trace, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            command = PROCESSES.get(row["name"].split(" ")[0])
            if command and row["status"] in ("COMPLETED", "CACHED"):
                times[command].append(seconds(row["realtime"]))

    for command, values in [*times.items(), ("both", sum(times.values(), []))]:
        if not values:
            raise SystemExit(f"no {command} task in {args.trace}")
        print(f"{command:17s} {len(values):4d} tasks, median {statistics.median(values):5.1f} s")


if __name__ == "__main__":
    main()
