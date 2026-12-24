"""Reproduce the six-true seven-test comparison at q=1/20.

The Python checks need only python-flint. For the continuous proof, compile
verify.cpp as documented and pass --exe. Every invocation constructs fresh
inputs. The output directory must not already exist.
"""

import argparse
import hashlib
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import certify
import seeds

HERE = Path(__file__).resolve().parent
BOUND = 1840119
REPORT = re.compile(
    r"PASS (\d+) (\d+) (\d+) (\d+) depth (\d+) cells (\d+) upper (-?\d+) goal (-?\d+)"
)


def coverage(rows):
    last = 0
    assert [p["name"] for p in rows] == ["r" + str(k) for k in range(1, 7)]
    assert max(sum(p["goals"]) for p in rows) == BOUND
    assert BOUND * 10**9 < 50143949 * 140 * certify.S
    for info in rows:
        row = info["row"]
        certify.prices(row)
        assert len(info["goals"]) == 3
        assert all(type(x) is int for x in info["goals"])
        (lo, hi), band = row["bands"]
        assert lo == last and band == [0, hi]
        last = hi
        assert len(info["nodes"]) == 2
        for nodes, (lo, hi) in zip(info["nodes"], row["bands"], strict=True):
            assert all(type(t) is int and 0 < t < seeds.ONE for t in nodes)
            assert nodes == sorted(set(nodes)) and nodes
            assert lo <= nodes[0] <= nodes[-1] <= hi
            assert lo == 0 or lo == nodes[0]
            assert hi == seeds.ONE or hi == nodes[-1]
    assert last == seeds.ONE


def tests(info):
    yield (0, 0, 0, 0)
    for s, (nodes, (lo, hi)) in enumerate(
        zip(info["nodes"], info["row"]["bands"], strict=True), 1
    ):
        for idx, tick in enumerate(nodes):
            yield (
                s,
                tick,
                nodes[idx - 1] if idx else lo,
                nodes[idx + 1] if idx + 1 < len(nodes) else hi,
            )


def signature(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(rows, dest, fine):
    seeds.ctx.prec = 192 if fine else 128
    coverage(rows)
    print("Precision", seeds.ctx.prec, "source", signature(HERE / "tables.json"))
    print("PASS bands, total goals <=", BOUND, "over", 140 * certify.S)
    nodes = set()
    total = 0
    for p in rows:
        z = dest / (p["name"] + ".txt")
        solved, links = certify.write_case(p["row"], z, p["goals"])
        total += sum(1 for _ in tests(p))
        for a in p["nodes"]:
            nodes.update(a)
        print(
            "PASS",
            p["name"],
            "samples",
            solved,
            "increments",
            links,
            "nodes",
            *[len(x) for x in p["nodes"]],
            "goal",
            sum(p["goals"]),
            "input",
            signature(z),
            flush=True,
        )
    assert total == 852
    seeds.base(dest / "base.bin")
    seeds.sections(dest / "values.bin", nodes)
    print(
        "Built",
        total,
        "jobs",
        signature(dest / "base.bin"),
        signature(dest / "values.bin"),
        flush=True,
    )


def run(rows, dest, exe, workers):
    def process(job):
        p, items = job
        step = 32 if not items[0][0] else 8
        cmd = [
            str(exe),
            "base.bin",
            "values.bin",
            p["name"] + ".txt",
            "0",
            "16384",
            str(step),
        ]
        data = "".join(" ".join(map(str, t)) + "\n" for t in items)
        output = subprocess.run(
            cmd,
            cwd=dest,
            input=data,
            stdout=subprocess.PIPE,
            encoding="ascii",
            check=True,
        )
        lines = output.stdout.splitlines()
        results = []
        for t, line in zip(items, lines, strict=True):
            m = REPORT.fullmatch(line)
            assert m, line
            vals = tuple(map(int, m.groups()))
            assert vals[:4] == t
            level, cells, upper, target = vals[4:]
            assert level in [1 << b for b in range(5, 15)] and cells > 0
            assert upper < target == seeds.P * certify.CLEAR * p["goals"][t[0]]
            results.append((p["name"], t, level, cells, upper, target))
        return results

    work = []
    for p in rows:
        jobs = list(tests(p))
        work.append((p, jobs[:1]))
        # Splitting a row only changes the process order. Each call reads its
        # own complete tables. No cached PASS results are accepted.
        for i in range(1, len(jobs), 6):
            work.append((p, jobs[i : i + 6]))
    report = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(process, job) for job in work]
        for i, r in enumerate(as_completed(futures), 1):
            report.extend(r.result())
            if i % 10 == 0:
                print(
                    "Completed batches", i, "of", len(work), file=sys.stderr, flush=True
                )
    assert sorted((key, t) for key, t, *_ in report) == sorted(
        (p["name"], t) for p in rows for t in tests(p)
    )
    out = dest / "continuous.txt"
    with out.open("x", encoding="ascii", newline="\n") as f:
        for key, t, level, cells, upper, target in sorted(report):
            print(key, *t, level, cells, upper, target, file=f)
    for p in rows:
        local = [r for r in report if r[0] == p["name"]]
        print(
            "PASS",
            p["name"],
            "jobs",
            len(local),
            "depth",
            max(v[2] for v in local),
            "cells",
            sum(v[3] for v in local),
            "min gap",
            min(v[5] - v[4] for v in local),
        )
    print(
        "PASS continuous",
        len(report),
        "cells",
        sum(v[3] for v in report),
        "report",
        signature(out),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--exe", type=Path, help="compiled verifier")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--fine", action="store_true")
    args = ap.parse_args()
    if not __debug__ or sys.version_info < (3, 11):
        raise SystemExit("Use Python 3.11+ with assertions enabled.")
    assert args.workers > 0
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    rows = json.loads((HERE / "tables.json").read_text(encoding="utf-8"))
    prepare(rows, dest, args.fine)
    if args.exe:
        run(rows, dest, args.exe.resolve(strict=True), args.workers)
    else:
        print("PASS Python checks only. Continuous verification requires --exe.")


if __name__ == "__main__":
    main()
