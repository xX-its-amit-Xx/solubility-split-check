"""Command line: `solsplit fetch`, `solsplit run`."""
from __future__ import annotations

import argparse

from . import data, evaluate, report


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="solsplit", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch", help="download the table and verify its fingerprint")
    r = sub.add_parser("run", help="run the whole analysis and write results/")
    r.add_argument("--seeds", type=int, default=10)
    r.add_argument("--test-fraction", type=float, default=0.2)
    r.add_argument("--out", default="results")
    a = p.parse_args(argv)
    if a.cmd == "fetch":
        print(data.fetch())
        return 0
    res = evaluate.run_all(seeds=range(a.seeds), test_fraction=a.test_fraction)
    report.write(res, a.out)
    print(report.markdown(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
