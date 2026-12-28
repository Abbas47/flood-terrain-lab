import argparse
from .terrain import demo, run
from .comparison import compare


def main():
    p = argparse.ArgumentParser(description="D8 catchment and SCS-CN event runoff screening")
    sub = p.add_subparsers(dest="command", required=True)
    d = sub.add_parser("demo")
    d.add_argument("--output", default="demo-output")
    r = sub.add_parser("run")
    r.add_argument("--dem", required=True)
    r.add_argument("--output", required=True)
    r.add_argument("--outlet-row", required=True, type=int)
    r.add_argument("--outlet-col", required=True, type=int)
    r.add_argument("--rainfall-mm", type=float, help="Omit with --curve-number for terrain only")
    r.add_argument("--curve-number", type=float)
    r.add_argument("--snap-cells", type=int, default=0, help="Move the outlet to the largest accumulation within N cells")
    c = sub.add_parser("compare", help="Evaluate paired DEM/survey CSV samples with explicit splits")
    c.add_argument("--csv-path", required=True)
    c.add_argument("--output", required=True, help="New JSON file path")
    a = vars(p.parse_args())
    command = a.pop("command")
    {"demo": demo, "run": run, "compare": compare}[command](**a)


if __name__ == "__main__":
    main()
