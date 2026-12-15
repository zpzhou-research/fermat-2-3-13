"""Run the computational supplement from the command line or a notebook."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

from checks.verify import TASKS, verify as compute


def verify(task="all", *, certify=False, show=False):
    """Check the archived run where relevant and recompute the requested results."""
    if task == "record" and certify:
        raise ValueError("Use 'python run.py fields --certify' for a fresh certification.")
    if task in ("all", "fields", "record"):
        script = Path(__file__).resolve().parent / "records" / "check_record.py"
        output = subprocess.check_output([sys.executable, str(script)], text=True)
        print("Archived class-group run", flush=True)
        print(output.rstrip(), flush=True)
    if task != "record":
        compute(task, certify=certify, show=show)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("all", *TASKS, "record"), nargs="?", default="all")
    parser.add_argument("--certify", action="store_true",
                        help="repeat the four longer class-group computations (all or fields)")
    parser.add_argument("--show", action="store_true", help="also display the comparison data")
    args = parser.parse_args()
    if args.certify and args.task not in ("all", "fields"):
        parser.error("--certify requires 'all' or 'fields'")
    verify(args.task, certify=args.certify, show=args.show)


if __name__ == "__main__":
    main()
