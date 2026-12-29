"""Run the calculations for x^2 + y^3 = z^13. See README.md for examples."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from difflib import unified_diff
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parent
CHECKS = ROOT / "checks"
RESULTS = ROOT / "results"
TASKS = ("traces", "fields", "centers", "sieve", "isogeny", "tangents")
LABELS = ("96a2", "864a1", "864b1", "864c1")


def execute(command, input_data="", environment=None):
    """Supply input explicitly so a batch GP process never waits at its prompt."""
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", **(environment or {}))
    result = subprocess.run(
        command, cwd=CHECKS, env=env, input=input_data,
        capture_output=True, text=True, encoding="utf-8",
    )
    # GP can report an error and still return zero.
    if result.returncode or result.stderr.strip():
        message = result.stderr or result.stdout[-800:]
        raise RuntimeError(f"Command failed: {' '.join(command)}\n{message}")
    return result.stdout.strip()


def independent_input():
    """Pass only the two arrays of rational coordinates to the alternative GP checks."""
    source = (CHECKS / "uniform.py").read_text(encoding="utf-8")
    rows = {}
    for node in ast.parse(source).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            name = getattr(node.targets[0], "id", None)
            if name in ("UNITS", "EXTRA"):
                rows[name] = ast.literal_eval(node.value)
    return f"unitsData={rows['UNITS']};\nextraData={rows['EXTRA']};\n"


def compare(output, filename, show):
    expected = (RESULTS / filename).read_text(encoding="utf-8").strip()
    if output != expected:
        changes = unified_diff(
            expected.splitlines(), output.splitlines(),
            fromfile=filename, tofile="computed", lineterm="",
        )
        raise ValueError("\n".join(changes))
    if show:
        print(output)
    print(f"PASS  {filename}", flush=True)


def certify_field(gp, i):
    """Run one independent GP process with the index from Table 2."""
    label = LABELS[i - 1]
    print(f"Certifying {label} ...", flush=True)
    start = monotonic()
    row = execute(gp + ["certify7.gp"], environment={"F13_CERT_LABEL": str(i)})
    print(f"  {label} ({monotonic() - start:.1f} s)  {row}", flush=True)
    return row


def class_groups(gp, certify, jobs):
    """Computation 2.4 uses the quotient certified by bnfcertify(b,1)."""
    filename = "class_certificates.log"
    if certify:
        # map returns the rows in label order, regardless of completion order.
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            indices = range(1, len(LABELS) + 1)
            rows = list(pool.map(lambda i: certify_field(gp, i), indices))
    else:
        print("Recorded bounds on class numbers (not recomputed):")
        rows = (RESULTS / filename).read_text(encoding="utf-8").splitlines()

    if len(rows) != len(LABELS):
        raise ValueError("Expected one certification result per field")
    for i, (label, row) in enumerate(zip(LABELS, rows, strict=True), 1):
        group, order = ("[2]", 2) if label == "864a1" else ("[]", 1)
        if row != f"{i} {group} quotient certificate=1":
            raise ValueError(f"Unexpected certification result for {label}: {row}")
        print(f"  {label}   class number divides {order}", flush=True)

    if certify:
        compare("\n".join(rows), filename, show=False)
    else:
        print("To repeat these four calculations, run python run.py fields --certify.")


def verify(task="all", *, certify=False, show=False, jobs=1):
    """Run a section or the full set of short checks. Certification is opt-in."""
    if task not in ("all", *TASKS):
        raise ValueError(f"Unknown task: {task}")
    if certify and task not in ("all", "fields"):
        raise ValueError("Use --certify with 'fields' or 'all'.")
    if jobs not in range(1, 5) or (jobs != 1 and not certify):
        raise ValueError("Use 1 to 4 jobs for class group certification only.")
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Run without -O and unset PYTHONOPTIMIZE.")
    gp = [os.environ.get("GP", "gp"), "-fq", "-s", "400M"]
    python = [sys.executable]
    selected = set(TASKS) if task == "all" else {task}

    if "traces" in selected:
        compare(execute(python + ["trace_check.py"]), "traces.log", show)
    if "fields" in selected:
        compare(execute(gp + ["fields.gp"]), "fields.out", show)
        compare(execute(gp + ["bridge.gp"]), "bridge.log", show)
    if "centers" in selected:
        compare(execute(python + ["centres96.py"]), "centres96.log", show)
    if "sieve" in selected:
        data = execute(gp + ["exterior_data.gp"])
        output = execute(python + ["exterior_check.py"], data)
        compare(output, "sieve_and_ranks.log", show)
    if "isogeny" in selected:
        compare(execute(python + ["dessin_check.py"]), "dessin.log", show)

    if selected & {"fields", "sieve", "tangents"}:
        data = independent_input()

        def alternative(filename):
            script = CHECKS / "independent" / filename
            return execute(gp, data + script.read_text(encoding="utf-8"))

        if selected & {"sieve", "tangents"}:
            compare(alternative("crosscheck.gp"), "crosscheck.log", show)
        if "sieve" in selected:
            blocks = alternative("local_blocks.gp")
            output = execute(python + ["independent/check_mixed.py"], blocks)
            compare(output, "mixed.log", show)
        if selected & {"fields", "tangents"}:
            compare(alternative("minors.gp"), "minors.log", show)

    if "fields" in selected:
        class_groups(gp, certify, jobs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("all", *TASKS), nargs="?", default="all")
    parser.add_argument("--show", action="store_true", help="print the computed values")
    parser.add_argument("--certify", action="store_true",
                        help="repeat the four long class group calculations (all or fields)")
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=1,
                        help="number of simultaneous GP certifications (default: 1)")
    args = parser.parse_args()
    if args.jobs != 1 and not args.certify:
        parser.error("Use --jobs with --certify.")
    if args.certify and args.task not in ("all", "fields"):
        parser.error("Use --certify with 'fields' or 'all'.")
    verify(args.task, certify=args.certify, show=args.show, jobs=args.jobs)
