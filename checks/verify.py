"""Recompute the paper's finite checks. Set GP to the PARI/GP executable."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
import os
import sys

ROOT = Path(__file__).resolve().parent
TASKS = ("traces", "fields", "centers", "sieve", "isogeny", "tangents")


def execute(command, input_data=None, environment=None):
    result = run(command, input=input_data, text=True, capture_output=True, cwd=ROOT,
                 env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", **(environment or {})))
    if result.returncode or any("***" in line and "Warning" not in line
                                for line in result.stderr.splitlines()):
        raise RuntimeError(f"Failed {command}\n{result.stderr}\n{result.stdout[-700:]}")
    return result.stdout.strip()


def verify(task="all", *, certify=False, show=False):
    """Compare the selected calculations with the saved transcripts."""
    if task not in ("all", *TASKS):
        raise ValueError(f"Unknown task: {task}")
    if certify and task not in ("all", "fields"):
        raise ValueError("Class-group certification is available for all or fields.")
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Run without -O and unset PYTHONOPTIMIZE.")
    gp = [os.environ.get("GP", "gp"), "-fq", "-s", "400M"]

    def compare(output, filename):
        if output != (ROOT / filename).read_text(encoding="utf-8").strip():
            raise ValueError(f"Unexpected transcript for {filename}\n{output}")
        if show:
            print(output)
        print("PASS", filename, flush=True)

    if task in ("all", "traces"):
        compare(execute([sys.executable, "trace_check.py"]), "traces.log")
    if task in ("all", "fields"):
        compare(execute(gp + ["fields.gp"]), "fields.out")
        compare(execute(gp + ["bridge.gp"]), "bridge.log")
    if task in ("all", "centers"):
        compare(execute([sys.executable, "centres96.py"]), "centres96.log")
    if task in ("all", "sieve"):
        data = execute(gp + ["exterior_data.gp"])
        compare(execute([sys.executable, "exterior_check.py"], data), "sieve_and_ranks.log")
    if task in ("all", "isogeny"):
        compare(execute([sys.executable, "dessin_check.py"]), "dessin.log")

    # Some independent checks serve two sections. Run each only once in "all".
    for script, transcript, groups in (
        ("crosscheck.py", "crosscheck.log", ("sieve", "tangents")),
        ("check_mixed.py", "results.log", ("sieve",)),
        ("minors.py", "minors.log", ("fields", "tangents")),
    ):
        if task == "all" or task in groups:
            compare(execute([sys.executable, str(ROOT / "independent" / script),
                             str(ROOT / "uniform.py")]), "independent/" + transcript)

    if certify:
        rows = []
        for label, candidate in enumerate(("[]", "[2]", "[]", "[]"), 1):
            row = execute(gp + ["certify7.gp"], environment={"F13_CERT_LABEL": str(label)})
            if row != f"{label} {candidate} quotient certificate=1":
                raise ValueError(row)
            rows.append(row)
            print("PASS class-group quotient", label, flush=True)
        compare("\n".join(rows), "class_certificates.log")
    elif task in ("all", "fields"):
        print("Class-group checks skipped. Use --certify for the complete run.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--certify", action="store_true",
                        help="also run all four class-group quotient certificates")
    verify(certify=parser.parse_args().certify)
