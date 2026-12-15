"""Check the archived run and its correspondence with the current GP inputs."""
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RUN = ROOT / "class-group"
CHECKS = ROOT.parent / "checks"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    manifest = json.loads((RUN / "out/manifest.json").read_text(encoding="utf-8"))
    status = manifest["run"]
    require(status["status"] == "completed" and status["exit_status"] == 0,
            "Incomplete run")
    for section, expected in (
        ("input_artifacts", {"fields.gp", "certify7.gp", "verify43.py"}),
        ("outputs", {"out/stdout.txt", "out/stderr.txt"}),
    ):
        entries = manifest[section]
        require(len(entries) == len(expected) and {e["path"] for e in entries} == expected,
                f"Unexpected file list in {section}")
        for entry in entries:
            path = RUN / entry["path"]
            digest = sha256(path.read_bytes()).hexdigest()
            require(digest == entry["sha256"], f"Digest mismatch for {path.name}")
            if section == "input_artifacts":
                require(digest == entry["sha256_after"], f"Input changed during run: {path.name}")
            if path.suffix == ".gp":
                require(path.read_bytes() == (CHECKS / path.name).read_bytes(),
                        f"Current GP file differs from archive: {path.name}")
    require((RUN / "out/stderr.txt").read_bytes() == b"", "Nonempty error log")
    print("PASS archived inputs, outputs and current GP files")

    lines = (RUN / "out/stdout.txt").read_text(encoding="utf-8").splitlines()
    fields = [line for line in lines if " signature " in line]
    results = [line for line in lines if " quotient certificate=" in line]
    reference = (CHECKS / "fields.out").read_text(encoding="utf-8").splitlines()
    require(len(lines) == 8 and len(fields) == 4 and fields == reference,
            "Field transcript mismatch")
    expected = [f"{i} {group} quotient certificate=1"
                for i, group in enumerate(("[]", "[2]", "[]", "[]"), 1)]
    recorded = (CHECKS / "class_certificates.log").read_text(encoding="utf-8").splitlines()
    require(sorted(results) == recorded == expected, "Class-group transcript mismatch")
    print("PASS four field records and four recorded quotient results")
    print("No class-group computation was run.")


if __name__ == "__main__":
    main()
