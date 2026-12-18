"""Draft command line interface for a local, read-only EEG dataset."""
import argparse
import json
from pathlib import Path
import sys
from .config import SUBJECTS, CONDITIONS
from .io import find_recording, validate_triplet

def inventory(root, subjects):
    rows = []
    for subject in subjects:
        for condition in CONDITIONS:
            item = {"subject": subject, "condition": condition}
            try:
                item.update(validate_triplet(find_recording(root, subject, condition)))
                expected = 60 if condition == "SED" else 300
                if abs(item["duration_seconds"] - expected) > 0.1:
                    raise ValueError(f"Duration differs from nominal {expected}s")
                item["status"] = "size-compatible"
            except (ValueError, OSError) as exc:
                item.update(status="needs review", error=str(exc))
            rows.append(item)
    return rows

def analyze(root, subjects, out):
    from .pipeline import run
    rows = inventory(root, subjects)
    if any(r["status"] != "size-compatible" for r in rows):
        raise ValueError("Inventory failed. Run inventory first and correct missing or incomplete recordings.")
    return run(root, subjects, out)

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("inventory", "analyze"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--data-root", type=Path, required=True)
        cmd.add_argument("--subjects", nargs="+", choices=SUBJECTS, default=list(SUBJECTS))
        if name == "analyze":
            cmd.add_argument("--out", type=Path, required=True)
    historical = sub.add_parser("historical")
    historical.add_argument("--archive", type=Path, default=Path("archive/original_2025"))
    historical.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "inventory":
            rows = inventory(args.data_root, args.subjects)
            print(json.dumps(rows, indent=2))
            return int(any(r["status"] != "size-compatible" for r in rows))
        if args.command == "historical":
            from .historical import export_historical
            export_historical(args.archive, args.out)
        elif args.command == "analyze":
            if len(set(args.subjects)) != len(args.subjects):
                raise ValueError("Duplicate subjects")
            analyze(args.data_root, args.subjects, args.out)
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, f"Error: {exc}\n")
    return 0

if __name__ == "__main__":
    sys.exit(main())
