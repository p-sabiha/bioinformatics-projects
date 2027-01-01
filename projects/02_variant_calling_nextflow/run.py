"""Run the same laptop-sized Nextflow graph with native, Conda or Docker tools."""

import argparse
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true", help="Preview the graph without inputs")
    parser.add_argument("--profile", choices=["conda", "docker"], help="Default uses tools on PATH")
    args = parser.parse_args()
    profiles = "test" if not args.profile else f"test,{args.profile}"
    command = ["nextflow", "run", "main.nf", "-profile", profiles, "-ansi-log", "false"]
    if args.dry_run:
        command.append("-preview")
    subprocess.run(command, cwd=Path(__file__).resolve().parent, check=True)


if __name__ == "__main__":
    main()
