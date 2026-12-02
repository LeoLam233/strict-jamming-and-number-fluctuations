"""Compile both review PDFs with pdfLaTeX and resolve references."""

from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
out = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "build"
out.mkdir(parents=True, exist_ok=True)

for title in ("Short", "Long"):
    name = f"Torquato_{title}"
    for run in range(1, 5):
        result = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
             "-file-line-error", f"-output-directory={out}", f"{name}.tex"],
            cwd=ROOT, capture_output=True,
        )
        if result.returncode:
            print(result.stdout.decode(errors="replace")[-8500:])
            raise SystemExit(result.returncode)
        log = (out / f"{name}.log").read_text(errors="replace")
        rerun = re.search(r"Rerun (?:to|LaTeX)|Label\(s\) may have changed|undefined references", log)
        if run >= 2 and not rerun:
            break
    else:
        raise SystemExit(f"{name} did not resolve references")
    print(f"{name}: {run} runs. " + next(line for line in log.splitlines()
                                            if line.startswith("Output written on")))
    for line in log.splitlines():
        if re.search(r"Overfull|Warning|LaTeX Error", line):
            print(line)
