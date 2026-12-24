"""Generate the clean IJulia notebook from the marked Julia script. Standard library only."""
import argparse
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def notebook():
    script = (HERE / "review.jl").read_text(encoding="utf-8")
    leading, *parts = re.split(r"^# %%( \[markdown\])?\n", script, flags=re.MULTILINE)
    if leading or not parts:
        raise ValueError("Begin the script with a cell marker")
    cells = []
    for marker, body in zip(parts[::2], parts[1::2]):
        source = body.rstrip("\n")
        if marker:
            lines = source.splitlines()
            if any(line != "#" and not line.startswith("# ") for line in lines):
                raise ValueError(f"Uncommented text in Markdown cell {len(cells) + 1}")
            source = "\n".join(line[2:] for line in lines)
        kind = "markdown" if marker else "code"
        key = hashlib.sha256(f"{kind}\n{source}".encode()).hexdigest()[:12]
        cell = dict(id=key, cell_type=kind, metadata={}, source=source.splitlines(keepends=True))
        if not marker:
            cell.update(execution_count=None, outputs=[])
        cells.append(cell)
    return dict(
        cells=cells,
        metadata=dict(
            kernelspec=dict(display_name="Julia 1.13", name="julia-1.13", language="julia"),
            language_info=dict(name="julia", file_extension=".jl", mimetype="application/julia"),
        ),
        nbformat=4,
        nbformat_minor=5,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if the notebook is out of date")
    target = HERE / "review.ipynb"
    text = json.dumps(notebook(), ensure_ascii=False, indent=1) + "\n"
    if parser.parse_args().check:
        if target.read_text(encoding="utf-8") != text:
            raise SystemExit("Run python3 examples/build_review.py to update the notebook")
    else:
        target.write_text(text, encoding="utf-8")
