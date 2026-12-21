"""Rewrite the nav: block of mkdocs.yml from the modules that exist on disk,
using each page's first heading as its title."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MODS = ROOT / "modules"


def title(path: Path, fallback: str) -> str:
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("# "):
            return line[2:].strip()
    return fallback


def q(text: str) -> str:
    return '"' + text.replace('"', "'") + '"'


lines = ["nav:", "  - Syllabus: index.md", "  - Notation and conventions: notation.md"]
for d in sorted(p for p in MODS.iterdir() if p.is_dir() and re.match(r"\d\d-", p.name)):
    readme = d / "README.md"
    if not readme.exists():
        continue
    lines.append(f"  - {q(title(readme, d.name))}:")
    lines.append(f"      - {d.name}/README.md")
    for name, label in (("problems.md", "Problems"), ("solutions.md", "Solutions")):
        if (d / name).exists():
            lines.append(f"      - {label}: {d.name}/{name}")

cfg = ROOT / "mkdocs.yml"
text = cfg.read_text(encoding="utf-8")
text = re.sub(r"\nnav:\n(?:[ ]+.*\n)*", "\n", text)
cfg.write_text(text.rstrip("\n") + "\n" + "\n".join(lines) + "\n", encoding="utf-8")
print(f"nav written: {sum(1 for l in lines if l.endswith('README.md'))} modules")
