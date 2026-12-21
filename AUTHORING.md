# Authoring guide

This is the contract every module in `modules/` follows. It exists so the curriculum reads as one book rather than thirty-one separate documents.

## The reader

One specific person: a PhD-level geophysicist. They are fluent in the wave equation, Fourier analysis, Green's functions, ray theory and eikonal methods, normal modes of the Earth, spherical harmonics, scattering and the Born approximation in seismic imaging, inverse theory, linear algebra, PDEs, complex analysis and numerical methods. They have not studied quantum mechanics formally.

Fourier analysis is second nature to them. Green's functions they know at working level (Helmholtz and wave-equation Green's functions, representation theorems) and want developed in depth. Wherever a Green's function, propagator or resolvent appears, treat it fully: boundary conditions and the $i\epsilon$ prescription (retarded, advanced, Feynman), the resolvent $(E-\hat H)^{-1}$ and its analytic structure (poles as bound states, cuts as continua, second-sheet poles as resonances), spectral representations, Dyson's equation and self-energies, and the link back to the classical Green's functions they already use.

Consequences:

- Do not explain what a Fourier transform, an eigenvalue problem or a Green's function is. Do explain what is physically new in the quantum setting.
- Use wave-physics analogies where they are exact or genuinely illuminating, and say precisely where each analogy breaks. A forced analogy is worse than none.
- Derive results. State assumptions. Give orders of magnitude with real numbers. Never write "it can be shown that" for a step the module depends on; either show it or cite a specific section of a specific reference.
- Tone: a graduate text written by someone who respects the reader. No hype, no filler, no motivational language.

## Files in each module

```
modules/NN-slug/
  README.md      lecture notes (the main text)
  problems.md    problem set
  solutions.md   full worked solutions
  code/          Python scripts (percent-format, runnable as notebooks)
  figures/       PNGs produced by the scripts, embedded in README.md
```

## README.md structure

Use exactly these top-level sections, in this order:

1. `# Module NN: Title`
2. `## Overview` — what the module covers and why it matters, in two or three paragraphs. Then **Prerequisites** (earlier modules by number) and **Learning objectives** (a list of things the reader will be able to *do*).
3. `## Bridge from wave physics` — the honest map between this topic and what a geophysicist already knows, including where the map fails. Omit this section only if there is truly nothing to say; from module 18 on it may be short.
4. Theory sections, numbered `## 1. ...`, `## 2. ...` and so on. This is the bulk of the module. Typical length of the whole README: 6,000–10,000 words.
5. `## Worked examples` — three to five problems solved in full in the text, each with a real physical system and real numbers where the topic allows it.
6. `## Applications` — where this physics is used: experiments, devices, measurements, technology, and geophysical instruments where relevant. Be specific (name the experiment, the numbers, the year).
7. `## Computational lab` — what each script in `code/` does, what to look for in its output, and suggested modifications. Embed the figures.
8. `## Common pitfalls` — misconceptions and errors experts in neighbouring fields make.
9. `## Summary` — a table of the key equations with a one-line meaning for each.
10. `## Further reading` — specific chapters of specific textbooks, and key papers with authors, year, journal and arXiv number where one exists. Cite only works you are certain exist, with details you are certain of. If unsure of a detail, omit the detail rather than guess.

## The variable-definition rule

This is the reader's most important requirement.

After **every** displayed equation that introduces a symbol, add a `**Symbols**` block defining each new symbol with its meaning and units:

```markdown
$$
i\hbar\,\frac{\partial \psi}{\partial t} = -\frac{\hbar^2}{2m}\nabla^2\psi + V(\mathbf{x})\,\psi
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi(\mathbf{x},t)$ | wavefunction; $\lvert\psi\rvert^2$ is probability density | $\text{m}^{-3/2}$ |
| $V(\mathbf{x})$ | potential energy | J |
```

A bulleted list is fine for one or two symbols. Symbols in `modules/notation.md` and symbols already defined earlier in the same module need not be repeated, but when in doubt, repeat. In natural-unit modules give the mass dimension (for example "mass dimension 1") in the Units column.

## Mathematics formatting

The site is rendered by MkDocs with MathJax, and the files are also read on GitHub.

- Inline math: `$...$`. Display math: `$$` on its own line, the equation, `$$` on its own line, with a blank line before and after the block.
- Never put a literal `|` inside math in a table cell; it breaks the table. In tables write `\lvert`, `\rvert`, `\vert`, `\langle`, `\rangle`. Outside tables `|\psi\rangle` is fine.
- Use only standard LaTeX/AMS commands. No custom macros, no `\ket`, `\bra`, `\braket`, no `\newcommand`. Write `\lvert\psi\rangle` or `|\psi\rangle`, `\langle\phi\vert\psi\rangle`.
- Multi-line derivations: `\begin{aligned} ... \end{aligned}` inside `$$`.
- Do not start a line inside display math with `+`, `-`, `*` or `=` followed by a space at column 0 in a way Markdown could read as a list or heading; indent continuation lines by two spaces if needed.
- Number equations by hand as `\tag{3.2}` (section.equation) only for equations referred to later.
- Feynman slash: `\not{p}`. Bold vectors: `\mathbf{x}`. Operators: `\hat{H}` in modules 00–12.

## problems.md and solutions.md

- 10–14 problems per module, each marked ★, ★★ or ★★★ (see `modules/notation.md`).
- At least three problems per module must be set in a real system with real numbers: an actual atom, device, experiment, material or measurement.
- At least two problems per module must be computational, extending the scripts in `code/`.
- At least one problem per module asks the reader to explain or criticise rather than calculate.
- Each problem states what is given, defines its symbols, and says what form the answer should take.
- `solutions.md` gives complete solutions with the reasoning, intermediate steps and numerical answers with units. Not just final answers. Headings must match the problem numbers.

## Code

- Two to four scripts per module in `code/`, named `01_descriptive_name.py`, `02_...`.
- Percent format: cells separated by `# %%`, markdown cells as `# %% [markdown]`. They run as plain scripts and open as notebooks in VS Code or via jupytext.
- Each script begins with a docstring: what it computes, the equations it uses (by README equation number where possible), and what to expect.
- Use only numpy, scipy, matplotlib, sympy, qutip and the standard library.
- Headless: do not call `plt.show()`. Save figures with
  `FIG = Path(__file__).resolve().parent.parent / "figures"; FIG.mkdir(exist_ok=True)` and `fig.savefig(FIG / "name.png", dpi=150, bbox_inches="tight")`.
- Self-checking: where an analytic result exists, compute it and `assert` agreement to a stated tolerance, and print the comparison. A script that runs without error has therefore verified something.
- Deterministic (seeded) and fast: under 60 seconds each on a laptop.
- Define every variable with a comment giving units. Use physical units and real constants (`scipy.constants`) where the problem is physical.
- Run every script from the repo root with `.venv/bin/python modules/NN-slug/code/01_name.py` and fix it until it passes before finishing.

## Accuracy

- Check dimensions of every equation. Check limiting cases. Check signs against `modules/notation.md`.
- Numerical values of constants and experimental results must be correct to the precision quoted. If you are not sure of a number, compute it or give it to fewer digits.
- For results after about 2020, and for anything described as current or state of the art, say what year the statement refers to. Distinguish established results from claims that are contested or preliminary.
- Present contested interpretive questions (measurement problem, quantum gravity, and so on) even-handedly: say what is established, what is believed by most practitioners, and what is open.

## Cross-references

Refer to other modules as "Module 07" and link with a relative path: `[Module 07](../07-approximation-methods/README.md)`. The full list of modules and their scope is in `modules/index.md`.
