# fermat-2-3-13

Manuscript and computational supplement to Zhong-Peng Zhou, *On the generalized Fermat equation x² + y³ = z¹³*.

[Paper (PDF)](paper/fermat-2-3-13.pdf) · [LaTeX source](paper/fermat-2-3-13.tex) · [Bibliography](paper/reference.bib) · [Citation](CITATION.cff)

Open the notebook for the result you want to check. Each starts with a worked example and runs the corresponding checks against the saved output.

| Paper | File | Computation |
|---|---|---|
| Lemma 2.1 | [2.1_traces.ipynb](2.1_traces.ipynb) | Count points over the field of seven elements and find the allowed residues of j. |
| Table 2, Computation 2.4 | [2.4_fields.ipynb](2.4_fields.ipynb) | Check the four fields of degree 14, the unit ranks and the archived class-group results. |
| Lemma 2.7 | [2.7_centers.ipynb](2.7_centers.ipynb) | Construct the two additional centers on 96a2 by successive isogenies of degree two. |
| Computation 2.9, Proposition 2.10 | [2.9_sieve.ipynb](2.9_sieve.ipynb) | Test the local tuples modulo 49 and identify the extra candidate excluded by the Weil pairing. |
| Lemma 3.3 | [3.3_isogeny.ipynb](3.3_isogeny.ipynb) | Check the class sum and the degree of the isogeny for each of the three conjugacy classes. |
| Computation 5.3, Proposition 6.1 | [5.3_tangents.ipynb](5.3_tangents.ipynb) | Check the six tangent directions by nonzero minors modulo 7. |

## Recompute

From this directory, run

```sh
python run.py all
```

This runs the nine short comparisons and checks the archived class-group records.
Each match gives a `PASS` line. A failed check stops the run.
For one calculation replace `all` with `traces`, `fields`, `centers`, `sieve`, `isogeny` or `tangents`.
Add `--show` to display the computed values.

To **repeat the four longer class-group certifications** as well, run

```sh
python run.py all --certify
```

The [original run](records/class-group/out/stdout.txt) gave four successful quotient certifications.
The computed groups have orders 1, 2, 1 and 1, so none of their quotients has nonzero 7-torsion.
The command `python run.py record` checks only the saved inputs, outputs and hashes. It requires no PARI/GP installation.

Use Python 3.10 or later with assertions enabled and PARI/GP on the executable search path.
Use `python3` if that is the installed command. To specify another GP executable, set the environment variable `GP` to its path.
The command-line checks use the Python standard library. The reference run used Python 3.12.16 and PARI/GP 2.19.1 on Linux.
Other PARI/GP versions may choose different field generators or format the output differently.
To run a notebook interactively, use a Python 3 kernel in this directory and run its cells in order.

## Files

- [paper/](paper/) contains the paper, its source and the bibliography. To rebuild the paper, run `latexmk -pdf fermat-2-3-13.tex` inside that directory, or use pdfLaTeX, BibTeX and two further pdfLaTeX passes.
- [checks/](checks/) contains the Python and PARI/GP programs, their inputs and the reference transcripts. The [guide](checks/README.md) lists the files for each calculation.
- [checks/independent/](checks/independent/) gives alternative implementations of the local sieves and tangent checks.
- [records/](records/) contains the original class-group run, its manifest and the transcript of the nine short checks.
- [SHA256SUMS](SHA256SUMS) lists the distributed files. Run `sha256sum -c SHA256SUMS` before rebuilding or editing them.

## License

The [MIT License](LICENSE) applies to the Python and PARI/GP source files and to the code cells in the notebooks.
The manuscript, its LaTeX source, the bibliography, the explanatory text and the recorded outputs are excluded from this grant.

Copyright © 2026 Zhong-Peng Zhou.
