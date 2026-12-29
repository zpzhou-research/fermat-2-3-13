# fermat-2-3-13

Computations for Zhong-Peng Zhou, *The equation x² + y³ = z¹³ and rational points on four twists of X(13)*.
The paper is distributed separately.

Theorem 1.2 determines all rational points on the four twists $X_E(13)$.
There are three for 96a2 and one each for 864a1, 864b1 and 864c1.
Computation 2.9 leaves seven tuples of line coordinates. Recovering the markings in Proposition 2.10 rules out one tuple, leaving six residue disks at 7.
Proposition 6.1 uses the tangent calculations to show that the center is the only rational point in each disk.
Only the center for 864b1 yields non-trivial primitive solutions, namely $(\pm3,-2,1)$.

Start with one of the [six notebooks](#read-one-calculation) for a worked example, or use [run.py](run.py) to reproduce the computations.

## Repository layout

| Path | Purpose |
|---|---|
| [run.py](run.py) | Runs the selected computations and compares the output with the recorded values. |
| [checks/](checks/) | Python and PARI/GP programs that perform the calculations used in the proofs. The [guide](checks/README.md) explains what each program establishes. |
| [checks/independent/](checks/independent/) | Separate implementations of selected calculations, including the unit and tangent minors and the local sieve. |
| [results/](results/) | Reference outputs, including the four class group certification results. |
| [Notebooks](#read-one-calculation) | Six worked examples in the repository root, numbered to match the paper. |

## First example

From the repository root, run

```sh
python run.py traces --show
```

This counts points on elliptic curves over $\mathbf F_7$.
In the first row, `7 1 -4 [0, 2]`, the entries give the prime, the index of 96a2 in Table 1, its Frobenius trace and the residues of $j$ allowed by the trace test for a point on that twist.
This example needs only Python.

## Reproduce the computations

Use **Python 3.10 or later** with assertions enabled and **PARI/GP** on your path.
The Python scripts use only the standard library.
The reference environment is Python 3.12.16 and PARI/GP 2.19.1 on Linux.
Use `python3` in place of `python` if necessary. To choose a particular GP executable, set the environment variable `GP` to its full path.

For the full verification described in the paper, run the following command from the repository root.

```sh
python run.py all --certify
```

This runs the nine short checks and recomputes the four class group certificates in Computation 2.4.
A successful full run ends with `PASS  class_certificates.log`.

**Short checks.** To repeat the nine short calculations and read the recorded class number bounds without recomputing them, run

```sh
python run.py all
```

The driver compares the computed outputs with the files in [results](results/).
Each match prints a `PASS` line. If an output differs, the driver shows the difference and stops.
A different PARI/GP version may change the choice of generator or the printed form of a polynomial.

**Class groups.** To repeat the field checks and recompute the [four certificates](results/class_certificates.log) separately, run

```sh
python run.py fields --certify
```

By default the four fields are processed one at a time.
To run the entire supplement with the four certifications in parallel, use

```sh
python run.py all --certify --jobs 4
```

Choose `--jobs 1` to `--jobs 4` according to available memory. Each GP process requests a 400 MB stack.
The driver reports the label, elapsed time and GP output as each field finishes.
It compares the four rows with the recorded results in Table 2 order.
The full run took about eight minutes with four concurrent GP processes on the reference Linux system.

## Read one calculation

Run `python run.py` followed by a task name below. Add `--show` to see the values.
Each notebook starts with a worked example. In Jupyter, start a fresh Python kernel in this directory and run the cells in order.

| Paper | Task and notebook | What to check |
|---|---|---|
| Lemma 2.1 | [traces](2.1_traces.ipynb) | Frobenius traces and possible residues of j modulo 7 |
| Table 2, Computation 2.4 | [fields](2.4_fields.ipynb) | Four fields of degree 14, explicit units and the class number bounds |
| Lemma 2.7 | [centers](2.7_centers.ipynb) | Two further centers on 96a2 from successive isogenies of degree two |
| Computation 2.9, Proposition 2.10 | [sieve](2.9_sieve.ipynb) | Seven surviving tuples modulo 49 and six residue disks modulo 7 |
| Lemma 3.3 | [isogeny](3.3_isogeny.ipynb) | The class sum and degree of the isogeny for each of three conjugacy classes |
| Computation 5.3, Proposition 6.1 | [tangents](5.3_tangents.ipynb) | Six nonzero determinants modulo 7 |

## Citation and license

See [CITATION.cff](CITATION.cff) for the paper citation.
The [MIT License](LICENSE) applies to the Python and PARI/GP source files and the code cells in the notebooks.
The explanatory text and recorded outputs are excluded from this grant.

Copyright © 2026 Zhong-Peng Zhou.
