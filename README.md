- Professor: Paul A. Gagniuc
- Faculty: Faculty of Engineering in Foreign Languages (FILS)
- University: UPB
- Subject: BioInformatics
- Student: Pavel Denis-Iulian

---

# Log Likelihood Matrix (LLM)

`log_likelihood_matrix.py` reproduces the log likelihood matrix example from
Paul A. Gagniuc, *Algorithms in Bioinformatics: Theory and Implementation*
(Wiley, 2021).

## What it does

Two DNA sequences define two Markov models:

| Sequence | Model | Role |
|---|---|---|
| `s0 = ACGTATCGATTCGATATCATACACGTAT` | "+" | observed |
| `s1 = ACGTAATCCTATCTTACTATTCTACTCAGTCCC` | "-" | expected |

The script:

1. Builds the transition matrix **p** from `s0` and the transition matrix **b** from `s1`.
2. Combines them into the **log likelihood matrix** `L = log2(p / b)`.
3. Scores any new DNA sequence with `L`.

## How it works

**Transition probabilities**

```
Tr_ft = counts(D_ft) / counts(N_f)
```

- `f` is the "from" base (row) and `t` is the "to" base (column).
- `counts(D_ft)` is how many times the dinucleotide `ft` occurs in the sequence.
- `counts(N_f)` is how many times `f` is followed by any base. It is the row sum of the `D` counts, so every row of a transition matrix adds up to 1.
- The last base of a sequence starts no pair, so it is not counted in `N`.

Rows and columns are always in the order `A, C, G, T`. That is why both
sequences start with `ACGT` on the slide.

**Log likelihood matrix**

```
LLM_ft = log2( p_ft / b_ft )
```

- Positive value: the pair `ft` is more typical of the "+" model (`s0`).
- Negative value: the pair `ft` is more typical of the "-" model (`s1`).
- Near zero: the pair does not separate the two models.

**Handling zeros (as in the book)**

1. Probabilities are rounded to 2 decimals (round half up, so 0.125 becomes 0.13) before the matrices are combined.
2. Every 0 is replaced by `1e-18` before dividing. A cell with `p = 0` and `b > 0` gives a very large negative value (about -57), a cell with `b = 0` and `p > 0` gives a very large positive value (about +59), and a cell where both are 0 gives 0.

This is what produces the values such as -56.85 and 58.79 in the slide.

## Requirements

- Python 3
- NumPy (`pip install numpy`)

## Usage

```bash
python log_likelihood_matrix.py
```

Output: matrix p, matrix b, the log likelihood matrix L (these match the
slide), an unrounded version of L for comparison, and the scores of three
example sequences.

Expected L matrix:

| from \ to | A | C | G | T |
|---|---|---|---|---|
| A | -56.85 | -0.20 | -56.85 | 0.82 |
| C | 1.72 | -58.06 | 2.74 | -58.79 |
| G | 58.79 | 0.00 | 0.00 | -1.00 |
| T | 0.25 | -0.14 | 0.00 | -0.39 |

## Functions

| Function | Purpose |
|---|---|
| `transition_matrix(seq, decimals=2)` | Counts dinucleotides and returns the 4x4 transition probability matrix. Pass `decimals=None` for full precision. |
| `log_likelihood_matrix(p, b, eps=1e-18)` | Replaces zeros with `eps` and returns `log2(p / b)`. |
| `score(seq, llm)` | Sums the LLM value of every consecutive pair in `seq`. Positive: looks like `s0`. Negative: looks like `s1`. |
| `show(title, m)` | Prints a matrix with A/C/G/T labels. |

## Using it on your own data

```python
from log_likelihood_matrix import transition_matrix, log_likelihood_matrix, score

p = transition_matrix("your_plus_sequence")
b = transition_matrix("your_minus_sequence")
L = log_likelihood_matrix(p, b)

print(score("ACGTACGT", L))
```

Use sequences made only of `A`, `C`, `G`, `T` (uppercase).

## Notes

- Because of the `1e-18` stand-in, a single pair the model has never seen dominates a score. For example, `TTATAAT` scores about -55 because of its `A->A` pair.
- Rounding to 2 decimals matches the slide. Use `decimals=None` if you want unrounded probabilities.

## Reference

Paul A. Gagniuc. *Algorithms in Bioinformatics: Theory and Implementation*.
John Wiley & Sons, Hoboken, NJ, USA, 2021. ISBN 9781119697961.
