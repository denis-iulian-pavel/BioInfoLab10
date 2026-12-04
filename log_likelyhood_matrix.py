"""
The log likelihood matrix (LLM) - Gagniuc, Algorithms in Bioinformatics (2021)

s0 -> "+" model (observed), s1 -> "-" model (expected)
Tr_ft = counts(D_ft) / counts(N_f)       (transition probability f -> t)
LLM   = log2( p_ft / b_ft )
"""
import numpy as np

s0 = "ACGTATCGATTCGATATCATACACGTAT"
s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"

BASES = "ACGT"                 # row/column order (that's why both sequences start with ACGT)
EPS = 1e-18                    # stands in for 0 so log2 never sees 0 (as in the book's values)


def transition_matrix(seq, decimals=2):
    """Count dinucleotides, divide each row by the number of times f starts a pair."""
    counts = np.zeros((4, 4))
    for f, t in zip(seq, seq[1:]):
        counts[BASES.index(f), BASES.index(t)] += 1       # counts(D_ft)
    row_totals = counts.sum(axis=1, keepdims=True)         # counts(N_f)
    tr = np.divide(counts, row_totals, out=np.zeros_like(counts), where=row_totals > 0)
    if decimals is None:
        return tr
    return np.floor(tr * 10**decimals + 0.5) / 10**decimals   # round half up (0.125 -> 0.13, as on the slide)


def log_likelihood_matrix(p, b, eps=EPS):
    """LLM = log2(p / b); zeros are replaced by eps first (0/0 therefore gives 0)."""
    p = np.where(p == 0, eps, p)
    b = np.where(b == 0, eps, b)
    return np.log2(p / b)


def score(seq, llm):
    """Sum the LLM value of every consecutive pair: >0 looks like s0 ('+'), <0 like s1 ('-')."""
    return sum(llm[BASES.index(f), BASES.index(t)] for f, t in zip(seq, seq[1:]))


def show(title, m, fmt="{:7.2f}"):
    print(f"\n{title}")
    print("      " + "".join(f"{c:>8}" for c in BASES))
    for base, row in zip(BASES, m):
        print(f"  {base}   " + "".join(f" {fmt.format(v)}" for v in row))


if __name__ == "__main__":
    # 2 decimals reproduces the slide exactly (the book computes with the rounded values)
    p = transition_matrix(s0, decimals=2)      # matrix p  (+)
    b = transition_matrix(s1, decimals=2)      # matrix b  (-)
    L = log_likelihood_matrix(p, b)            # matrix L

    show("Matrix p (+), observed", p)
    show("Matrix b (-), expected", b)
    show("Log likelihood matrix L", L)

    # same thing with full precision instead of rounded probabilities
    L_exact = log_likelihood_matrix(transition_matrix(s0, None), transition_matrix(s1, None))
    show("LLM with unrounded probabilities (small differences only)", L_exact)

    # scoring examples
    for x in ("ACGTATCG", "CGCGCG", "TTATAAT"):
        print(f"\nscore({x}) = {score(x, L):.2f}")