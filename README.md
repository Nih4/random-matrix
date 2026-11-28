# random-matrix

Simulation of Wigner's semicircle distribution using random matrices and Catalan numbers.

This is the code for my article <[**"When Physicists Gave Up and Rolled the Dice: Proof of the Semicircle Law by Counting Walks"** (Nov 21, 2026):](https://nikdoesmath.substack.com/p/when-physicists-gave-up-and-rolled)>

## Background

Random Matrix Theory was pioneered by Eugene Wigner in the 1950s. Physicists had run into a roadblock trying to study the nucleus of uranium-238, and with all its neutrons and protons, solving the Schrödinger equation directly was impossible. Wigner replaced the Hamiltonian matrix in use with a matrix filled with random noise, constrained by basic physical symmetries.

Interesting structure arises in large random matrices. For example, in the case of random matrices of +1 and −1, we obtain a well-known result in mathematics: Wigner's semi-circle law.

## The random matrix

Let M be an n × n symmetric matrix with independent entries which are +1 or −1 with probability 1/2. We define

```
A = M / √n
```

so that the eigenvalues of A remain O(1) as n increases.

## The proof in short (moment method)

The k-th moment of the distribution of eigenvalues is given by

```
m_k = (1/n) Tr(A^k)
```

Each term in the trace can be represented as a closed walk of length k. Since the entries have mean 0, odd k contribute nothing. For even k = 2m, the dominant survivors are trees where each edge is walked once forward and once backward. Each valid tree walk corresponds to a valid sequence of m matching brackets, and the number of those is the Catalan number

```
C_m = (1 / (m + 1)) · C(2m, m) = 1, 2, 5, 14, 42, …
```

So the k-th moments converge to 0 for odd k, and to C_{k/2} for even k, in the limit of increasing n. These are exactly the moments of the Wigner semi-circle distribution on [−2, 2]:

```
f(x) = (1 / 2π) √(4 − x²),   x ∈ [−2, 2]
```

Why [−2, 2]? Catalan numbers grow exponentially (like 4^m), so the scale of the eigenvalues becomes (4^m)^(1/2m) = 2. This growth rate is the reason the semicircle has radius 2.

The full argument, including the uniqueness step (Markov's inequality and Weierstrass), is in the article.

## The simulation

`wigner_semicircle.py` is a randomized simulation demonstrating the semicircle taking shape for increasing n values of 50, 200 and 1000 (made in Python).

### Running it

```
pip install numpy matplotlib
python wigner_semicircle.py
```

### Output

![Eigenvalue histograms for n = 50, 200 and 1000](semicircle_growth.png)

## References

1. Wigner, E. P. (1955). Characteristic vectors of bordered matrices with infinite dimensions. *Annals of Mathematics*, 62(3), 548–564.
2. Wigner, E. P. (1958). On the distribution of the roots of certain symmetric matrices. *Annals of Mathematics*, 67(2), 325–327.
3. Tao, T. (2010). 254A, Notes 4: The semi-circular law. <https://terrytao.wordpress.com/2010/02/02/254a-notes-4-the-semi-circular-law/>
