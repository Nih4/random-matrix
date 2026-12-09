# random-matrix

Random matrix theory in code: the Wigner semicircle law from simulation and Catalan-number counting, and the Marchenko-Pastur law tested on real stock-market data.

| Folder / file | What it is |
|---|---|
| `wigner_semicircle.py` | Part 1: simulation of the semicircle law (the article's code) |
| `rmt_moments.cpp` | Part 1: C++ check of the moments against the semicircle integral and Catalan numbers |
| `marchenko-pastur/` | Part 2: `mp_simulation.py` (MP on simulated noise) and `markets.py` (MP on NSE stock data), with their figures |
| `requirements.txt` | Python dependencies |

## Part 1: Wigner's semicircle law

Simulation of Wigner's semicircle distribution using random matrices and Catalan numbers.

This is the code for my article [**"When Physicists Gave Up and Rolled the Dice: Proof of the Semicircle Law by Counting Walks"** (Nov 21, 2026)](https://nikdoesmath.substack.com/p/when-physicists-gave-up-and-rolled).

### Background

Random Matrix Theory was pioneered by Eugene Wigner in the 1950s. Physicists had run into a roadblock trying to study the nucleus of uranium-238, and with all its neutrons and protons, solving the Schrödinger equation directly was impossible. Wigner replaced the Hamiltonian matrix in use with a matrix filled with random noise, constrained by basic physical symmetries.

Interesting structure arises in large random matrices. For example, in the case of random matrices of +1 and −1, we obtain a well-known result in mathematics: Wigner's semi-circle law.

### The random matrix

Let M be an n × n symmetric matrix with independent entries which are +1 or −1 with probability 1/2. We define

```
A = M / √n
```

so that the eigenvalues of A remain O(1) as n increases.

### The proof in short (moment method)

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

### The simulation

`wigner_semicircle.py` is a randomized simulation demonstrating the semicircle taking shape for increasing n values of 50, 200 and 1000 (made in Python).

### Running it

```
pip install -r requirements.txt
python wigner_semicircle.py
```

### Output

![Wigner semicircle output](wigner_semicircle.png)

## Part 2: Marchenko-Pastur law on real stock data

The semicircle law describes the eigenvalues of a symmetric random matrix. The object that actually appears in finance is a sample correlation matrix, whose eigenvalues follow the Marchenko-Pastur (MP) law when the data is pure noise. This part asks: **how much of a real stock correlation matrix is noise?** It tests this on 100 Indian (NSE) equities and checks the theory on simulated noise first.

| File | What it does |
|---|---|
| `marchenko-pastur/mp_simulation.py` | Simulates Gaussian data for q = 0.1, 0.25, 0.5, 1 and compares the eigenvalue histogram and the first three moments with the MP prediction. |
| `marchenko-pastur/markets.py` | Downloads daily prices, builds correlation matrices for 3, 5 and 10-year windows, compares the spectrum with MP, and analyses the eigenvalues that escape the bulk. |

### Background

For a T × N data matrix with iid entries of variance σ², let q = N/T. The eigenvalues of the sample correlation matrix fill the interval

```
[σ²(1 − √q)², σ²(1 + √q)²]
```

with density

```
ρ(x) = √((λ₊ − x)(x − λ₋)) / (2π q σ² x)
```

Real stock returns are not iid: the stocks share a common market factor. Eigenvalues that sit clearly above the MP upper edge are therefore evidence of genuine structure, while those inside the band are indistinguishable from noise.

`mp_simulation.py` also checks the moments. For σ² = 1 the first three are 1, 1 + q and 1 + 3q + q².

### Method (`markets.py`)

1. Download adjusted close prices with `yfinance` for 100 NSE stocks and compute daily log returns.
2. Build the N × N correlation matrix and its eigenvalues for each window length (3, 5 and 10 years).
3. **Fixed universe.** Prices are downloaded once and only stocks with complete data over the longest window are kept, so N is the same in every window and only T (and hence q) changes. Gaps of up to 5 days are forward-filled; stocks with more than 1% filled days are dropped.
4. **Corrected bulk.** With σ² = 1 the MP band is wrong here, because the market mode alone holds about 28% of the total variance. The script removes only the largest eigenvalue, refits σ² = (N − λ₁)/(N − 1), uses q_eff = (N − 1)/T, and counts the eigenvalues above the resulting upper edge (including λ₁) as k. Removing outliers and refitting iteratively does not converge on this data: σ² keeps shrinking until almost no bulk is left, so a single correction is used.
5. **Shuffled control.** Each stock's return series is permuted independently (200 runs, pooled). This keeps each stock's own distribution but destroys cross-correlations, so the control spectrum should fall inside the σ² = 1 MP band. If it doesn't, the pipeline has a bug.
6. **Eigenvectors.** For the outlier eigenvectors, the script prints the largest loadings and the inverse participation ratio IPR = Σ vᵢ⁴ (1/N for a perfectly flat vector, about 3/N for a random delocalised one, larger when localised on a few stocks).

### Results

| Window | N | T | q | k | λ₁ | λ₂ | fitted σ² | upper edge |
|---|---|---|---|---|---|---|---|---|
| 3 years | 100 | 740 | 0.135 | 11 | 29.5 | 5.8 | 0.712 | 1.33 |
| 5 years | 100 | 1236 | 0.081 | 12 | 28.4 | 5.3 | 0.723 | 1.19 |
| 10 years | 100 | 2470 | 0.040 | 13 | 28.2 | 4.5 | 0.725 | 1.04 |

![3-year spectrum](marchenko-pastur/figures/market_mp_3_year.png)
![5-year spectrum](marchenko-pastur/figures/market_mp_5_year.png)
![10-year spectrum](marchenko-pastur/figures/market_mp_10_year.png)

![MP simulation](marchenko-pastur/figures/mp_simulation.png)

**Shuffled control.** The control stays essentially inside the σ² = 1 MP band: only 0.2% of shuffled eigenvalues fall outside it, and the largest is just above the edge (1.90 vs 1.87, 1.70 vs 1.65, 1.48 vs 1.44), as expected at finite N. The pipeline behaves correctly on noise.

**Market mode.** One eigenvalue (λ₁ ≈ 28 to 29) is far outside the band in every window and holds about 28% of the total variance. Its eigenvector has nearly equal positive loadings on all stocks (about 0.13 to 0.14, against 1/√N = 0.10), which identifies it as the market mode. It barely changes across windows.

**Sector factors.** The next outliers are sector factors. In the 3 and 5-year windows, λ₂ and λ₃ both load on IT (Infosys, TCS, HCL, Tech Mahindra, Coforge) and λ₄ on pharma (Lupin, Sun, Cipla, Dr Reddy's, Aurobindo). In the 10-year window, λ₂ is IT, λ₃ is pharma, and λ₄ has IT and pharma with opposite signs.

**Noise level and edge.** After removing the market mode, the fitted σ² is stable at about 0.72. Between 11 and 13 eigenvalues exceed the corrected edge, but the smallest of these sit close to it (for example 1.33 against an edge of 1.329 in the 3-year window), so k is approximate.

**Bulk vs MP.** The bulk is wider than MP predicts. The number of non-outlier eigenvalues below the corrected lower edge is 23, 28 and 35 (of about 88) for the 3, 5 and 10-year windows. Sampling noise shrinks as T grows, so the MP band narrows while these eigenvalues do not move with it, which points to real weak correlation structure at the low end and not just noise. The IPR of the bulk eigenvectors (0.047 to 0.067) is above the random-vector value 3/N = 0.030, consistent with some bulk eigenvectors concentrating on small groups of related stocks.

### Limitations

- **Survivorship bias.** Only stocks that exist for the whole window are kept, and the list of stocks was picked by hand, not drawn from an index at the start of the period.
- **MP assumes iid data.** Real returns have fat tails, volatility clustering and correlations that change over time, so some mismatch with MP is expected even apart from genuine structure.
- **Small N.** With 100 stocks, the edge of the spectrum is smeared (finite-size fluctuations), so an eigenvalue just above the edge is weak evidence and k should be read as approximate.
- **Crude noise-level fit.** σ² is fitted by removing only the market mode, which is a simple correction. Fitting the MP density to the whole bulk would be more careful.
- **Window effects.** Crash periods inside a window (for example March 2020) raise the market eigenvalue, so differences across windows mix window length with which events are included.

### Running it

```
pip install -r requirements.txt
cd marchenko-pastur
python mp_simulation.py
python markets.py
```

`markets.py` needs an internet connection. It uses today's date as the end of the sample, so numbers change from run to run unless you pin `now` to a fixed date near the top of the script. The results above are from a run on 9 Dec 2026.

## References

1. Wigner, E. P. (1955). Characteristic vectors of bordered matrices with infinite dimensions. Annals of Mathematics, 62(3), 548–564.
2. Wigner, E. P. (1958). On the distribution of the roots of certain symmetric matrices. Annals of Mathematics, 67(2), 325–327.
3. Tao, T. (2010). 254A, Notes 4: The semi-circular law. https://terrytao.wordpress.com/2010/02/02/254a-notes-4-the-semi-circular-law/
4. Marchenko, V. A. and Pastur, L. A. (1967). Distribution of eigenvalues for some sets of random matrices. Mat. Sb. 72.
5. Laloux, L., Cizeau, P., Bouchaud, J.-P. and Potters, M. (1999). Noise dressing of financial correlation matrices. Physical Review Letters, 83.
6. Plerou, V. et al. (1999). Universal and nonuniversal properties of cross correlations in financial time series. Physical Review Letters, 83.
