import numpy as np
import matplotlib.pyplot as plt

n, t = 500, 2000
q = n / t
rng = np.random.default_rng()
X = rng.standard_normal((t, n))
M = X.T @ X / t
eig = np.linalg.eigvalsh(M)

lo, hi = (1 - np.sqrt(q))**2, (1 + np.sqrt(q))**2
xs = np.linspace(lo, hi, 500)
rho = np.sqrt((hi - xs) * (xs - lo)) / (2 * np.pi * q * xs)

plt.hist(eig, bins=50, density=True, alpha=0.6)
plt.plot(xs, rho, "r")
plt.show()