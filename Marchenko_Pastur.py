import numpy as np
import matplotlib.pyplot as plt

p, n = 1000, 2000
gamma = p / n
sigma = 1.0

X = np.random.normal(0, sigma, size=(p, n))
S = (X @ X.T) / n
eigenvalues = np.linalg.eigvalsh(S)

lambda_min = sigma**2 * (1 - np.sqrt(gamma))**2
lambda_max = sigma**2 * (1 + np.sqrt(gamma))**2
x = np.linspace(lambda_min, lambda_max, 500)
mp_pdf = np.sqrt((lambda_max - x) * (x - lambda_min)) / (2 * np.pi * sigma**2 * gamma * x)

plt.hist(eigenvalues, bins=60, density=True, alpha=0.6, label="Empirical Eigenvalues")
plt.plot(x, mp_pdf, "r-", lw=2, label="Marchenko–Pastur PDF")
plt.title(f"Marchenko–Pastur Law (γ = {gamma})")
plt.xlabel("Eigenvalue (λ)")
plt.ylabel("Density")
plt.legend()
plt.savefig("figures/mp_simulation.png", dpi=150)