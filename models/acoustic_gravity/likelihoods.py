import numpy as np 
from scipy.signal import hilbert


def sigma_linear(v, b): 
    if np.min(v) + b < 0:
        raise ValueError("b too small: scaled signal is negative")
    return v + b

def sigma_signsensitive(v, b):
    pos = v >= 0
    raw = np.empty_like(v)
    raw[pos] = v[pos] + 1.0 / b
    raw[~pos] = (1.0 / b) * np.exp(b * v[~pos])
    return raw

def sigma_softplus(v, b):
    return np.logaddexp(0.0, b * v)

def sigma_envelope_exp(v, b):
    env = np.abs(hilbert(v))
    return np.exp(b * env)

class WassersteinLoglike:
    """Wasserstein log-likelihood.
    `sigma` is a scaling function"""

    def __init__(self, data, sigma, lam=1.0, b=1.0, n_quantiles=200):
        self.data = np.asarray(data, dtype=float).ravel()
        self.sigma = sigma
        self.lam = lam
        self.b = b
        self.n_quantiles = n_quantiles

    def _density(self, x):
        raw = self.sigma(x, self.b)
        return raw / raw.sum()

    def _quantile_function(self, density):
        cdf = np.cumsum(density); cdf = cdf / cdf[-1]
        t = np.arange(len(density), dtype=float)
        u = (np.arange(self.n_quantiles) + 0.5) / self.n_quantiles
        return np.interp(u, cdf, t)

    def loglike(self, x):
        x = np.asarray(x, dtype=float).ravel()
        try:
            p, q = self._density(x), self._density(self.data)
        except ValueError:
            return -np.inf    # likelihood 0: the scaling is not valid for this signal
        Fx, Fd = self._quantile_function(p), self._quantile_function(q)
        #plt.plot(Fx-Fd)
        #plt.show()
        return -self.lam * np.sum((Fx - Fd) ** 2) / self.n_quantiles

class MultiSensorLoglike:
    """likelihoods: a list of length n_sensors likelihoods, each already
    constructed with its own sensor's reference data."""
    def __init__(self, likelihoods, n_sensors):
        self.likelihoods = likelihoods
        self.n_sensors = n_sensors

    def loglike(self, x):
        x = np.asarray(x, dtype=float).ravel()   # <- use the argument, not a stored copy
        return sum(like.loglike(x[i::self.n_sensors]) for i, like in enumerate(self.likelihoods)) 
