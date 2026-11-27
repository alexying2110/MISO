"""Posterior means and Bayesian credible intervals of MISO Psi samples.

Behaviour is kept identical to MISO 0.5.4, including two quirks (BUGS.md #8):
the interval code sorts the caller's sample columns *in place*, and the
posterior mean is computed afterwards (i.e. over the sorted columns). In the
two-isoform branch ``confidence_level`` is not forwarded (always 0.95).
"""
from typing import List, Sequence

import numpy as np

from misopy.py2compat import py2_round

__all__ = ["format_credible_intervals", "compute_credible_intervals",
           "compute_multi_iso_credible_intervals"]


def format_credible_intervals(event_name: str, samples: np.ndarray,
                              confidence_level: float = 0.95) -> List[str]:
    """[event_name, mean, ci_low, ci_high] as "%.2f" strings.

    For more than two isoforms each field is a comma-separated list over
    isoforms; for two isoforms only isoform 1 (Psi) is reported.
    """
    num_samples, num_isoforms = np.shape(samples)
    if num_isoforms > 2:
        cred_interval = compute_multi_iso_credible_intervals(
            samples, confidence_level=confidence_level)
        lows = ",".join("%.2f" % ci[0] for ci in cred_interval)
        highs = ",".join("%.2f" % ci[1] for ci in cred_interval)
        posterior_mean = ",".join("%.2f" % val for val in np.mean(samples, 0))
        return [event_name, posterior_mean, lows, highs]
    cred_interval = compute_credible_intervals(samples)
    posterior_mean = np.mean(samples, 0)[0]
    return [event_name, "%.2f" % posterior_mean,
            "%.2f" % cred_interval[0], "%.2f" % cred_interval[1]]


def compute_credible_intervals(samples: np.ndarray,
                               confidence_level: float = .95) -> List[float]:
    """Equal-tailed credible interval (Chen and Shao 1998) of Psi samples.

    ``samples`` is an N-vector, or an Nx2 matrix whose first column is used.
    The bounds are the round((alpha/2) n)-th and round((1-alpha/2) n)-th
    smallest samples, with Python 2 rounding (halves away from zero).
    Note: sorts the (first column of the) input in place.
    """
    if samples.ndim == 2:
        samples = samples[:, 0]
    num_samples = len(samples)
    alpha = 1 - confidence_level
    lower_bound_indx = int(py2_round((alpha / 2) * num_samples)) - 1
    upper_bound_indx = int(py2_round((1 - alpha / 2) * num_samples)) - 1
    assert lower_bound_indx > 0
    assert upper_bound_indx > 0
    samples.sort()
    return [samples[lower_bound_indx], samples[upper_bound_indx]]


def compute_multi_iso_credible_intervals(multi_iso_samples: np.ndarray,
                                         confidence_level: float = 0.95
                                         ) -> Sequence[List[float]]:
    """Credible interval of every isoform column of an NxM samples matrix."""
    num_samples, num_isoforms = np.shape(multi_iso_samples)
    return [compute_credible_intervals(multi_iso_samples[:, iso_num],
                                       confidence_level=confidence_level)
            for iso_num in range(num_isoforms)]
