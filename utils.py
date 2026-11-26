from collections import namedtuple
import numpy as np


Limits = namedtuple("Limits", ["lower", "upper"])
Constants = namedtuple("Limits", ["c_lower", "c_upper"])


def get_MLE(X, c, theta_is_rate=True):
    TTT = np.minimum(X, c).sum()
    R = np.sum(X < c)
    MLE = R / TTT if theta_is_rate else TTT / R
    return TTT, R, MLE
