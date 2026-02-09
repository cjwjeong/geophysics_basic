import numpy as np
import matplotlib.pyplot as plt

# 소스 함수
def fdgaus(cutoff, dt, nt):
    w = np.zeros(nt, dtype=float)
    phi = 4.0 * np.arctan(1.0)

    a = phi * (5.0 * cutoff / 8.0) ** 2
    amp = np.sqrt(a / phi)

    for i in range(nt):
        t = i * dt
        arg = -a * t**2
        if arg < -32.0:
            arg = -32.0
        w[i] = amp * np.exp(arg)

    # find t0
    icut = 0
    for i in range(nt):
        if w[i] < 0.001 * w[0]:
            icut = i
            break
    t0 = icut * dt

    # derivative of Gaussian
    for i in range(nt):
        t = i * dt - t0
        arg = -a * t**2
        if arg < -32.0:
            arg = -32.0
        w[i] = -2.0 * np.sqrt(a) * a * t * np.exp(arg) / np.sqrt(phi)

    # normalize
    smax = np.max(np.abs(w))
    if smax > 0:
        w /= smax
    return w