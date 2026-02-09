import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import lil_matrix, csr_matrix

xmax = 1.0
dx = 0.003
nx = 333
zmax = 1.0
dz = 0.003
nz = 333
tmax = 0.6
dt = 0.00035
nt = 800
fmax = 25.0
vmax = 2.0  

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


N = nx * nz
M_diag = np.ones(N, dtype=float) * 2
M_diag[0] = 1
M_diag[-1] = 1
M_diag = M_diag * (dx**2)/(4*(vmax**2))


Ke = np.array([
    [ 4, -1, -2, -1],
    [-1,  4, -1, -2],
    [-2, -1,  4, -1],
    [-1, -2, -1,  4],
], dtype=float)


K = lil_matrix((N, N), dtype=float)

def node_id(ix, iz):
    return iz * nx + ix

for iz in range(nz - 1):
    for ix in range(nx - 1):
        n1 = node_id(ix,     iz)
        n2 = node_id(ix + 1, iz)
        n3 = node_id(ix,     iz + 1)
        n4 = node_id(ix + 1, iz + 1)

        nodes = [n1, n2, n3, n4]
        for i in range(4):
            for j in range(4):
                K[nodes[i], nodes[j]] += Ke[i, j]

K = csr_matrix(K)

w = fdgaus(fmax, dt, nt)

f = np.zeros(N, dtype=float)
src_ix = nx // 2
src_iz = 1
f[node_id(src_ix, src_iz)] = 1.0


u1 = np.zeros(N, dtype=float)  
u2 = np.zeros(N, dtype=float)  
seismogram = np.zeros((nx, nt), dtype=float)

rec_iz = 1  

for it in range(nt):
    Ku = K @ u2

    u3 = 2.0 * u2 - u1 - (dt**2) * (Ku - f * w[it]) / M_diag

    rec_line = u3[rec_iz * nx : (rec_iz + 1) * nx]
    seismogram[:, it] = rec_line

    u1, u2 = u2, u3



plt.figure(figsize=(10, 6))
plt.imshow(
    seismogram.T,            
    cmap='gray',
    vmin=np.percentile(seismogram, 1),
    vmax=np.percentile(seismogram, 99),
    extent=[0, (nx-1) * dx, tmax, 0]
)
plt.xlabel('Distance (x)')
plt.ylabel('Time (s)')
plt.title('2D Modeling Result)')
plt.colorbar(label='Amplitude')
plt.show()
