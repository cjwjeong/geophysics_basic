import numpy as np
import matplotlib

# 저장만 할 거면 Agg가 가장 안전합니다 (GUI 불필요)
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# -------------------------
# Simulation params
# -------------------------
nx = 200
fmax = 1.5 / (1.0 * 0.005)   # = 300.0
tmax = 2.0
dt = 0.5 / fmax              # = 1/600 ≈ 0.001666...
nt = int(tmax / dt)          # = int(1200) = 1200  (주의: 질문에 "80"은 계산과 불일치)

# 만약 nt를 80으로 고정하고 싶으면 아래 줄을 직접 지정하세요:
# nt = 80

filepath = "modeling/geophysics_basic/FDM/SHBABO.dat"

# -------------------------
# Read binary
# -------------------------
data = np.fromfile(filepath, dtype=np.float32)
if data.size == 0:
    raise ValueError(f"File is empty or cannot be read: {filepath}")

# -------------------------
# Reshape safely
# -------------------------
if data.size % nx != 0:
    raise ValueError(
        f"Data size ({data.size}) is not divisible by nx ({nx}). "
        f"Check nx or how Fortran wrote the file (record length / dtype / complex)."
    )

ncol = data.size // nx
data2d = data.reshape(nx, ncol)

# -------------------------
# Slice to nt (or available)
# -------------------------
nt_use = min(nt, ncol)
result = data2d[:, :nt_use]

# -------------------------
# Plot & save
# -------------------------
plt.figure(figsize=(10, 6))
plt.imshow(
    result.T,
    aspect="auto",
    cmap="gray",
    extent=[0, nx * 0.01, nt_use * dt, 0],  # time axis based on dt and used samples
)
plt.xlabel("Distance (km)")
plt.ylabel("Time (s)")
plt.title(f"1D Modeling Result (nx={nx}, nt_used={nt_use}, dt={dt:.6f}s)")
plt.colorbar(label="Amplitude")
plt.tight_layout()
plt.savefig("swbabo.jpg", dpi=200)
plt.close()

print(f"Saved: swbabo.jpg (data shape used: {result.shape}, original cols: {ncol})")
