import numpy as np
import matplotlib

# 저장만 할 거면 Agg가 가장 안전합니다 (GUI 불필요)
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# -------------------------
# Simulation params
# -------------------------
nx = 200
fmax = 25.0  
nt = 800
dt = 0.004         



filepath = "/home/jwjeong2187/modeling/geophysics_basic/Migration/kirchhoff/seismogram/shot_008.bin"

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
result = data2d[ :,:nt//5]

# -------------------------
# Plot & save
# -------------------------
bound = np.percentile(result, 99)
plt.figure(figsize=(10, 6))
plt.imshow(
    result.T,
    aspect="auto",
    cmap="gray",
    vmin = -bound,
    vmax = bound,
    extent=[0, nx * 0.01, nt_use * dt, 0],  # time axis based on dt and used samples
)
plt.xlabel("Distance (km)")
plt.ylabel("Time (s)")
plt.title(f"1D Modeling Result (nx={nx}, nt_used={nt_use}, dt={dt:.6f}s)")
plt.colorbar(label="Amplitude")
plt.tight_layout()
plt.savefig("seismogram.png", dpi=200)
plt.close()

print(f"Saved: swbabo.jpg (data shape used: {result.shape}, original cols: {ncol})")
