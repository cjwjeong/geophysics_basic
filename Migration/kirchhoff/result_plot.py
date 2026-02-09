import numpy as np
import matplotlib

# 저장만 할 거면 Agg가 가장 안전합니다 (GUI 불필요)
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# -------------------------
# Params
# -------------------------
nx = 200
nz = 100
ni = 20
dx = 0.005
dz = 0.005

target = "traveltime"  # "migration" or "traveltime"

if target == "migration":
    filepath = "migration_result.bin"
else:
    filepath = "traveltime/tt_shot_081.bin"

# -------------------------
# Read
# -------------------------
data = np.fromfile(filepath, dtype=np.float32)
if data.size == 0:
    raise ValueError(f"File is empty: {filepath}")

# -------------------------
# Plot
# -------------------------
if target == "migration":
    n_rec = nx - 2 * ni
    nz_in = nz - ni
    expected = n_rec * nz_in
    if data.size != expected:
        raise ValueError(f"Expected {expected} floats, got {data.size}.")
    image = data.reshape((nz_in, n_rec), order="F")
    bound = np.percentile(image, 99)
    plt.figure(figsize=(8, 5))
    plt.imshow(
        image,
        cmap="gray",
        aspect="auto",
        vmin=-bound,
        vmax=bound,
        extent=[ni * dx, (nx - ni - 1) * dx, (nz_in - 1) * dz, 0],
    )
    plt.xlabel("Distance (km)")
    plt.ylabel("Depth (km)")
    plt.title("Migration")
    plt.colorbar()
    outpath = "migration.png"
else:
    n_rec = nx - 2 * ni
    nz_in = nz - ni
    expected = nz_in * n_rec
    if data.size != expected:
        raise ValueError(f"Expected {expected} floats, got {data.size}.")
    tt = data.reshape((nz_in, n_rec), order="F")
    plt.figure(figsize=(8, 5))
    plt.imshow(
        tt,
        cmap="gray",
        aspect="auto",
        extent=[ni * dx, (nx - ni - 1) * dx, (nz_in - 1) * dz, 0],
    )
    plt.xlabel("Distance (km)")
    plt.ylabel("Depth (km)")
    plt.title("Traveltime")
    plt.colorbar()
    outpath = "traveltime.png"

plt.tight_layout()
plt.savefig(outpath, dpi=200)
plt.close()

print(f"Saved: {outpath}")
