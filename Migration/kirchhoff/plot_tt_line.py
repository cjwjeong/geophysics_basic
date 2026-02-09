import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 설정값
nx, nz, ni = 200, 100, 20
dx, dz = 0.005, 0.005
filepath = "traveltime/tt_shot_081.bin"

# 하이라이트 인덱스 지정
z_idx = 35 # 가로선 (층 경계 표시용)
x_idx = 50 # 세로선 (이 인덱스의 데이터를 1D로 추출)

# 데이터 로드
data = np.fromfile(filepath, dtype=np.float32)

# 그리드 계산 (160 x 80 = 12800)
n_rec = nx - 2 * ni  
nz_in = nz - ni      
expected = n_rec * nz_in 

if data.size != expected:
    raise ValueError(f"Expected {expected} floats, got {data.size}.")

# 2D 배열 변환
tt = data.reshape((nz_in, n_rec), order="F")

# 시각화 레이아웃
# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 5))

# 물리 좌표 계산
z_val = z_idx * dz
x_val = (ni + x_idx) * dx

# [첫 번째 플롯] 전체 2D 데이터와 위치 표시
im = ax1.imshow(
    tt,
    cmap="gray",
    aspect="auto",
    extent=[ni * dx, (nx - ni - 1) * dx, (nz_in - 1) * dz, 0],
)
ax1.axhline(z_val, color='red', lw=1.2, ls='--')  # 층 경계 하이라이트
ax1.axvline(x_val, color='yellow', lw=1.2, ls='-') # 1D 데이터 추출 위치 하이라이트
ax1.set_xlabel("Distance (km)")
ax1.set_ylabel("Depth (km)")
ax1.set_title("Traveltime Mapping")
plt.colorbar(im, ax=ax1)

# [두 번째 플롯] 세로선을 1D 데이터로 추출하여 플롯
depth_axis = np.linspace(0, (nz_in - 1) * dz, nz_in) # 깊이 축 생성
trace_1d = tt[:, x_idx] # 세로선 인덱스(x_idx)에 해당하는 1D 데이터 추출

ax2.plot(trace_1d, depth_axis, color='blue', lw=1.5)
ax2.axhline(z_val, color='red', lw=1, ls='--') # 2D와 동일한 깊이선 표시
ax2.set_xlabel("Traveltime (s)")
ax2.set_ylabel("Depth (km)")
ax2.set_title(f"1D Trace (Column Index: {x_idx})")
ax2.invert_yaxis() # 깊이가 깊어지도록 Y축 반전
ax2.grid(True, alpha=0.3)


# migration data 로드
data = np.fromfile("/home/jwjeong2187/modeling/geophysics_basic/Migration/kirchhoff/migration_result.bin", dtype=np.float32)

n_rec = nx - 2 * ni
nz_in = nz - ni
expected = n_rec * nz_in
if data.size != expected:
    raise ValueError(f"Expected {expected} floats, got {data.size}.")
image = data.reshape((nz_in, n_rec), order="F")
bound = np.percentile(image, 99)
im2 = ax3.imshow(
    image,
    cmap="gray",
    aspect="auto",
    vmin=-bound,
    vmax=bound,
    extent=[ni * dx, (nx - ni - 1) * dx, (nz_in - 1) * dz, 0],
)
ax3.axhline(z_val, color='red', lw=1.2, ls='--')  # 층 경계 하이라이트
ax3.axvline(x_val, color='yellow', lw=1.2, ls='-') # 1D 데이터 추출 위치 하이라이트
ax3.set_xlabel("Distance (km)")
ax3.set_ylabel("Depth (km)")
ax3.set_title("Migration")

plt.tight_layout()
outpath = "tt_1d_extraction.png"
plt.savefig(outpath, dpi=200)
plt.close()

print(f"Extraction Complete: {outpath}")