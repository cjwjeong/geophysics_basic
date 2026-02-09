import numpy as np
import os
import matplotlib.pyplot as plt

# vp.bin 기준 기본 크기 (Marmousi)
nx = 2301
nz = 751
dx = 0.005  # Fortran 코드와 단위를 맞춤 (m)
dz = 0.005
gaussian_sigma = 100.0  # 강한 스무딩용 (grid 단위)
scale_km = 0.001  # m/s -> km/s 스케일
water_velocity_km = 1.5
water_thickness = 40  # 상부 물층 두께 (grid 단위)

# 경로 설정
image_dir = './images'
data_dir = './dataset' 

if not os.path.exists(image_dir): os.makedirs(image_dir)
if not os.path.exists(data_dir): os.makedirs(data_dir)

output_true_bin = os.path.join(data_dir, 'marmousi_model.bin') # Fortran 코드 파일명에 맞춤
output_init_bin = os.path.join(data_dir, 'init_model.bin')
output_true_png = os.path.join(image_dir, 'true_model_marmousi.png')
output_init_png = os.path.join(image_dir, 'init_model_gradient.png')

# --- 1. True Model 로드 (vp.bin) ---
vp_path = os.path.join(data_dir, 'vp.bin')
raw = np.fromfile(vp_path, dtype=np.float32)
if raw.size != nx * nz:
    if raw.size % nx == 0:
        nz = raw.size // nx
    elif raw.size % nz == 0:
        nx = raw.size // nz
    else:
        raise ValueError(f"vp.bin size mismatch: {raw.size} elements")

v_true = raw.reshape((nz, nx), order='F')
print(f"True Model Loaded: Shape {v_true.shape} from {vp_path}")

# --- 1-1. 크로핑으로 목표 크기 생성 ---
# 중앙 영역을 사용 (필요 시 인덱스를 조정하세요)
# start_x = max((nx - target_nx) // 2, 0)
# start_z = max((nz - target_nz) // 2, 0)
# end_x = start_x + target_nx
# end_z = start_z + target_nz

# v_true = v_true_full[start_z:end_z, start_x:end_x]
# if v_true.shape != (target_nz, target_nx):
#     raise ValueError(f"cropped shape mismatch: {v_true.shape}")
# print(f"Cropped True Model: Shape {v_true.shape} (z:{start_z}-{end_z}, x:{start_x}-{end_x})")

nz, nx = v_true.shape
v_true = (v_true * scale_km).astype(np.float32)
print(f"True Model Scaled: scale={scale_km}")
v_true[:water_thickness, :] = water_velocity_km

# --- 2. Initial Model 생성 (강한 가우시안 필터링 + km 스케일) ---
def gaussian_kernel1d(sigma, truncate=3.0):
    radius = int(truncate * sigma + 0.5)
    x = np.arange(-radius, radius + 1)
    kernel = np.exp(-(x ** 2) / (2.0 * sigma ** 2))
    kernel /= kernel.sum()
    return kernel

def gaussian_blur_2d(data, sigma):
    k = gaussian_kernel1d(sigma)
    tmp = np.apply_along_axis(lambda m: np.convolve(m, k, mode='same'), axis=1, arr=data)
    blurred = np.apply_along_axis(lambda m: np.convolve(m, k, mode='same'), axis=0, arr=tmp)
    return blurred

v_smooth = gaussian_blur_2d(v_true, gaussian_sigma)
v_init = (v_smooth).astype(np.float32)
v_init[:water_thickness, :] = water_velocity_km
print(f"Initial Model Created: Shape {v_init.shape}, sigma={gaussian_sigma}, scale={scale_km}")

# --- 3. 바이너리 파일 저장 (중요) ---
# Fortran은 Column-major (열 우선) 순서이므로 order='F'로 평탄화하여 저장해야 합니다.
v_true.flatten(order='F').tofile(output_true_bin)
v_init.flatten(order='F').tofile(output_init_bin)

print(f"Binary files saved to {data_dir}")

# --- 4. 시각화 ---
def save_model_plot(data, title, save_path):
    plt.figure(figsize=(10, 5))
    plt.title(title)
    # extent는 실제 거리(m)로 표현하기 위함
    plt.imshow(data, aspect='auto', cmap='jet', 
               extent=[0, nx * dx, nz * dz, 0])
    plt.colorbar(label="Velocity (km/s)")
    plt.xlabel("Distance (m)")
    plt.ylabel("Depth (m)")
    plt.grid(False)
    plt.savefig(save_path, bbox_inches='tight')
    plt.close()
    print(f"Plot saved: {save_path}")

save_model_plot(v_true, "True Model (Marmousi)", output_true_png)
save_model_plot(v_init, "Initial Model (Gaussian Smoothed, km/s)", output_init_png)

print("모든 생성이 완료되었습니다.")
