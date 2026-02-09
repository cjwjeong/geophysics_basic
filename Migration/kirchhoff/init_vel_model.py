import numpy as np
import os
import matplotlib.pyplot as plt

# --- 설정 ---
# 목표 크기 (Fortran inversion.f90 기준)
target_nx = 200
target_nz = 100
dx = 0.005  # Fortran 코드와 단위를 맞춤 (m)
dz = 0.005

# 3층 구조 설정 (km/s, grid 단위 두께)
layers = [
    {"thickness": 20, "velocity_km": 2.5},
    {"thickness": 35, "velocity_km": 2.5},
    {"thickness": 45, "velocity_km": 5.5},
]

# 경로 설정
image_dir = './images'
data_dir = './dataset'  

if not os.path.exists(image_dir):
    os.makedirs(image_dir)
if not os.path.exists(data_dir):
    os.makedirs(data_dir)

output_true_bin = os.path.join(data_dir, 'marmousi_vp_small.bin')  # Fortran 코드 파일명에 맞춤
output_init_bin = os.path.join(data_dir, 'init_model.bin')
output_true_png = os.path.join(image_dir, 'true_model_3layer.png')
output_init_png = os.path.join(image_dir, 'init_model_3layer.png')


nx = target_nx
nz = target_nz
v_true = np.ones((nz, nx), dtype=np.float32) * 1.5

v_true[nz//2, nx//2] = 3.5


# current_z = 0
# for idx, layer in enumerate(layers, start=1):
#     thickness = int(layer["thickness"])
#     if thickness <= 0:
#         raise ValueError(f"Layer {idx} thickness must be positive: {thickness}")
#     z_end = min(current_z + thickness, nz)
#     v_true[current_z:z_end, :] = float(layer["velocity_km"])
#     current_z = z_end
#     if current_z >= nz:
#         break

# if current_z < nz:
#     v_true[current_z:, :] = float(layers[-1]["velocity_km"])

# if sum(layer["thickness"] for layer in layers) != nz:
#     print(
#         f"Warning: layer thickness sum ({sum(layer['thickness'] for layer in layers)}) "
#         f"!= target_nz ({nz}). Remaining depth filled with last layer velocity."
#     )




v_init = v_true.copy()
print(f"3-Layer Model Created: Shape {v_true.shape}")

# --- 2. 바이너리 파일 저장 (중요) ---
# Fortran은 Column-major (열 우선) 순서이므로 order='F'로 평탄화하여 저장해야 합니다.
v_true.flatten(order='F').tofile(output_true_bin)
v_init.flatten(order='F').tofile(output_init_bin)
print(f"Binary files saved to {data_dir}")

# --- 3. 시각화 ---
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

save_model_plot(v_true, "True Model (3-Layer)", output_true_png)
save_model_plot(v_init, "Initial Model (3-Layer)", output_init_png)

print("모든 생성이 완료되었습니다.")
