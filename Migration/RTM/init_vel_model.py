import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter


nx, nz = 200, 100
dx, dz = 0.005, 0.005
boundary_z = 50  # 1층과 2층을 나눌 경계 지점 

v_top = 2.0      # 1층 속도 (km/s)
v_bottom = 3.0   # 2층 속도 (km/s)

data_dir = './dataset'
image_dir = './images'
os.makedirs(data_dir, exist_ok=True)
os.makedirs(image_dir, exist_ok=True)

v_true = np.full((nz, nx), v_top, dtype=np.float32)
v_true[boundary_z:, :] = v_bottom

v_init = v_true.copy()

# 초기 모델 스무딩(직접파 제거)
v_mig = 1/ gaussian_filter(1 / v_init, 5)



print(f"2-Layer Model 생성 완료: {nx}x{nz}")

v_mig.flatten(order='F').tofile(os.path.join(data_dir, 'smooth.bin'))
v_init.flatten(order='F').tofile(os.path.join(data_dir, 'init_model.bin'))
print(f"바이너리 파일이 {data_dir}에 저장되었습니다.")

plt.figure(figsize=(8, 4))
plt.imshow(v_true, aspect='auto', cmap='jet', extent=[0, nx*dx, nz*dz, 0])
plt.title("Init Model (2-Layer)")
plt.colorbar(label="Velocity (km/s)")
plt.xlabel("Distance (m)")
plt.ylabel("Depth (m)")

plt.savefig(os.path.join(image_dir, 'init_model_2layer.png'))

plt.figure(figsize=(8, 4))
plt.imshow(v_mig, aspect='auto', cmap='jet', extent=[0, nx*dx, nz*dz, 0])
plt.title("Smooth Model (2-Layer)")
plt.colorbar(label="Velocity (km/s)")
plt.xlabel("Distance (m)")
plt.ylabel("Depth (m)")

plt.savefig(os.path.join(image_dir, 'smooth_model_2layer.png'))