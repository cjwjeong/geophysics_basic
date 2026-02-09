import numpy as np
import matplotlib.pyplot as plt

# 1. 파라미터 및 경로
nx, nz = 2301, 751
h = 0.005
file_path = '/home/jwjeong2187/modeling/geophysics_basic/Migration/kirchhoff/traveltime/tt_shot_088.bin'

try:
    # 데이터 로드 및 트랜스포즈
    data = np.fromfile(file_path, dtype=np.float32)
    tt = data.reshape((nz, nx)).T
    
    # Huge value(미계산 영역) 제외한 최대값 찾기 (색상 범위를 위해)
    valid_mask = tt < 1e10
    if not np.any(valid_mask):
        print("모든 데이터가 huge(1.0)입니다. 계산 로직을 확인하세요.")
        exit()
        
    vmax = np.percentile(tt, 99)
    
except Exception as e:
    print(f"Error: {e}")
    exit()

# 2. imshow 시각화 (주시 전파 양상 확인용)
plt.figure(figsize=(12,10))

# extent: [xmin, xmax, zmax, zmin]
extent = [0, (nx-1)*h, (nz-1)*h, 0]

# interpolation='nearest'를 쓰면 격자 하나하나의 값을 왜곡 없이 볼 수 있습니다.
print(np.max(tt))
print(np.min(tt))
img = plt.imshow(tt, extent=extent, cmap='gray', aspect='auto', 
               origin='upper', vmin=0, vmax=vmax, interpolation='nearest')

plt.colorbar(img, label='Travel-time (sec)')
plt.title(f'Eikonal Travel-time Field (Max: {vmax:.2f}s)', fontsize=15)
plt.xlabel('Distance (x) [m]')
plt.ylabel('Depth (z) [m]')

plt.tight_layout()
plt.savefig('/home/jwjeong2187/modeling/geophysics_basic/Migration/kirchhoff/images/tt_check.png', dpi=300)
print(f"주시 필드 확인용 플롯이 tt_check.png로 저장되었습니다. (Max: {vmax:.4f}s)")