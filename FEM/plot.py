import numpy as np
import matplotlib.pyplot as plt

nx = 64
fmax = 10
tmax = 1.0
dt = 0.004
nt = 100



# 파일 읽기
data = np.fromfile('FEM_2D_MODELING.dat', dtype=np.float32)

# Direct Access 파일 특성상 (nx, nx)로 저장됨을 반영
data = data.reshape(nx, nt)

# 실제 데이터가 들어있는 시간 단계(nt)까지만 슬라이싱
# 만약 Fortran에서 u(complex)를 그대로 썼다면 2*nt, real(u)만 썼다면 nt입니다.
# 예상된 32000개가 되려면 한 줄당 nt(80)개만 가져오면 됩니다.
result = data[:, :nt] 

plt.figure(figsize=(10, 6))
plt.imshow(result.T, aspect='auto', cmap='gray', extent=[0, nx, tmax, 0])
plt.xlabel('Distance (km)')
plt.ylabel('Time (s)')
plt.title('1D Modeling Result (Fixed Size)')
plt.colorbar(label='Amplitude')
plt.show()