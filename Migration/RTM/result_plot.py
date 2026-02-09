import numpy as np
import matplotlib.pyplot as plt


# --- 설정 (Fortran 코드의 파라미터와 일치해야 함) ---
nx = 200
nz = 100
dx = 0.005  # km (또는 m)
dz = 0.005
filename = 'RTM_result.dat'

def plot_rtm_result(filename, nx, nz, dx, dz):
    try:
        # 1. 바이너리 데이터 읽기
        # Fortran의 real은 np.float32(4bytes)에 해당합니다.
        # direct access로 저장된 데이터는 전체를 읽은 후 reshape 합니다.
        data = np.fromfile(filename, dtype=np.float32)
        
        # 2. Reshape (Fortran은 Column-major이므로 (nx, nz)로 읽고 전치)
        # Fortran에서 do ix=1, nx { write(rec=ix) (migration(iz, ix), iz=1, nz) } 로 저장했으므로
        # 데이터는 [nz개][nz개]... 총 nx번 나열되어 있습니다.
        rtm_image = data.reshape((nx, nz)).T
        # rtm_image[:20, :] = 0.0
        # rtm_image = np.gradient(np.gradient(rtm_image, axis=0),axis =0) + np.gradient(np.gradient(rtm_image, axis=1),axis =1)
        # 3. 시각화
        plt.figure(figsize=(12, 6))
        
        # vmin, vmax는 결과물의 대비(Contrast)를 조절합니다. 
        # RTM 결과는 보통 평균이 0에 가까우므로 퍼센타일을 사용하여 범위를 잡습니다.
        # rtm_image = rtm_image[20:nz, :]
        # rtm_image[:, :] = 0
        vlim = np.percentile(np.abs(rtm_image), 99) 
        
        im = plt.imshow(rtm_image, extent=[0, nx*dx, nz*dz, 0], 
                        cmap='gray', aspect='auto', 
                        vmin=-vlim, vmax=vlim)
        
        plt.title('Reverse Time Migration Result')
        plt.xlabel('Distance (km)')
        plt.ylabel('Depth (km)')
        plt.colorbar(im, label='Amplitude')
        
        # 결과 저장 및 출력
        plt.savefig('RTM_plot.png', dpi=300)
        
    except FileNotFoundError:
        print(f"Error: {filename} 파일을 찾을 수 없습니다.")
    except Exception as e:
        print(f"Error: {e}")

if __name__ == "__main__":
    plot_rtm_result(filename, nx, nz, dx, dz)