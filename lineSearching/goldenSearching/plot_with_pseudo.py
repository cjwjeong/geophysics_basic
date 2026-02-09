import numpy as np
import matplotlib.pyplot as plt
import os


nx, nz = 240, 120
dx, dz = 0.005, 0.005
ni = 20


def load_data(file_name):
    if not os.path.exists(file_name):
        print(f"파일 없음: {file_name}")
        return None
    return np.fromfile(file_name, dtype=np.float32).reshape((nz, nx), order='F')


v_true = load_data('/home/jwjeong2187/modeling/geophysics_basic/lineSearching/dataset/v_true.dat')
v_init = load_data('/home/jwjeong2187/modeling/geophysics_basic/lineSearching/dataset/v_init.dat')
v_updt = load_data('/home/jwjeong2187/modeling/geophysics_basic/hessian/pseudo_hessian/result/model_updated.dat')
v_updt_with_golden = load_data('/home/jwjeong2187/modeling/geophysics_basic/lineSearching/result/model_updated.dat')



v_true = v_true[:nz-ni, ni:nx-ni]
v_init = v_init[:nz-ni, ni:nx-ni] 
v_updt= v_updt[:nz-ni, ni:nx-ni] 
v_updt_with_golden = v_updt_with_golden[:nz-ni, ni:nx-ni] 





models = [v_true, v_init, v_updt, v_updt_with_golden]
titles = ['True Model', 'Initial Model', 'Updated Model', 'Updated Model With Golden']

# print(np.max(v_updt))

plt.figure(figsize=(20, 4)) 


vmin = 0
vmax = np.percentile(v_true, 99)

for i in range(4):
    plt.subplot(1, 4, i+1) 

    vmin = 0
    vmax = np.percentile(models[i], 99)
    
    plt.imshow(models[i], aspect='auto',vmin=vmin, vmax=vmax, cmap='gray',
               extent=[0, nx*dx, nz*dz, 0])
    
    plt.title(titles[i])
    plt.xlabel('Distance (m)')
    if i == 0: plt.ylabel('Depth (m)')
    plt.colorbar(label='Velocity (km/s)')

plt.tight_layout()
plt.savefig("/home/jwjeong2187/modeling/geophysics_basic/lineSearching/image/result_with.png") 