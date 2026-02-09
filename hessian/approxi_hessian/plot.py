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


v_true = load_data('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/dataset/v_true.dat')
v_init = load_data('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/dataset/v_init.dat')
v_updt = load_data('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/result/model_updated.dat')
# # v_updt = load_data('/home/jwjeong2187/modeling/geophysics_basic/hessian/pseudo_hessian/result/gradient.dat')
# # v_updt = load_data('/home/jwjeong2187/modeling/geophysics_basic/inversion/gradient.dat')

v_true = v_true[:nz-ni, ni:nx-ni]
v_init = v_init[:nz-ni, ni:nx-ni] 
v_updt = v_updt[:nz-ni, ni:nx-ni] 


models = [v_true, v_init, v_updt]
titles = ['True Model', 'Initial Model', 'Updated Model']


# print(np.max(v_updt))

hessian = load_data("/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/result/hessian.dat")
bound = np.percentile(1/hessian, 99)
plt.figure(figsize=(10, 8)) 
plt.imshow(1/hessian, aspect='auto', cmap='gray')
plt.colorbar()
plt.savefig("/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/image/hessian.png")

gradient = load_data("/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/result/gradient.dat")
bound = np.percentile(gradient, 99)
plt.figure(figsize=(10, 8)) 
plt.imshow(gradient, aspect='auto', cmap='gray')
plt.colorbar()
plt.savefig("/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/image/gradient.png")

vmin = np.min(v_true)
vmax = np.max(v_true)

plt.figure(figsize=(15, 4)) 
for i in range(3):
    plt.subplot(1, 3, i+1) 
    # vmin = -np.percentile(models[i], 99)
    
    im = plt.imshow(models[i], aspect='auto',vmin=vmin, vmax=vmax, cmap='gray',
               extent=[0, nx*dx, nz*dz, 0])
    
    
    plt.title(titles[i])
    plt.xlabel('Distance (m)')
    if i == 0: plt.ylabel('Depth (m)')
    plt.colorbar(label='Velocity (km/s)')

plt.tight_layout()
plt.savefig("/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/image/result.png") 