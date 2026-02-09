import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

nx = 2301
nz = 751
dx = 4.0

v_true = np.fromfile('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/dataset/vp.bin', 
                     dtype=np.float32).reshape(nx, nz).T

nx = 200
nz = 100
ni = 20


v_true = v_true[180:180+nz, 300:300+nx] * 0.001
v_init = 1/gaussian_filter(1/v_true, 30)

v_true_ext = np.pad(v_true, ((0, ni), (ni, ni)), mode='edge')
v_init_ext = np.pad(v_init, ((0, ni), (ni, ni)), mode='edge')

v_true_ext[:19, :] = 1.5
v_init_ext[:19, :] = 1.5


v_true_ext.flatten(order='F').tofile('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/dataset/v_true.dat')
v_init_ext.flatten(order='F').tofile('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/dataset/v_init.dat')

fig, axes = plt.subplots(2, 1, figsize=(10, 8))


# vmax = np.percentile(v_true_ext, 99)
# vmin = -np.percentile(v_true_ext, 99)

vmax = np.max(v_true_ext)
vmin = np.min(v_true_ext)

im1 = axes[0].imshow(v_true_ext, 
                      aspect='auto', 
                      vmin = vmin,
                      vmax = vmax,
                      extent=[0, nx*dx, nz*dx, 0])

axes[0].set_title('True Velocity Model (v_true)')
axes[0].set_xlabel('Distance (m)')
axes[0].set_ylabel('Depth (m)')
fig.colorbar(im1, ax=axes[0], label='Velocity (km/s)')

im2 = axes[1].imshow(v_init_ext, 
                     aspect='auto',
                     vmin = vmin,
                     vmax = vmax, 
                     extent=[0, nx*dx, nz*dx, 0])
axes[1].set_title('Initial Velocity Model (v_init - Gaussian Filtered)')
axes[1].set_xlabel('Distance (m)')
axes[1].set_ylabel('Depth (m)')
fig.colorbar(im2, ax=axes[1], label='Velocity (km/s)')

plt.tight_layout()
plt.savefig('/home/jwjeong2187/modeling/geophysics_basic/hessian/approxi_hessian/image/velocity_models.png', dpi=300)
plt.show()