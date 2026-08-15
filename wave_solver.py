# Importing libraries
import numpy as np
import matplotlib.pyplot as plt

# Grid setup 
L = 1.0
N = 100
h = L / (N - 1)
x = np.linspace(0, L, N)

# Wave speed and Courant-stable time step
c = 50.0
courant_number = 0.9
dt = courant_number * h / c

T_total = 0.03
n_steps = int(T_total / dt)
print(f"N={N}, h={h:.5f}, dt={dt:.7f}, n_steps={n_steps}")
print(f"Courant number: {c*dt/h:.3f}")

# Initial condition: triangular pluck 
pluck_height = 0.02
peak_idx = N // 2
u0 = np.zeros(N)
u0[:peak_idx+1] = np.linspace(0, pluck_height, peak_idx+1)
u0[peak_idx:] = np.linspace(pluck_height, 0, N - peak_idx)

# Starter step (zero initial velocity)
r2 = (c * dt / h) ** 2
u_prev = u0.copy()
u_curr = np.zeros(N)
u_curr[1:-1] = u_prev[1:-1] + 0.5 * r2 * (u_prev[2:] - 2*u_prev[1:-1] + u_prev[:-2])
u_curr[0] = 0
u_curr[-1] = 0

# Main loop, saving snapshots for visualization
snapshots = [u0.copy(), u_curr.copy()]
snapshot_times = [0, dt]

# ALSO save every step into a full history array, for the space-time plot
history = np.zeros((n_steps, N))
history[0] = u0
history[1] = u_curr

save_every = max(1, n_steps // 8)

u_next = np.zeros(N)
for n in range(1, n_steps):
    u_next[1:-1] = (2*u_curr[1:-1] - u_prev[1:-1]
                    + r2 * (u_curr[2:] - 2*u_curr[1:-1] + u_curr[:-2]))
    u_next[0] = 0
    u_next[-1] = 0

    u_prev = u_curr.copy()
    u_curr = u_next.copy()

    history[n] = u_curr

    if n % save_every == 0:
        snapshots.append(u_curr.copy())
        snapshot_times.append((n+1)*dt)

# Visualization 1: snapshot grid (shape at several moments in time)
fig, axes = plt.subplots(3, 3, figsize=(13, 9), sharey=True)
for ax, snap, t in zip(axes.flat, snapshots, snapshot_times):
    ax.plot(x, snap, color='tab:blue')
    ax.axhline(0, color='gray', linewidth=0.5)
    ax.set_title(f"t = {t*1000:.2f} ms")
    ax.set_ylim(-pluck_height*1.3, pluck_height*1.3)
plt.tight_layout()
plt.savefig('figures/wave_snapshots.png', dpi=300)
plt.show()

# Visualization 2: space-time heatmap (whole simulation at a glance)
fig, ax = plt.subplots(figsize=(9, 6))
extent = [0, L, n_steps*dt*1000, 0]  # x from 0 to L, time from 0 to T_total (top=0, bottom=later)
im = ax.imshow(history, extent=extent, aspect='auto', cmap='RdBu',
               vmin=-pluck_height, vmax=pluck_height)
ax.set_xlabel('Position x (m)')
ax.set_ylabel('Time (ms)')
plt.colorbar(im, ax=ax, label='Displacement (m)')
plt.tight_layout()
plt.savefig('figures/wave_spacetime.png', dpi=300)
plt.show()
