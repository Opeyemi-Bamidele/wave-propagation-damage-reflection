# Importing libraries
import numpy as np
import matplotlib.pyplot as plt

# Grid setup
L = 1.0
N = 100
h = L / (N - 1)
x = np.linspace(0, L, N)

# Spatially-varying wave speed
c_healthy = 50.0
c_damaged = 25.0
c_field = np.full(N, c_healthy)
damage_mask = (x >= 0.55) & (x <= 0.65)
c_field[damage_mask] = c_damaged

# Time step (stability-safe: uses fastest speed anywhere)
courant_number = 0.9
dt = courant_number * h / c_field.max()
r2_field = (c_field * dt / h) ** 2

T_total = 0.03
n_steps = int(T_total / dt)
print(f"N={N}, h={h:.5f}, dt={dt:.7f}, n_steps={n_steps}")

# Initial pulse (Gaussian pulse launched near x=0)
pulse_center = 0.15
pulse_width = 0.03
pulse_height = 0.02
u0 = pulse_height * np.exp(-((x - pulse_center)**2) / (2 * pulse_width**2))
u0[0] = 0
u0[-1] = 0

# Starter step
u_prev = u0.copy()
u_curr = np.zeros(N)
u_curr[1:-1] = u_prev[1:-1] + 0.5 * r2_field[1:-1] * (u_prev[2:] - 2*u_prev[1:-1] + u_prev[:-2])
u_curr[0] = 0
u_curr[-1] = 0

# Main loop, saving snapshots + full history
snapshots = [u0.copy(), u_curr.copy()]
snapshot_times = [0, dt]
history = np.zeros((n_steps, N))
history[0] = u0
history[1] = u_curr
save_every = max(1, n_steps // 8)

u_next = np.zeros(N)
for n in range(1, n_steps):
    u_next[1:-1] = (2*u_curr[1:-1] - u_prev[1:-1]
                    + r2_field[1:-1] * (u_curr[2:] - 2*u_curr[1:-1] + u_curr[:-2]))
    u_next[0] = 0
    u_next[-1] = 0
    u_prev = u_curr.copy()
    u_curr = u_next.copy()
    history[n] = u_curr
    if n % save_every == 0:
        snapshots.append(u_curr.copy())
        snapshot_times.append((n+1)*dt)

# Quantify reflection/transmission 
left_region = x < 0.55
right_region = x > 0.65
reflected_amplitude = np.abs(u_curr[left_region]).max()
transmitted_amplitude = np.abs(u_curr[right_region]).max()
print(f"Reflected amplitude:   {reflected_amplitude:.5f}  ({100*reflected_amplitude/pulse_height:.1f}% of original)")
print(f"Transmitted amplitude: {transmitted_amplitude:.5f}  ({100*transmitted_amplitude/pulse_height:.1f}% of original)")

# Visualization 1: snapshot grid, with damage region shaded
fig, axes = plt.subplots(3, 3, figsize=(13, 9), sharey=True)
for ax, snap, t in zip(axes.flat, snapshots, snapshot_times):
    ax.plot(x, snap, color='tab:blue')
    ax.axvspan(0.55, 0.65, color='red', alpha=0.15)
    ax.axhline(0, color='gray', linewidth=0.5)
    ax.set_title(f"t = {t*1000:.2f} ms")
    ax.set_ylim(-pulse_height*1.3, pulse_height*1.3)
axes.flat[0].axvspan(0.55, 0.65, color='red', alpha=0.15, label='Damaged region')
axes.flat[0].legend(fontsize=7, loc='upper right')
plt.suptitle("Pulse Encountering a Reduced-Stiffness Region\n"
             f"Reflected: {100*reflected_amplitude/pulse_height:.1f}% | Transmitted: {100*transmitted_amplitude/pulse_height:.1f}% of original amplitude")
plt.tight_layout()
plt.savefig('figures/damage_snapshots.png', dpi=300)
plt.show()

# Visualization 2: space-time heatmap, with damage region marked
fig, ax = plt.subplots(figsize=(9, 6))
extent = [0, L, n_steps*dt*1000, 0]
im = ax.imshow(history, extent=extent, aspect='auto', cmap='RdBu',
               vmin=-pulse_height, vmax=pulse_height)
ax.axvline(0.55, color='black', linestyle='--', linewidth=1)
ax.axvline(0.65, color='black', linestyle='--', linewidth=1)
ax.set_xlabel('Position x (m)')
ax.set_ylabel('Time (ms)')
ax.set_title('Space-Time View: Pulse Splits at the Damage Boundary')
plt.colorbar(im, ax=ax, label='Displacement (m)')
plt.tight_layout()
plt.savefig('figures/damage_spacetime.png', dpi=300)
plt.show()
