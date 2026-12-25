import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from sklearn.preprocessing import MinMaxScaler



def bier_glycolysis(t, y, Vin, k1, kp, Km):
  G, ATP = y
  consumption = k1 * G * ATP
  dGdt = Vin - consumption
  dATPdt = 2 * consumption - (kp*ATP)/(Km+ATP)
  return [dGdt, dATPdt]

def bier_glycolysis_null(y, Vin, k1, kp, Km):
  G = y
  ATP_null_G = Vin / (k1 * G)
  ATP_null_ATP = kp / (2 * k1 * G) - Km
  return [ATP_null_G, ATP_null_ATP]

# Initial parameters
params = (0.36, 0.02, 6.0, 12.0)  # (Vin, k1, kp, Km)
#params = (0.92, 0.02, 6.0, 13.0)  # (Vin, k1, kp, Km)
y0 = [3.0, 4.0]  # Initial [G, ATP]
t_span = (0.0, 2000.0)
t_eval = np.linspace(*t_span, 1000)


sol = solve_ivp(
    bier_glycolysis,
    t_span=t_span,
    y0=y0,
    args=params,
    method="RK45",
    t_eval=t_eval,
    rtol=1e-8,
    atol=1e-10,
)

G = sol.y[0]
ATP = sol.y[1]

G_norm =  MinMaxScaler().fit_transform(G.reshape(-1, 1))
ATP_norm = MinMaxScaler().fit_transform(ATP.reshape(-1, 1))

# Build an evenly spaced [0, 1] x [0, 1] grid for the streamplot
mesh_axis = np.linspace(0.0, 1.0, 30)
G_grid_norm, ATP_grid_norm = np.meshgrid(mesh_axis, mesh_axis)

# Map grid coordinates back to raw concentrations to evaluate the ODE
G_span = G.max() - G.min()
ATP_span = ATP.max() - ATP.min()
G_grid = G.min() + G_grid_norm * G_span
ATP_grid = ATP.min() + ATP_grid_norm * ATP_span

dG_grid, dATP_grid = bier_glycolysis(0.0, [G_grid, ATP_grid], *params)
U = dG_grid / G_span
V = dATP_grid / ATP_span


[atp_null_g, atp_null_atp] = bier_glycolysis_null(G, *params)
atp_null_g_norm = (atp_null_g - ATP.min()) / ATP_span
atp_null_atp_norm = (atp_null_atp - ATP.min()) / ATP_span

G_sort = np.argsort(G)


fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

ax1.plot(sol.t, G, linewidth=2)
ax1.set_ylabel("G (concentration)")
ax1.set_title("Bier Minimal Glycolysis Model Over Time")
ax1.grid(True, linestyle="--", alpha=0.5)

ax2.plot(sol.t, ATP, color="tab:orange", linewidth=2)
ax2.set_xlabel("Time (t)")
ax2.set_ylabel("ATP (concentration)")
ax2.grid(True, linestyle="--", alpha=0.5)

fig1.tight_layout()

fig1_norm, ax1_norm = plt.subplots()
ax1_norm.plot(sol.t, G_norm, label="G (normalized)", linewidth=2)
ax1_norm.plot(sol.t, ATP_norm, label="ATP (normalized)", linestyle="--", linewidth=2)
ax1_norm.set_xlabel("Time (t)")
ax1_norm.set_ylabel("Normalized concentration [0, 1]")
ax1_norm.set_title("Normalized Bier Minimal Glycolysis Model")
ax1_norm.legend()
ax1_norm.grid(True, linestyle="--", alpha=0.5)
fig1_norm.tight_layout()
"""
fig3, ax3 = plt.subplots()
ax3.plot(G_norm,ATP_norm)
ax1.set_title("Bier Minimal Glycolysis Model Phase Space Diagram")
ax3.set_xlabel("Normalized Glycolysis concentration [0, 1]")
ax3.set_ylabel("Normalized ATP concentration [0, 1]")
plt.show()
"""


fig4, ax4 = plt.subplots()
ax4.streamplot(
    mesh_axis,
    mesh_axis,
    U,
    V,
    color="tab:gray",
    density=1.1,
    linewidth=0.9,
)
ax4.plot(G_norm[G_sort],atp_null_g_norm[G_sort],linestyle="--", label="dG/dt = 0")
ax4.plot(G_norm[G_sort],atp_null_atp_norm[G_sort],linestyle=":", label="dATP/dt = 0")
ax4.plot(G_norm, ATP_norm, color="tab:blue", linewidth=2, label="Trajectory")
ax4.scatter(
    [G_norm[0]],
    [ATP_norm[0]],
    color="tab:green",
    zorder=5,
    label="Start (t = 0)",
)

ax4.set_xlim(0.0, 1.0)
ax4.set_ylim(0.0, 1.0)
ax4.set_title("Bier Minimal Glycolysis Model Normalized Streamplot")
ax4.set_xlabel("Normalized Glycolysis concentration [0, 1]")
ax4.set_ylabel("Normalized ATP concentration [0, 1]")
ax4.legend()
ax4.grid(True, linestyle="--", alpha=0.5)

fig4.tight_layout()

#fig5, ax5 = plt.subplots()
#ax5.plot(G_norm[G_sort],atp_null_g_norm[G_sort])
#ax5.plot(G_norm[G_sort],atp_null_atp_norm[G_sort])
plt.show()
