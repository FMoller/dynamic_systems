import math
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from sklearn.preprocessing import MinMaxScaler

# Waveform functions:

def make_pulse(v_base, v_high, t_start, t_end):
  return lambda t: v_high if t_start <= t <= t_end else v_base

def make_square(v_low, v_high, period, duty=0.5):
  return lambda t: v_high if (t % period) < (duty * period) else v_low

def make_sawtooth(v_low, v_high, period):
  return lambda t: v_low + (v_high - v_low) * ((t % period) / period)

def make_sinusoidal(v_low, v_high, period, phase=0.0):
  mid = 0.5 * (v_low + v_high)
  amp = 0.5 * (v_high - v_low)
  return lambda t: mid + amp * np.sin(2.0 * np.pi * t / period + phase)



#Functions

def bier_glycolysis(t, y, Vin, k1, kp, Km):
  """
    The Bier's minimal glycolysis model
    Calculates the change in the concentration of Glucose and ATP inside an yeast cell
    Args:
      t: Current simulation time (float), passed by the ODE solver.
      y: the concentrations of glucose and ATP`on the given moment.
      [Glucose concentration (float), ATP concentration (float)]
      Vin: the constant rate of glucose inflow to the cell, (float)
      k1: the constant of lumped activity of the upper glucolytic enzymes
      Km: the constant that represents the ATP concentration where ATP
      consumption runs at half speed maximum (float)
    Retuns:
    [dGdt: Variaton on glucose concentration (float), dATPdt: Variation
    on ATP concentration (float)]
  """
  G, ATP = y
  consumption = k1 * G * ATP
  dGdt = Vin - consumption
  dATPdt = 2 * consumption - (kp*ATP)/(Km+ATP)
  return [dGdt, dATPdt]

def bier_glycolysis_null(G, Vin, k1, kp, Km):
  """
    Compute the nullclines of Bier's minimal glycolysis model
    Args:
      G: the concentration of glucose in the yeast cell over time
      (np.ndarray)
      Vin: the constant rate of glucose inflow to the cell, (float)
      k1: the constant of lumped activity of the upper glucolytic
      enzymes
      Km: the constant that represents the ATP concentration where
      ATP consumption runs at half speed maximum (float)
    Retuns:
    [ATP_null_G: The values of the glucose nullcline, over the glucose
    concentration (np.ndarray), ATP_null_ATP: The values of the ATP nullcline,
    over the glucose concentration (nd.ndarray)]
  """
  G
  ATP_null_G = Vin / (k1 * G)
  ATP_null_ATP = kp / (2 * k1 * G) - Km
  return [ATP_null_G, ATP_null_ATP]

def bier_glycolysis_ext(t, y, Vt, k1, kp, Km):
  """
    The Bier's minimal glycolysis model, with variable Vin over time
    Calculates the change in the concentration of Glucose and ATP inside an yeast cell
    Args:
      t: Current simulation time (float), passed by the ODE solver.
      y: the concentrations of glucose and ATP`on the given moment.
      [Glucose concentration (float), ATP concentration (float)]
      Vt: the rate of glucose inflow to the cell over time, (function)
      k1: the constant of lumped activity of the upper glucolytic enzymes
      Km: the constant that represents the ATP concentration where ATP
      consumption runs at half speed maximum (float)
    Retuns:
    [dGdt: Variaton on glucose concentration (float), dATPdt: Variation
    on ATP concentration (float)]
  """
  G, ATP = y
  vin_val = Vt(t) if callable(Vt) else Vt
  consumption = k1 * G * ATP
  dGdt = vin_val - consumption
  dATPdt = 2 * consumption - (kp*ATP)/(Km+ATP)
  return [dGdt, dATPdt]

#Initial experiment

# Initial parameters
#params = (0.36, 0.02, 6.0, 12.0)  # (Vin, k1, kp, Km) # Standart parameters
params = (0.92, 0.02, 6.0, 13.0)  # (Vin, k1, kp, Km) # Have a stable point
y0 = [3.0, 4.0]  # Initial [G, ATP]
t_span = (0.0, 2000.0)
t_eval = np.linspace(*t_span, 1000)

# Solving the concentrations over time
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

# Normalizing the concentrations (shall be using the G_span on future, to eliminate the need of sklearn)
G_norm =  MinMaxScaler().fit_transform(G.reshape(-1, 1))
ATP_norm = MinMaxScaler().fit_transform(ATP.reshape(-1, 1))

# For the streamplot:
# Build an evenly spaced [0, 1] x [0, 1] grid for the streamplot
mesh_axis = np.linspace(0.0, 1.0, 30)
G_grid_norm, ATP_grid_norm = np.meshgrid(mesh_axis, mesh_axis)

# Map grid coordinates back to raw concentrations to evaluate the ODE
G_span = G.max() - G.min()
ATP_span = ATP.max() - ATP.min()
G_grid = G.min() + G_grid_norm * G_span
ATP_grid = ATP.min() + ATP_grid_norm * ATP_span
dG_grid, dATP_grid = bier_glycolysis(0.0, [G_grid, ATP_grid], *params)

# Computing the vector field for the streamplot
U = dG_grid / G_span
V = dATP_grid / ATP_span

# Calculating Nullclines
[atp_null_g, atp_null_atp] = bier_glycolysis_null(G, *params)
atp_null_g_norm = (atp_null_g - ATP.min()) / ATP_span
atp_null_atp_norm = (atp_null_atp - ATP.min()) / ATP_span

# Ordering the glucose concentration
G_sort = np.argsort(G)

# Second experiment

# Set Vin range:
steps = 31
Vin = np.round(np.linspace(0.1, 1.6, steps), 2)
G_last = np.zeros((2,len(Vin)))

# Evaluate for different Vins
for i in range(steps):
  params2 = (Vin[i], 0.02, 6.0, 13.0)
  sol2 = solve_ivp(
      bier_glycolysis,
      t_span=t_span,
      y0=y0,
      args=params2,
      method="RK45",
      t_eval=t_eval,
      rtol=1e-8,
      atol=1e-10,
  )
  G_var = sol2.y[0]
  G_last[0,i] = G_var[-100:].min()
  G_last[1,i] = G_var[-100:].max()

# Third Experiment:

# Initial parameters
y0_pulse = [0, 1.0] # Initial [G, ATP]
vin_pulse = make_pulse(v_base=0.0, v_high=3.6, t_start=50.0, t_end=55.0)
params_pulse = (vin_pulse, 0.02, 6.0, 13.0)

sol_pulse = solve_ivp(
    bier_glycolysis_ext,
    t_span=t_span,
    y0=y0_pulse,
    args=params_pulse,
    max_step=0.5,
)
G_pulse = sol_pulse.y[0]
ATP_pulse = sol_pulse.y[1]

vin_values = np.array([vin_pulse(ti) for ti in sol_pulse.t])

y0_saw = [0, 1.0] # Initial [G, ATP]
vin_saw = make_sawtooth(0.0, 1.6, 500)
params_saw = (vin_saw, 0.02, 6.0, 13.0)

sol_saw = solve_ivp(
    bier_glycolysis_ext,
    t_span=t_span,
    y0=y0_saw,
    args=params_saw,
    max_step=0.5,
)
G_saw = sol_saw.y[0]
ATP_saw = sol_saw.y[1]

vin_saw_t = np.array([vin_saw(ti) for ti in sol_saw.t])

y0_square = [0, 1.0] # Initial [G, ATP]
vin_square = make_square(0.0, 0.5, 500)
params_square = (vin_square, 0.02, 6.0, 13.0)

sol_square = solve_ivp(
    bier_glycolysis_ext,
    t_span=t_span,
    y0=y0_square,
    args=params_square,
    max_step=0.5,
)
G_square = sol_square.y[0]
ATP_square = sol_square.y[1]

vin_square_t = np.array([vin_square(ti) for ti in sol_square.t])

y0_sin = [0, 1.0] # Initial [G, ATP]
vin_sin = make_sinusoidal(0.0, 0.4, 333)
params_sin = (vin_sin, 0.02, 6.0, 13.0)

sol_sin = solve_ivp(
    bier_glycolysis_ext,
    t_span=t_span,
    y0=y0_sin,
    args=params_sin,
    max_step=0.5,
)
G_sin = sol_sin.y[0]
ATP_sin = sol_sin.y[1]

vin_sin_t = np.array([vin_sin(ti) for ti in sol_sin.t])

##sol = solve_ivp(
##    bier_glycolysis,
##    t_span=t_span,
##    y0=y0,
##    args=params,
##    method="RK45",
##    t_eval=t_eval,
##    rtol=1e-8,
##    atol=1e-10,
##)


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

fig5, ax5 = plt.subplots()
ax5.plot(Vin, G_last[0, :], "o", label="Min $G$ (last 100 samples)")
ax5.plot(Vin, G_last[1, :], "o", label="Max $G$ (last 100 samples)")
ax5.set_title("Bifurcation Diagram of Intracellular Glucose Concentration")
ax5.set_xlabel(r"Glucose inflow rate, $V_{\mathrm{in}}$ ($\mathrm{mM\cdot min^{-1}}$)")
ax5.set_ylabel(r"Intracellular glucose, $G$ ($\mathrm{mM}$)")
ax5.legend()
ax5.grid(True, linestyle="--", alpha=0.5)


fig6, (ax6a, ax6b) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

ax6a.plot(sol_pulse.t, G_pulse, linewidth=2, label="Glucose")
ax6a.plot(sol_pulse.t, ATP_pulse, linewidth=2, label="ATP")
ax6a.set_ylabel("G,ATP (concentration)")
ax6a.set_title("Bier Minimal Glycolysis Model Over Time")
ax6a.grid(True, linestyle="--", alpha=0.5)

ax6b.plot(sol_pulse.t, vin_values, color="tab:orange", linewidth=2)
ax6b.set_xlabel("Time (t)")
ax6b.set_ylabel("G influx rate over time")
ax6b.grid(True, linestyle="--", alpha=0.5)

fig6.tight_layout()

fig7, (ax7a, ax7b) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

ax7a.plot(sol_saw.t, G_saw, linewidth=2, label="Glucose")
ax7a.plot(sol_saw.t, ATP_saw, linewidth=2, label="ATP")
ax7a.set_ylabel("G,ATP (concentration)")
ax7a.set_title("Bier Minimal Glycolysis Model Over Time")
ax7a.grid(True, linestyle="--", alpha=0.5)

ax7b.plot(sol_saw.t, vin_saw_t, color="tab:orange", linewidth=2)
ax7b.set_xlabel("Time (t)")
ax7b.set_ylabel("G influx rate over time")
ax7b.grid(True, linestyle="--", alpha=0.5)

fig7.tight_layout()

fig8, (ax8a, ax8b) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

ax8a.plot(sol_square.t, G_square, linewidth=2, label="Glucose")
ax8a.plot(sol_square.t, ATP_square, linewidth=2, label="ATP")
ax8a.set_ylabel("G,ATP (concentration)")
ax8a.set_title("Bier Minimal Glycolysis Model Over Time")
ax8a.grid(True, linestyle="--", alpha=0.5)

ax8b.plot(sol_square.t, vin_square_t, color="tab:orange", linewidth=2)
ax8b.set_xlabel("Time (t)")
ax8b.set_ylabel("G influx rate over time")
ax8b.grid(True, linestyle="--", alpha=0.5)

fig8.tight_layout()

fig9, (ax9a, ax9b) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)
ax9a.plot(sol_sin.t, G_sin, linewidth=2, label="Glucose")
ax9a.plot(sol_sin.t, ATP_sin, linewidth=2, label="ATP")
ax9a.set_ylabel("G,ATP (concentration)")
ax9a.set_title("Bier Minimal Glycolysis Model Over Time")
ax9a.grid(True, linestyle="--", alpha=0.5)

ax9b.plot(sol_sin.t, vin_sin_t, color="tab:orange", linewidth=2)
ax9b.set_xlabel("Time (t)")
ax9b.set_ylabel("G influx rate over time")
ax9b.grid(True, linestyle="--", alpha=0.5)

fig9.tight_layout()
plt.show()
