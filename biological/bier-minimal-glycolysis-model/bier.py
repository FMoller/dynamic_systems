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

# Initial parameters
#params = (0.36, 0.02, 6.0, 12.0)  # (Vin, k1, kp, Km)
params = (0.92, 0.02, 6.0, 13.0)  # (Vin, k1, kp, Km)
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

fig3, ax3 = plt.subplots()
ax3.plot(G_norm,ATP_norm)
ax1.set_title("Bier Minimal Glycolysis Model Phase Space Diagram")
ax3.set_xlabel("Normalized Glycolysis concentration [0, 1]")
ax3.set_ylabel("Normalized ATP concentration [0, 1]")
plt.show()
