# Bier Minimal Glycolysis Model

Implementation of Bier Minimal Glycolysis Model of a yest cells. 
The Bier model tracks $G$ and $T$ with constant inflow $V_{\text{in}}$:

$$
\begin{aligned}
\frac{dG}{dt} &= V_{\text{in}} - k_1 G T \\
\frac{dT}{dt} &= 2 k_1 G T - \frac{k_p T}{T + K_m}
\end{aligned}
$$

Where:\
$G$: Intracellular Glucose concentration\
$T$: Intracellular ATP concentration\
$V_{\text{in}}$: Constant rate of glucose inflow into the cell\
$k_1$: Rate constant representing the lumped activity of the upper glycolytic enzymes (specifically phosphofructokinase, PFK). (The enzymes that prepare the glucose molecule to be cut)\
$k_p$: Maximum velocity of ATP consumption by cellular processes\
$K_m$: Michaelis-Menten constant representing the ATP concentration at which ATP consumption runs at half-maximal speed

## Dependencies
### For Python
matplotlib \
numpy \
scipy \
sklearn 

## Usage
### Python
The functions are written on bier.py file along with some examples of their usage. Copy, modify and paste in your code.
## References

- Bier, M., Bakker, B. M., & Westerhoff, H. V. (2000). How Yeast Cells Synchronize Their Glycolytic Oscillations: A Perturbation Analytic Treatment. *Biophysical Journal*, 78(3), 1087–1093. DOI: `10.1016/S0006-3495(00)76667-7` | PMC ID: `PMC1300712`
- Bier, M., Teusink, B., Kholodenko, B. N., & Westerhoff, H. V. (1996). Control analysis of glycolytic oscillations. *Biophysical Chemistry*, 62(1–3), 15–24. DOI: `10.1016/S0301-4622(96)02195-3`