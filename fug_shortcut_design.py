# Auto-generated from Jupyter Notebook: FUG Calculation.ipynb
# Paste/run this in Thonny as a normal .py script.

# =============================
# Cell 1
# =============================
# Database
import numpy as np

def get_alkene_data(compounds_list):
    # This dictionary contains the Antoine Coefficients Data
    properties = {
        "1-pentene": [9.13128, 2405.96, -39.63],
        "1-hexene": [9.17558, 2654.81, -47.30],
        "1-heptene": [9.2561, 2895.51, -53.97],
        "1-octene": [9.2397, 3116.52, -60.39],
        "1-nonene": [9.3785, 3305.05, -67.61],
        "1-decene": [9.3796, 3448.18, -76.09],
        "1-undecene": [9.4037, 3589.03, -83.90],
        "1-dodecene": [9.4277, 3729.87, -90.88],
        "1-tridecene": [9.4517, 3856.23, -97.94],
        "1-tetradecene": [9.5310, 4018.01, -102.70]
    }
    
    selected_antoine = []
    # Command to extract only the requested components
    for comp in compounds_list:
        selected_antoine.append(properties[comp])
        
    return selected_antoine

# =============================
# Cell 2
# =============================
def get_Psat(T_Kelvin, component_index, all_values):
    A, B, C = all_values[component_index]
    # CAREFUL: Ensure your Antoine eqn form matches the data
    # (Your code used: ln_P = A - B/(T+C))
    ln_P = A - (B / (T_Kelvin + C))
    return np.exp(ln_P)

# =============================
# Cell 3
# =============================
# Requirement 7: Find the relative volatilities of the components in the feed, distillate and bottoms.

T_top = 332.21  # Example: Bubble point of Distillate
T_feed = 417.90 # Example: Flash Temp of Feed
T_bot = 426.26  # Example: Bubble point of Bottoms

system_components = ["1-pentene", "1-hexene", "1-heptene", "1-octene", "1-nonene", "1-decene", 
                     "1-undecene", "1-dodecene", "1-tridecene", "1-tetradecene"]
                     
antoine_data = get_alkene_data(system_components)

# Identify Key Component Indices
# Python is 0-indexed: Pentene is 0, Hexene (HK) is 1
idx_LK = 0 # 1-pentene
idx_HK = 1 # 1-hexene (Reference)

# Calculate Relative Volatilities (Alpha)
def calculate_alpha(Temp, antoine_data, idx_HK):
    alpha_values = []
    # Get P_sat for the Reference (Heavy Key) at this Temp
    Psat_HK = get_Psat(Temp, idx_HK, antoine_data)
    
    for i in range(len(antoine_data)):
        # Get P_sat for component i
        Psat_i = get_Psat(Temp, i, antoine_data)
        # Alpha = Ki / K_ref = Psat_i / Psat_ref
        alpha = Psat_i / Psat_HK
        alpha_values.append(alpha)
        
    return alpha_values

# Get alphas for all 3 streams
alpha_top = calculate_alpha(T_top, antoine_data, idx_HK)
alpha_feed = calculate_alpha(T_feed, antoine_data, idx_HK)
alpha_bot = calculate_alpha(T_bot, antoine_data, idx_HK)

#--- Display Results
print(f"{'Component': <15} | {'Alpha (Top)': <12} | {'Alpha (Feed)': <12} | {'Alpha (Bot)':<12}")
print("-" * 60)
for i, comp in enumerate(system_components):
    print(f"{comp: <15} | {alpha_top[i]:.4f} | {alpha_feed[i]:.4f} | {alpha_bot[i]:.4f}")

# Calculate Average Alpha for LK (Requirement for Fenske)
alpha_LK_top = alpha_top[idx_LK]
alpha_LK_feed = alpha_feed[idx_LK]
alpha_LK_bot = alpha_bot[idx_LK]

# Geometric Mean (3-point)
alpha_avg = (alpha_LK_top * alpha_LK_feed * alpha_LK_bot)**(1/3)
print("-" * 60)
print(f"Average Relative Volatility (LK/HK): {alpha_avg:.4f}")


# =============================
# Cell 4
# =============================
# Requirement 8: Find the minimum reflux ratio using Underwood. Explain why the constant obtained from the first Underwood equation looks reasonable.

from scipy.optimize import fsolve

# Feed Mole Fraction:
# (Order: C5, C6, C7, C8, C9, C10, C11, C12, C13, C14)
zF = np.array([
    0.0237, # C5
    0.0491, # C6
    0.2884, # C7
    0.2495, # C8
    0.1958, # C9
    0.0681, # C10
    0.0736, # C11
    0.0272, # C12
    0.0140, # C13
    0.0105  # C14
])

# Tops Mole Fraction:
xD = np.array([
    0.9923, # C5
    0.0077, # C6
    0.0,    # C7
    0.0,    # C8
    0.0,    # C9
    0.0,    # C10
    0.0,    # C11
    0.0,    # C12
    0.0,    # C13
    0.0     # C14
])

# Average Relative Volatilities (from Requirement 7) here:
# HK is C6 (reference) and has alpha = 1.0.
alpha_avg_arr = np.array([
    2.3378, # C5 (LK)
    1.0000, # C6 (HK)
    0.4476, # C7
    0.1875, # C8
    0.0955, # C9
    0.0450, # C10
    0.0215, # C11
    0.0103, # C12
    0.0049, # C13
    0.0024  # C14
])

# Feed Quality (q) from Requirement 6
q = 1.0 # Change this if your feed is not Saturated Liquid

def underwood_1(phi, alpha, zF, q):
    # Solves for phi using Feed composition
    return np.sum((alpha * zF) / (alpha - phi)) - (1 - q)

def underwood_2(phi, alpha, xD):
    # Solves for Rmin using Distillate composition
    return np.sum((alpha * xD) / (alpha - phi)) - 1

# 1. Find the root (phi)
# Search between alpha_HK (1.0) and alpha_LK (e.g. 2.45)
guess_phi = 1.1
phi_root = fsolve(underwood_1, guess_phi, args=(alpha_avg_arr, zF, q))
phi = phi_root[0]

print(f"Root value (phi): {phi:.4f}")

# 2. Check Validity
alpha_LK = alpha_avg_arr[0]
if 1.0 < phi < alpha_LK:
    print("Check: Phi is valid.")
else:
    print(f"WARNING: Phi {phi:.4f} is not between 1.0 and {alpha_LK:.4f}")

# 3. Calculate Minimum Reflux (Rmin)
Rmin = underwood_2(phi, alpha_avg_arr, xD)

print("-" * 30)
print(f"Minimum Reflux Ratio (Rmin): {Rmin:.4f}")
print("-" * 30)


# =============================
# Cell 5
# =============================
# Requirement 10: Find the minimum number of stages, e.g., using Fenske.

#--- STEP 1: DEFINE INPUTS (Using data from your Excel images)

# Mole Fractions in Distillate (xD) and Bottoms (xB)
# You only strictly need the LK (Index 0) and HK (Index 1) values here.
# Values taken from your images
xD_LK = 0.992343 # C5 in Tops
xD_HK = 0.007657 # C6 in Tops

xB_LK = 0.000223 # C5 in Bottoms
xB_HK = 0.050077 # C6 in Bottoms

# Average Volatility of Light Key (From Req 7)
# Using the geometric mean you calculated earlier: 2.3378
alpha_avg_LK = 2.3378

# STEP 2: FENSKE CALCULATION

# The Fenske Equation:
# N_min = ln( (xD_LK / xB_LK) * (xB_HK / xD_HK) ) / ln(alpha_avg)

numerator_term = (xD_LK / xB_LK) * (xB_HK / xD_HK)
Nmin = np.log(numerator_term) / np.log(alpha_avg_LK)

# STEP 3: OUTPUT

print(f"Separation Factor (Numerator): {numerator_term:.2f}")
print(f"Average Volatility Used: {alpha_avg_LK}")
print("-" * 40)
print(f"Minimum Stages (Nmin): {Nmin:.4f}")
print(f"Approximate Equilibrium Stages: {round(Nmin)}")
print("-" * 40)


# =============================
# Cell 6
# =============================
# Requirement 11: Use the Gilliland correlation to find the actual number of theoretical stages required

import matplotlib.pyplot as plt

# STEP 1: YOUR INPUTS
# Replace these with your calculated values
N_min = 12.1037 # Replace with your result from Requirement 10 (Fenske)
R_min = 6.0757  # Your result from Requirement 8
R_factor = 1.3  # Your choice for Requirement 9 (e.g., 1.2 to 1.5 times Rmin)

# Calculate Operating Reflux
R_op = R_factor * R_min

#--- STEP 2: GILLILAND CALCULATION (Molokanov Equation)
# This approximates the curve seen in textbooks
def gilliland_stages(N_min, R_min, R_op):
    # X-axis: Reflux Correlation Parameter
    X = (R_op - R_min) / (R_op + 1)
    # Y-axis: Stage Correlation Parameter (Molokanov approx)
    Y = 1 - np.exp(((1 + 54.4*X) / (11 + 117.2*X)) * ((X - 1) / np.sqrt(X)))
    # Solve for Actual Stages (N)
    # Rearranging Y = (N - N_min) / (N + 1)
    N_actual = (Y + N_min) / (1 - Y)
    return X, Y, N_actual

# Run Calculation
X_design, Y_design, N_theo = gilliland_stages(N_min, R_min, R_op)

print("-" * 40)
print(f"Operating Reflux (R): {R_op:.2f}")
print(f"Gilliland X-Value: {X_design:.4f}")
print(f"Gilliland Y-Value: {Y_design:.4f}")
print(f"Theoretical Stages (N): {N_theo:.2f} (Round up to {np.ceil(N_theo):.0f})")
print("-" * 40)

# STEP 3: VISUALIZE THE GRAPH
# Generate points for the smooth curve
x_plot = np.linspace(0.01, 0.9, 100)
y_plot = 1 - np.exp(((1 + 54.4*x_plot) / (11 + 117.2*x_plot)) * ((x_plot - 1) / np.sqrt(x_plot)))

plt.figure(figsize=(8, 6))
plt.plot(x_plot, y_plot, 'b', label='Gilliland Correlation Curve')
plt.plot(X_design, Y_design, 'ro', markersize=10, label='Your Design Point')

# Annotations
plt.title(f'Gilliland Correlation Chart (Group 7)\nR = {R_op:.2f}, N = {N_theo:.1f}')
plt.xlabel('Reflux Parameter: (R - Rmin) / (R + 1)')
plt.ylabel('Stage Parameter: (N - Nmin) / (N + 1)')
plt.grid(True, which='both', linestyle='--')
plt.legend()
plt.show()


# =============================
# Cell 7
# =============================
# Requirement 12: Determine the feed point location.

# STEP 1: GATHER INPUTS
# Values from your previous Excel/Images
z_LK = 0.0237 # Feed Mole Fraction C5 (LK)
z_HK = 0.0491 # Feed Mole Fraction C6 (HK)

xD_HK = 0.007657 # Distillate Mole Fraction C6
xB_LK = 0.000223 # Bottoms Mole Fraction C5

# Molar Flows (kmol/h)
B_flow = 384581.57 # Bottoms Molar Flow
D_flow = 9321.25   # Distillate Molar Flow

# Total Stages from Req 11 (Use your exact calculated value)
N_total = 23.1 # Example from your Gilliland Plot

# STEP 2: KIRKBRIDE CALCULATION

# Calculate the term inside the log brackets
term1 = (z_HK / z_LK)
term2 = (B_flow / D_flow)
term3 = (xB_LK / xD_HK) ** 2

kirkbride_argument = term1 * term2 * term3

# Calculate Log Ratio (base 10 is standard for Kirkbride, but ratio is same for ln)
# The equation is log10(Nr/Ns) = 0.206 * log10(argument)
log_ratio = 0.206 * np.log10(kirkbride_argument)

# Convert back to actual ratio (Nr / Ns)
ratio_Nr_Ns = 10 ** log_ratio

# STEP 3: SOLVE FOR FEED STAGE
# N_total = Nr + Ns
# Nr = ratio * Ns
# Therefore: Ns * (1 + ratio) = N_total

Ns = N_total / (1 + ratio_Nr_Ns)
Nr = Ns * ratio_Nr_Ns

feed_stage = np.floor(Nr) + 1 # Rounding appropriately

# STEP 4: REPORT
print("-" * 40)
print(f"Kirkbride Ratio (Nr/Ns): {ratio_Nr_Ns:.4f}")
print(f"Rectifying Stages (Nr): {Nr:.2f}")
print(f"Stripping Stages (Ns): {Ns:.2f}")
print("-" * 40)
print(f"Optimal Feed Location: Stage {int(feed_stage)}")
print("(Counting from the Top Condenser)")
print("-" * 40)