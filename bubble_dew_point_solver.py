import math

# ----------------------------
# USER DATA
# ----------------------------
P_bar = 2.5                      # system pressure (bar)
P_atm = P_bar / 1.01325          # convert to atm (because Antoine gives atm)

streams_kgph = {
    "Feed":   {"C5": 654, "C6": 1625, "C7": 11143, "C8": 11017, "C9": 9726, "C10": 3759, "C11": 4466, "C12": 1805, "C13": 1004, "C14+": 814},
    "Tops":   {"C5": 648, "C6": 6,    "C7": 0,     "C8": 0,     "C9": 0,    "C10": 0,    "C11": 0,    "C12": 0,    "C13": 0,    "C14+": 0},
    "Bottoms":{"C5": 6,   "C6": 1619, "C7": 11143, "C8": 11017, "C9": 9726, "C10": 3759, "C11": 4466, "C12": 1805, "C13": 1004, "C14+": 814},
}

MW = {  # kg/kmol
    "C5":  14.027 * 5,
    "C6":  14.027 * 6,
    "C7":  14.027 * 7,
    "C8":  14.027 * 8,
    "C9":  14.027 * 9,
    "C10": 14.027 * 10,
    "C11": 14.027 * 11,
    "C12": 14.027 * 12,
    "C13": 14.027 * 13,
    "C14+":14.027 * 14,
}

# Antoine form: ln(Psat_atm) = A - B/(T + C)
ANTOINE = {
    "C5":  (9.13128, 2405.96, -39.63),
    "C6":  (9.17558, 2654.81, -47.3),
    "C7":  (9.2561,  2895.51, -53.97),
    "C8":  (9.2397,  3116.52, -60.39),
    "C9":  (9.3785,  3305.05, -67.61),
    "C10": (9.3796,  3448.18, -76.09),
    "C11": (9.4037,  3589.03, -83.90),
    "C12": (9.4277,  3729.87, -90.88),
    "C13": (9.4517,  3856.23, -97.94),
    "C14+":(9.5310,  4018.01, -102.70),
}

# ----------------------------
# HELPERS
# ----------------------------

def normalize(d):
    s = sum(d.values())
    return {k: v/s for k, v in d.items()}

def mass_to_mole_fracs(mdot_kgph):
    ndot = {}
    for comp, m in mdot_kgph.items():
        ndot[comp] = 0.0 if m <= 0 else m / MW[comp]
    return normalize(ndot)

def psat_atm(comp, T):
    A, B, C = ANTOINE[comp]
    return math.exp(A - B/(T + C))   

def dpsat_dT(comp, T):
    A, B, C = ANTOINE[comp]
    Psat = psat_atm(comp, T)
    return Psat * (B / (T + C)**2)

def tsat_at_P(comp, P_sys_atm):
    A, B, C = ANTOINE[comp]
    return (B / (A - math.log(P_sys_atm))) - C

# ----------------------------
# BUBBLE & DEW SOLVERS
# ----------------------------

def bubble_point_T(P_sys, x, tol=1e-10):
    Tsat = {c: tsat_at_P(c, P_sys) for c in x if x[c] > 0}
    T = sum(x[c] * Tsat[c] for c in Tsat)

    for _ in range(100):
        sum_Kx = 0.0
        dsumKx = 0.0

        for comp, xi in x.items():
            if xi <= 0:
                continue
            Ki = psat_atm(comp, T) / P_sys
            sum_Kx += Ki * xi
            dsumKx += (dpsat_dT(comp, T)/P_sys) * xi

        F = 1.0 - sum_Kx
        dF = -dsumKx

        if abs(F) < tol:
            y = normalize({c: (psat_atm(c, T)/P_sys)*x[c] for c in x})
            return T, y

        T -= F/dF

    raise RuntimeError("Bubble did not converge")

def dew_point_T(P_sys, y, tol=1e-10):
    Tsat = {c: tsat_at_P(c, P_sys) for c in y if y[c] > 0}
    T = sum(y[c] * Tsat[c] for c in Tsat)

    for _ in range(100):
        sum_yK = 0.0
        dsum_yK = 0.0

        for comp, yi in y.items():
            if yi <= 0:
                continue
            Ki = psat_atm(comp, T) / P_sys
            sum_yK += yi / Ki
            dsum_yK += yi * (-(dpsat_dT(comp,T)/P_sys) / (Ki**2))

        F = 1.0 - sum_yK
        dF = -dsum_yK

        if abs(F) < tol:
            x = normalize({c: y[c]/(psat_atm(c,T)/P_sys) for c in y})
            return T, x

        T -= F/dF

    raise RuntimeError("Dew did not converge")

# ----------------------------
# RUN (pretty tables)
# ----------------------------
try:
    from tabulate import tabulate
    HAVE_TABULATE = True
except ImportError:
    HAVE_TABULATE = False

def make_comp_table(z, yb, xd):
    rows = []
    for c in z.keys():   # preserves dictionary order
        rows.append([c, z[c], yb[c], xd[c]])
    return rows

def print_table(title, headers, rows, floatfmt=".6f"):
    print("\n" + title)
    if HAVE_TABULATE:
        print(tabulate(rows, headers=headers, tablefmt="github", floatfmt=floatfmt))


def sums_row(z, yb, xd):
    return ["SUM", sum(z.values()), sum(yb.values()), sum(xd.values())]

for name, mdot in streams_kgph.items():
    z = mass_to_mole_fracs(mdot)

    Tb, yb = bubble_point_T(P_atm, z)
    Td, xd = dew_point_T(P_atm, z)

    # Summary header
    print("\n" + "="*60)
    print(f"{name}  |  P = {P_bar:.3f} bar ({P_atm:.5f} atm)")
    print(f"Bubble T = {Tb:.2f} K ({Tb-273.15:.2f} °C)   |   Dew T = {Td:.2f} K ({Td-273.15:.2f} °C)")
    print("="*60)

    # Composition table
    rows = make_comp_table(z, yb, xd)
    rows.append(sums_row(z, yb, xd))
    print_table(
        title="Compositions (sorted by z)",
        headers=["Component", "z (input)", "y @ bubble", "x @ dew"],
        rows=rows,
        floatfmt=".6f",
    )