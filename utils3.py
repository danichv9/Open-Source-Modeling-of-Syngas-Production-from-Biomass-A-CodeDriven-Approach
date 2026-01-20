# utils3.py
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from unit_registry3 import ureg, Q_
from properties3 import R_gas, T_reactor, reactor_species, kinetic_params # Importa kinetic_params aquí
from thermodynamics3 import rate

# === REACTOR GEOMETRY ===
D = 0.49  # m
L = 1.2   # m
A_cs = np.pi * (D/2)**2
P_reactor = Q_(101325, ureg.pascal)

# === REACTOR EQUATIONS ===
def pfr_odes(z, N):
    N = np.clip(N, 0, None)
    N_gas, C = N[:-1], N[-1]
    CO, CO2, H2, H2O, CH4, O2, N2, S = N_gas

    n_total = Q_(np.sum(N_gas), ureg.kmol / ureg.s)
    v_flow = (n_total * R_gas * T_reactor / P_reactor).to(ureg.m**3 / ureg.s)

    def conc(x): return max((Q_(x, ureg.kmol / ureg.s) / v_flow).to(ureg.kmol / ureg.m**3).magnitude, 1e-20)

    c_CO, c_CO2, c_H2, c_H2O, c_CH4, c_O2, c_N2, c_S = map(conc, N_gas)
    c_C = conc(C)

    r1 = rate(**kinetic_params["r1"], concs=[(c_O2, 1)])
    r2 = rate(**kinetic_params["r2"], concs=[(c_CH4, 0.7), (c_O2, 0.8)])
    r3 = rate(**kinetic_params["r3"], concs=[(c_H2, 1), (c_O2, 1)])
    r4 = rate(**kinetic_params["r4"], concs=[(c_CO, 1), (c_O2, 0.25)])
    r7 = rate(**kinetic_params["r7"], concs=[(c_C, 1), (c_H2O, 1)])
    r8 = rate(**kinetic_params["r8"], concs=[(c_C, 1)])
    r9 = rate(**kinetic_params["r9"], concs=[(c_C, 1), (c_H2, 1)])
    r10 = rate(**kinetic_params["r10"], concs=[(c_CO, 1), (c_H2O, 1)])
    r11 = rate(**kinetic_params["r11"], concs=[(c_CO2, 1), (c_H2, 0.5)])
    r12 = rate(**kinetic_params["r12"], concs=[(c_CH4, 1), (c_H2O, 0.5)])

    dN_dV = [
        0.5*r1 + r2 - r4 + r7 + 2*r8 - r10 + r11 + r12,
        0.75*r1 + r4 + r10 - r11,
        2*r2 - r3 + r7 - 2*r9 + r10 - r11 + 3*r12,
        r3 - r7 - r10 + r11 - r12,
        -r2 + r9 - r12,
        -r1 - 0.5*r2 - 0.5*r3 - 0.5*r4,
        0.0,
        0.0,
        -1.25*r1 - r7 - r8 - r9
    ]

    return [val * A_cs for val in dN_dV]

def integrate_reactor(n0_pfr, z_span):
    sol = solve_ivp(pfr_odes, (0, L), n0_pfr, t_eval=z_span, method='BDF', rtol=1e-6, atol=1e-9)
    return sol

def calculate_exit_fractions(sol):
    N_final = np.clip(sol.y[:, -1], 0, None)
    total_gas = np.sum(N_final[:-1])
    molar_fractions_exit = {sp: N_final[i] / total_gas for i, sp in enumerate(reactor_species[:-1])}
    return molar_fractions_exit

def calculate_reaction_profiles(sol, z_vals):
    molar_fractions = {sp: [] for sp in reactor_species[:-1]}  # excluye C sólido
    r_profiles = {f"r{i}": [] for i in [1, 2, 3, 4, 7, 8, 9, 10, 11, 12]}

    for j in range(len(z_vals)):
        N = np.clip(sol.y[:, j], 0, None)
        N_gas = N[:-1]  # gases sin C sólido
        C = N[-1]

        n_total_gas = Q_(np.sum(N_gas), ureg.kmol / ureg.s)
        v_flow = (n_total_gas * R_gas * T_reactor / P_reactor).to(ureg.m**3 / ureg.s)

        def conc(x):
            return max((Q_(x, ureg.kmol / ureg.s) / v_flow).to(ureg.kmol / ureg.m**3).magnitude, 1e-20)

        c_CO, c_CO2, c_H2, c_H2O, c_CH4, c_O2, c_N2, c_S = map(conc, N_gas)
        c_C = conc(C)

        # Calculate mole fractions of gases
        total_gas_moles = np.sum(N_gas)
        for idx, sp in enumerate(reactor_species[:-1]):
            mol_frac = N_gas[idx] / total_gas_moles if total_gas_moles > 0 else 0.0
            molar_fractions[sp].append(mol_frac)

        # Reaction rates
        r_profiles["r1"].append(rate(kinetic_params["r1"]["A"], kinetic_params["r1"]["Ea"], [(c_O2, 1)]))
        r_profiles["r2"].append(rate(kinetic_params["r2"]["A"], kinetic_params["r2"]["Ea"], [(c_CH4, 0.7), (c_O2, 0.8)]))
        r_profiles["r3"].append(rate(kinetic_params["r3"]["A"], kinetic_params["r3"]["Ea"], [(c_H2, 1), (c_O2, 1)]))
        r_profiles["r4"].append(rate(kinetic_params["r4"]["A"], kinetic_params["r4"]["Ea"], [(c_CO, 1), (c_O2, 0.25)]))
        r_profiles["r7"].append(rate(kinetic_params["r7"]["A"], kinetic_params["r7"]["Ea"], [(c_C, 1), (c_H2O, 1)]))
        r_profiles["r8"].append(rate(kinetic_params["r8"]["A"], kinetic_params["r8"]["Ea"], [(c_C, 1), (c_CO2, 1)]))
        r_profiles["r9"].append(rate(kinetic_params["r9"]["A"], kinetic_params["r9"]["Ea"], [(c_C, 1)]))
        r_profiles["r10"].append(rate(kinetic_params["r10"]["A"], kinetic_params["r10"]["Ea"], [(c_CO, 1), (c_H2O, 1)]))
        r_profiles["r11"].append(rate(kinetic_params["r11"]["A"], kinetic_params["r11"]["Ea"], [(c_CO2, 1), (c_H2, 0.5)]))
        r_profiles["r12"].append(rate(kinetic_params["r12"]["A"], kinetic_params["r12"]["Ea"], [(c_CH4, 1), (c_H2O, 0.5)]))

    return z_vals, molar_fractions, r_profiles

def plot_molar_fractions(z_vals, molar_fractions):
    plt.figure(figsize=(8, 6))
    for sp, values in molar_fractions.items():
        plt.plot(z_vals, values, label=sp, linewidth=2.5)

    # Label three points of H2
    z = z_vals
    y = molar_fractions['H2']  # Or any other species

    # Label the starting point
    plt.text(z[0], y[0], f"{y[0]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    # Label a midpoint
    middle_idx = len(z) // 2
    plt.text(z[middle_idx], y[middle_idx], f"{y[middle_idx]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    # Label the end point
    plt.text(z[-1], y[-1], f"{y[-1]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    #  # Label three points of CO
    z = z_vals
    y = molar_fractions['CO']  # O cualquier otra especie

    # Label the starting point
    plt.text(z[0], y[0], f"{y[0]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    # Label a midpoint
    middle_idx = len(z) // 2
    plt.text(z[middle_idx], y[middle_idx], f"{y[middle_idx]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

     # Label the end point
    plt.text(z[-1], y[-1], f"{y[-1]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    #  Label three points of H2 CO2
    z = z_vals
    y = molar_fractions['CO2']  # O cualquier otra especie

    # Label the starting point
    plt.text(z[0], y[0], f"{y[0]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    # Label a midpoint
    middle_idx = len(z) // 2
    plt.text(z[middle_idx], y[middle_idx], f"{y[middle_idx]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    # Label the end point
    plt.text(z[-1], y[-1], f"{y[-1]:.3f}", fontsize=12, color='black', verticalalignment='bottom')

    plt.xlabel("Reactor length (m)")
    plt.ylabel("Mole Fraction (-)")
    plt.xlim(0, 1.2)  # X-axis limit set to 1.2 m
    plt.grid(True)
    plt.legend()
    # plt.title("Mole fractions of gases")
    plt.tight_layout()
    plt.show()
    plt.savefig("reactor_mole_fractions.jpg", dpi=300)  # high dpi for good quality

def configure_plots():
    plt.rcParams.update({
        'text.usetex': False,             # do not use LaTeX
        'mathtext.fontset': 'stixsans',        # use compatible font (you can also try 'dejavusans')
        'font.family': 'DejaVu Sans'          # commonly available source
    })