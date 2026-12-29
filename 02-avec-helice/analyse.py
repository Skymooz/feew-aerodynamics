import os
import sys
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

project_dir = os.path.dirname(os.path.abspath(__file__))
base_dir = os.path.join(project_dir, 'resultats')
os.makedirs(base_dir, exist_ok=True)

# ---------- CONSTANTES ET SPÉCIFICATIONS ----------
rho = 1.112            # Masse volumique de l'air (kg/m^3)
D_prop = 0.340         # Diamètre de l'hélice (m)
R = D_prop / 2.0       # Rayon de l'hélice (m)
A = np.pi * R**2       # Surface du disque (m^2)
B = 2                  # Nombre de pales
P_max = 1200.0         # Puissance maximale (W)
N_rpm = 7000.0         # Vitesse de rotation (RPM)
Omega = N_rpm * (2 * np.pi / 60.0)  # Vitesse angulaire (rad/s)

# Conditions de vol (Variante A : Croisière)
V_des = 33.0           # Vitesse d'avancement (m/s)
T_req = 15.0           # Poussée requise (N)

# ---------- ÉTAPE 1 : PRE-DIMENSIONNEMENT DE FROUDE ----------
v_i = 0.5 * (np.sqrt(V_des**2 + (2 * T_req) / (rho * A)) - V_des)
P_ideal = T_req * (V_des + v_i)
eta_i = V_des / (V_des + v_i)

print("--- RÉSULTATS FROUDE (VARIANTE A) ---")
print(f"Vitesse induite (v_i)         : {v_i:.3f} m/s")
print(f"Puissance idéale (P_ideal)    : {P_ideal:.1f} W (Marge vs P_max: {P_max - P_ideal:.1f} W)")
print(f"Rendement idéal (eta_i)       : {eta_i:.3f}\n")

# ---------- ÉTAPE 2 : DISCRÉTISATION ALIGNÉE OPENVSP (0.20 à 1.00) ----------
N_r = 40
r_hub = 0.20 * R                        # Rayon du moyeu fixé à 20%
r_k = np.linspace(r_hub, R, N_r)       # Stations de r/R = 0.20 à 1.00
dr = (R - r_hub) / (N_r - 1)           # Pas d'intégration entre bornes

V_a = V_des + v_i       # Vitesse axiale uniforme
V_t = Omega * r_k       # Vitesse tangentielle à chaque station
W = np.sqrt(V_a**2 + V_t**2)
phi = np.arctan2(V_a, V_t)  # Angle d'inflow (rad)

# ---------- ÉTAPE 3 : PROFIL AIRFOIL (CLARK Y) ET GÉOMÉTRIE ----------
Cl_alpha, Cl0, Cd0 = 5.73, 0.40, 0.013
alpha_star = np.radians(5.0)  # Angle d'attaque de calcul (5 deg)
Cl_opt = Cl0 + Cl_alpha * alpha_star
beta = phi + alpha_star       # Angle de calage / vrillage (rad)

# Première estimation de la corde
c_raw = (2 * T_req) / (N_r * B * rho * (W**2) * Cl_opt * dr)

# ---------- ÉTAPE 4 & 5 : CALCULS DES FORCES ET AJUSTEMENT DE LA CORDE ----------
def calculer_forces_pales(c_pales, beta_pales, phi_pales, W_pales):
    alpha = beta_pales - phi_pales
    Cl = Cl0 + Cl_alpha * alpha
    Cd = Cd0
    dL = 0.5 * rho * (W_pales**2) * c_pales * Cl * dr
    dD = 0.5 * rho * (W_pales**2) * c_pales * Cd * dr
    dT = B * (dL * np.cos(phi_pales) - dD * np.sin(phi_pales))
    dQ = B * r_k * (dL * np.sin(phi_pales) + dD * np.cos(phi_pales))
    return dT.sum(), Omega * dQ.sum()

# Bisection pour ajuster la corde avec la limite c_max
c_max = 0.25 * R
lo, hi = 0.5, 5.0
for _ in range(60):
    scale = 0.5 * (lo + hi)
    c_try = np.minimum(c_raw * scale, c_max)
    T_try, _ = calculer_forces_pales(c_try, beta, phi, W)
    if T_try < T_req:
        lo = scale
    else:
        hi = scale

c = np.minimum(c_raw * scale, c_max)
T_final, P_final = calculer_forces_pales(c, beta, phi, W)

print("--- CONVERGENCE DE LA GÉOMÉTRIE ---")
print(f"Facteur d'échelle corde : {scale:.3f}")
print(f"Poussée obtenue (T)     : {T_final:.2f} N (Cible: {T_req:.1f} N)")
print(f"Puissance à l'arbre (P) : {P_final:.1f} W (Marge vs P_max: {P_max - P_final:.1f} W)")
print(f"Rendement de l'hélice   : {T_final * V_des / P_final:.3f}\n")

# Tracé Figure 1 : Distribution radiale de corde c(r/R) et de vrillage beta(r/R)
fig1, ax1 = plt.subplots(1, 2, figsize=(11, 4.3))
r_norm = r_k / R

ax1[0].plot(r_norm, c * 1000.0, 'b-o', markersize=4, label='Corde ajustée')
ax1[0].axhline(c_max * 1000.0, color='r', ls='--', lw=1.2, label=f'Limite $c_{{max}}$ ({c_max*1000:.1f} mm)')
ax1[0].set_xlabel('Rayon normalisé $r/R$ [-]')
ax1[0].set_ylabel('Corde $c$ [mm]')
ax1[0].set_title('Distribution radiale de corde $c(r/R)$')
ax1[0].grid(True)
ax1[0].legend()

ax1[1].plot(r_norm, np.degrees(beta), 'g-s', markersize=4)
ax1[1].set_xlabel('Rayon normalisé $r/R$ [-]')
ax1[1].set_ylabel(r'Angle de calage $\beta$ [deg]')
ax1[1].set_title(r'Distribution radiale de vrillage $\beta(r/R)$')
ax1[1].grid(True)

plt.tight_layout()
plt.savefig(os.path.join(base_dir, 'phase1_blade_geometry.png'), dpi=300)

# ---------- ÉTAPE 6 : RÉSOLUTION BEMT LOCALE & BALAYAGE EN VITESSE ----------
alpha_stall = np.radians(10.0)
Cl_max = Cl0 + Cl_alpha * alpha_stall
Cd_max, K_d = 1.3, 0.02
Cd_stall = Cd0 + K_d * (Cl_max - Cl_opt)**2

sa, ca = np.sin(alpha_stall), np.cos(alpha_stall)
A1 = Cd_max / 2.0
A2 = (Cl_max - Cd_max * sa * ca) * sa / (ca**2)
B1 = Cd_max
B2 = (Cd_stall - Cd_max * (sa**2)) / ca

def polaire_profil(alpha):
    pre_crochage = np.abs(alpha) <= alpha_stall
    Cl_pre = np.clip(Cl0 + Cl_alpha * alpha, -Cl_max, Cl_max)
    Cd_pre = Cd0 + K_d * (Cl_pre - Cl_opt)**2

    a = np.clip(np.abs(alpha), 1e-3, np.pi / 2.0 * 0.999)
    Cl_post = np.sign(alpha) * (A1 * np.sin(2 * a) + A2 * (np.cos(a)**2) / np.sin(a))
    Cd_post = B1 * (np.sin(a)**2) + B2 * np.cos(a)
    return np.where(pre_crochage, Cl_pre, Cl_post), np.where(pre_crochage, Cd_pre, Cd_post)

def forces_elementaires(vi_loc, V_inf_val, c_val, beta_val):
    Va_l = V_inf_val + vi_loc
    Vt_l = Omega * r_k
    W_l = np.sqrt(Va_l**2 + Vt_l**2)
    phi_l = np.arctan2(Va_l, Vt_l)

    Cl, Cd = polaire_profil(beta_val - phi_l)
    dL = 0.5 * rho * (W_l**2) * c_val * Cl * dr
    dD = 0.5 * rho * (W_l**2) * c_val * Cd * dr
    dT = B * (dL * np.cos(phi_l) - dD * np.sin(phi_l))
    dQ = B * r_k * (dL * np.sin(phi_l) + dD * np.cos(phi_l))
    return dT, dQ

def residu_bemt(vi_loc, V_inf_val, c_val, beta_val):
    dT_blade, _ = forces_elementaires(vi_loc, V_inf_val, c_val, beta_val)
    dT_mom = 4.0 * np.pi * rho * r_k * (V_inf_val + vi_loc) * vi_loc * dr
    return dT_blade - dT_mom

def resoudre_bemt(V_inf_val, c_val, beta_val):
    lo_v = np.full(N_r, -0.45 * V_inf_val)
    hi_v = np.full(N_r, 150.0)

    for _ in range(80):
        mid_v = 0.5 * (lo_v + hi_v)
        res_mid = residu_bemt(mid_v, V_inf_val, c_val, beta_val)
        res_lo = residu_bemt(lo_v, V_inf_val, c_val, beta_val)

        meme_signe = np.sign(res_mid) == np.sign(res_lo)
        lo_v = np.where(meme_signe, mid_v, lo_v)
        hi_v = np.where(meme_signe, hi_v, mid_v)

    vi_loc_final = 0.5 * (lo_v + hi_v)
    dT, dQ = forces_elementaires(vi_loc_final, V_inf_val, c_val, beta_val)
    return dT.sum(), Omega * dQ.sum(), vi_loc_final

# Balayage V_inf in [0, 40] m/s à N = 7000 RPM
V_sweep = np.linspace(0.0, 40.0, 41)
T_sweep, P_sweep, eta_sweep = [], [], []

for V_val in V_sweep:
    T_v, P_v, _ = resoudre_bemt(V_val, c, beta)
    T_sweep.append(T_v)
    P_sweep.append(P_v)
    eta_sweep.append((T_v * V_val / P_v) if (P_v > 0 and T_v > 0) else 0.0)

T_sweep = np.array(T_sweep)
P_sweep = np.array(P_sweep)
eta_sweep = np.array(eta_sweep)

# Tracé Figure 2 : Courbes de performance T(V), P_shaft(V), eta_prop(V)
fig2, ax2 = plt.subplots(1, 3, figsize=(15, 4.5))

ax2[0].plot(V_sweep, T_sweep, 'b-o', markersize=3.5, label='BEMT ($N=7000$ RPM)')
ax2[0].axvline(V_des, color='gray', ls=':', label=f'$V_{{design}} = {V_des}$ m/s')
ax2[0].axhline(T_req, color='r', ls='--', label=f'$T_{{req}} = {T_req}$ N')
ax2[0].set_xlabel(r'Vitesse $V_\infty$ [m/s]')
ax2[0].set_ylabel('Poussée $T$ [N]')
ax2[0].set_title(r'Poussée $T(V_\infty)$')
ax2[0].grid(True)
ax2[0].legend()

ax2[1].plot(V_sweep, P_sweep, 'm-s', markersize=3.5, label=r'$P_{shaft}$')
ax2[1].axvline(V_des, color='gray', ls=':')
ax2[1].axhline(P_max, color='r', ls='--', label=f'$P_{{max}} = {P_max:.0f}$ W')
ax2[1].set_xlabel(r'Vitesse $V_\infty$ [m/s]')
ax2[1].set_ylabel(r'Puissance à l\'arbre $P_{shaft}$ [W]')
ax2[1].set_title(r'Puissance $P_{shaft}(V_\infty)$')
ax2[1].grid(True)
ax2[1].legend()

ax2[2].plot(V_sweep, eta_sweep * 100.0, 'g-^', markersize=3.5, label=r'$\eta_{prop}$')
ax2[2].axvline(V_des, color='gray', ls=':', label=f'$V_{{design}} = {V_des}$ m/s')
ax2[2].set_xlabel(r'Vitesse $V_\infty$ [m/s]')
ax2[2].set_ylabel(r'Rendement propulsif $\eta_{prop}$ [%]')
ax2[2].set_title(r'Rendement $\eta_{prop}(V_\infty)$')
ax2[2].grid(True)
ax2[2].legend()

plt.tight_layout()
plt.savefig(os.path.join(base_dir, 'phase1_performance_curves.png'), dpi=300)

# ---------- ÉTAPE 7 : EXPORTATION CSV (0.20 à 1.00) ----------
df_vsp = pd.DataFrame({
    'r/R': np.round(r_k / R, 4),
    'c_m': c,
    'beta_deg': np.degrees(beta)
})
df_vsp.to_csv(os.path.join(base_dir, 'openvsp_blade_variant_A.csv'), index=False)

# ---------- ÉTAPE 8 : POST-TRAITEMENT VSPAERO (PARTIE 3c) ----------
def lire_polar_vspaero(filepath):
    header_idx = 0
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        for i, line in enumerate(f):
            tokens = line.split()
            if ('AoA' in tokens or 'Alpha' in tokens) and ('CL' in tokens or 'CLtot' in tokens):
                header_idx = i
                break
    df = pd.read_csv(filepath, sep=r'\s+', skiprows=header_idx)
    aoa_c = 'AoA' if 'AoA' in df.columns else 'Alpha'
    df[aoa_c] = pd.to_numeric(df[aoa_c], errors='coerce')
    df = df.dropna(subset=[aoa_c]).reset_index(drop=True)
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    return df

path_gliding = os.path.join(project_dir, 'donnees', 'gliding.polar')
path_powered = os.path.join(project_dir, 'donnees', 'powered.polar')

if os.path.exists(path_gliding) and os.path.exists(path_powered):
    df_glide = lire_polar_vspaero(path_gliding)
    df_power = lire_polar_vspaero(path_powered)

    aoa_col = 'AoA' if 'AoA' in df_glide.columns else 'Alpha'
    cl_col  = 'CL' if 'CL' in df_glide.columns else 'CLtot'
    cd_col  = 'CDtot' if 'CDtot' in df_glide.columns else 'CD'
    cm_col  = 'CMy' if 'CMy' in df_glide.columns else ('CMytot' if 'CMytot' in df_glide.columns else 'CMm')

    def analyser_polaire(df):
        sub = df[(df[aoa_col] >= -4.0) & (df[aoa_col] <= 8.0)]
        alpha = sub[aoa_col].values
        cl = sub[cl_col].values
        cm = sub[cm_col].values

        cl_alpha_deg, cl_0 = np.polyfit(alpha, cl, 1)
        cm_alpha_deg, _ = np.polyfit(alpha, cm, 1)

        alpha_0 = -cl_0 / cl_alpha_deg
        kn = -cm_alpha_deg / cl_alpha_deg

        return {
            'CL_alpha_deg': cl_alpha_deg,
            'CL_alpha_rad': np.degrees(cl_alpha_deg),
            'alpha_0': alpha_0,
            'Cm_alpha_deg': cm_alpha_deg,
            'Cm_alpha_rad': np.degrees(cm_alpha_deg),
            'Kn': kn
        }

    res_g = analyser_polaire(df_glide)
    res_p = analyser_polaire(df_power)

    print("--- PARTIE 3c : COMPARAISON GLIDING (3a) VS POWERED (3b) ---")
    print(f"CL_alpha (Gliding) : {res_g['CL_alpha_rad']:.3f} /rad ({res_g['CL_alpha_deg']:.4f} /deg)")
    print(f"CL_alpha (Powered) : {res_p['CL_alpha_rad']:.3f} /rad ({res_p['CL_alpha_deg']:.4f} /deg)")
    print(f"-> Delta CL_alpha  : {res_p['CL_alpha_rad'] - res_g['CL_alpha_rad']:+.3f} /rad\n")

    print(f"alpha_0  (Gliding) : {res_g['alpha_0']:.3f} deg")
    print(f"alpha_0  (Powered) : {res_p['alpha_0']:.3f} deg")
    print(f"-> Delta alpha_0   : {res_p['alpha_0'] - res_g['alpha_0']:+.3f} deg\n")

    print(f"Cm_alpha (Gliding) : {res_g['Cm_alpha_rad']:.3f} /rad ({res_g['Cm_alpha_deg']:.4f} /deg)")
    print(f"Cm_alpha (Powered) : {res_p['Cm_alpha_rad']:.3f} /rad ({res_p['Cm_alpha_deg']:.4f} /deg)")
    print(f"-> Delta Cm_alpha  : {res_p['Cm_alpha_rad'] - res_g['Cm_alpha_rad']:+.3f} /rad")
    print(f"-> Marge statique Kn : {res_g['Kn']*100:.1f}% (Gliding) -> {res_p['Kn']*100:.1f}% (Powered)\n")

    # Tracé Figure 3 : Comparaison Gliding vs Powered
    fig3, axes = plt.subplots(1, 3, figsize=(15, 4.8))

    axes[0].plot(df_glide[aoa_col], df_glide[cl_col], 'o-', label='Gliding (3a)')
    axes[0].plot(df_power[aoa_col], df_power[cl_col], 's--', label='Powered (3b)')
    axes[0].axhline(0, color='gray', lw=0.8, ls=':')
    axes[0].set_xlabel(r'Angle of Attack $\alpha$ [deg]')
    axes[0].set_ylabel(r'$C_L$')
    axes[0].set_title(r'$C_L(\alpha)$')
    axes[0].grid(True)
    axes[0].legend()

    axes[1].plot(df_glide[aoa_col], df_glide[cd_col], 'o-', label='Gliding (3a)')
    axes[1].plot(df_power[aoa_col], df_power[cd_col], 's--', label='Powered (3b)')
    axes[1].set_xlabel(r'Angle of Attack $\alpha$ [deg]')
    axes[1].set_ylabel(r'$C_D$')
    axes[1].set_title(r'$C_D(\alpha)$')
    axes[1].grid(True)
    axes[1].legend()

    axes[2].plot(df_glide[aoa_col], df_glide[cm_col], 'o-', label='Gliding (3a)')
    axes[2].plot(df_power[aoa_col], df_power[cm_col], 's--', label='Powered (3b)')
    axes[2].axhline(0, color='gray', lw=0.8, ls=':')
    axes[2].set_xlabel(r'Angle of Attack $\alpha$ [deg]')
    axes[2].set_ylabel(r'$C_m$ ($C_{My}$)')
    axes[2].set_title(r'$C_m(\alpha)$')
    axes[2].grid(True)
    axes[2].legend()

    plt.tight_layout()
    plt.savefig(os.path.join(base_dir, 'comparison_3c_polars.png'), dpi=300)

if '--show' in sys.argv:
    plt.show()
else:
    plt.close('all')