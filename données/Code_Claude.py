# ============================================================================
#                                 MODELE VF
#
# Resolution des equations de Navier-Stokes a l'aide d'un modele en volumes
# finis de type explicite et d'un schema spatial pondere
#
# Patrick Haas, prof. HES
# http://www.cmefe.ch
# HES-SO                                                              V0.2
# ============================================================================

import numpy as np
import math
import os

NMAX = 100                                              # Nombre de i ou j max
NTMAX = 100                                             # Nombre de pas de temps max
nomfichier_espace = "donnees_espace.txt"               # Geometrie
nomfichier_limites = "donnees_limites.txt"             # Conditions aux limites
nomfichier_initiales = "donnees_initiales.txt"         # Valeurs initiales
nomfichier_res = "res.txt"                              # Resultats

# NI et NJ sont les nombres de mailles
#
# ============================================================================
# Donnees physiques et variables globales

rho = 1.20                                              # Masse volumique de l'air en Kg/m3
patm = 100000.0                                         # Pression atmopsherique en Pa
nu = 1.0e-5                                             # Viscosite cinematique en m2/s
omega = 0.5                                             # Facteur de sous-relaxation
dt = 1.0                                                # Pas de temps initial

resfile = None
Re = 0.0
Pe = 0.0
H = 0.0
Ur = 0.0
NI = 0
NJ = 0
iter = 0
niter = 0
temps = 0.0

x = np.zeros((NMAX, NMAX))
y = np.zeros((NMAX, NMAX))                              # Geometrie
vx = np.zeros((NMAX, NMAX))
vy = np.zeros((NMAX, NMAX))
p = np.zeros((NMAX, NMAX))                              # Variables
vxcl = np.zeros((4, NMAX))
vycl = np.zeros((4, NMAX))
pcl = np.zeros((4, NMAX))                               # Conditions limites
vx_plus1 = np.zeros((NMAX, NMAX))
vy_plus1 = np.zeros((NMAX, NMAX))
p_plus1 = np.zeros((NMAX, NMAX))                        # variables n+1
vx_plus1_cp = np.zeros((NMAX, NMAX))
vy_plus1_cp = np.zeros((NMAX, NMAX))
p_plus1_cp = np.zeros((NMAX, NMAX))
cp_p = np.zeros((NMAX, NMAX))                           # variables n+1 avec correction de pression(continuite)
# temps                                                   # Temps


# ============================================================================
# Fonction lecture des donnees spatiales

def liregeometrie():
    global NI, NJ, x, y
    
    iofile = open(nomfichier_espace, "r")
    lines = iofile.readlines()
    idx = 0
    
    cara = lines[idx].strip()
    idx += 1
    NI = int(lines[idx].strip())
    idx += 1
    cara = lines[idx].strip()
    idx += 1
    NJ = int(lines[idx].strip())
    idx += 1
    print(f"NI {NI},  NJ  {NJ} ")
    cara = lines[idx].strip()
    idx += 1
    
    for i in range(NI + 1):
        for j in range(NJ + 1):
            values = lines[idx].strip().split()
            r1 = float(values[0])
            r2 = float(values[1])
            x[i][j] = r1
            y[i][j] = r2
            print(f"x {x[i][j]},  y  {y[i][j]} \n")
            idx += 1
    
    iofile.close()
    return

# ============================================================================
# Fonction lecture des donnees initiales (H, Ur)

def lireinitiales():
    global H, Ur
    
    fichier = open(nomfichier_initiales, "r")
    lines = fichier.readlines()
    
    cara = lines[0].strip()
    HH = float(lines[1].strip())
    cara = lines[2].strip()
    UUr = float(lines[3].strip())
    H = HH
    Ur = UUr
    
    fichier.close()
    return

# ============================================================================
# Mise en place des conditions initiales

def condinit():
    global p, vx, vy
    
    for i in range(NI):
        for j in range(NJ):
            p[i][j] = 0.0
    
    for i in range(NI + 1):
        for j in range(NJ + 1):
            vx[i][j] = 0.0
            vy[i][j] = 0.0
    
    # Mise des pressions des conditions initiales en valeurs absolues
    for i in range(NI):
        for j in range(NJ):
            p[i][j] = p[i][j] + patm
    
    return

# ============================================================================
# Fonction lecture des conditions aux limites

def lirelimites():
    global vxcl, vycl, pcl
    
    iofile = open(nomfichier_limites, "r")
    lines = iofile.readlines()
    idx = 0
    
    # Lecture des conditions aux limites sur Amont _ Vitesses
    if idx < len(lines):
        cara = lines[idx].strip()
        idx += 1
    print(f"{cara} \n")
    
    r1 = np.zeros(NMAX)
    r2 = np.zeros(NMAX)
    
    for j in range(NJ + 1):
        if idx >= len(lines):
            print(f"End of file reached at line {idx} (expected {NJ + 1} upstream values)")
            break
        try:
            line = lines[idx].strip()
            values = line.split()
            
            # Skip empty lines or headers
            if len(values) < 2:
                print(f"Skipping line {idx}: {line} (not enough values)")
                idx += 1
                j -= 1
                continue
            
            rr1 = float(values[0])
            rr2 = float(values[1])
            r1[j] = rr1
            r2[j] = rr2
            idx += 1
        except (ValueError, IndexError) as e:
            if idx < len(lines):
                print(f"Skipping line {idx}: {lines[idx].strip()} - Error: {e}")
            else:
                print(f"Error at line {idx} (beyond file end): {e}")
            idx += 1
            j -= 1
            continue
    
    # Pour vxcl
    print("vxcl \n")
    for j in range(NJ):
        vxcl[0][j] = r1[j]
        print(f"{j} {vxcl[0][j]} \n")
    
    # Pour vycl
    print("vycl \n")
    for j in range(NJ):
        vycl[0][j] = r2[j]
        print(f"{j} {vycl[0][j]} \n")
    
    # Lecture des conditions aux limites sur Bas - Mur
    if idx < len(lines):
        cara = lines[idx].strip()
        idx += 1
    
    for i in range(NI + 1):
        if idx >= len(lines):
            print(f"End of file reached at line {idx} (expected {NI + 1} bottom wall values)")
            break
        try:
            line = lines[idx].strip()
            values = line.split()
            
            if len(values) < 2:
                print(f"Skipping line {idx}: {line} (not enough values)")
                idx += 1
                i -= 1
                continue
            
            rr1 = float(values[0])
            rr2 = float(values[1])
            vxcl[1][i] = rr1
            vycl[1][i] = rr2
            idx += 1
        except (ValueError, IndexError) as e:
            if idx < len(lines):
                print(f"Skipping line {idx}: {lines[idx].strip()} - Error: {e}")
            else:
                print(f"Error at line {idx} (beyond file end): {e}")
            idx += 1
            i -= 1
            continue
    
    # Lecture des conditions aux limites sur Aval - Pression
    if idx < len(lines):
        cara = lines[idx].strip()
        idx += 1
    
    for j in range(1, NJ):
        if idx >= len(lines):
            print(f"End of file reached at line {idx} (expected {NJ - 1} downstream pressure values)")
            break
        try:
            line = lines[idx].strip()
            if len(line) == 0:
                print(f"Skipping empty line {idx}")
                idx += 1
                j -= 1
                continue
            pcl[2][j] = float(line)
            idx += 1
        except ValueError as e:
            if idx < len(lines):
                print(f"Skipping line {idx}: {lines[idx].strip()} - Error: {e}")
            else:
                print(f"Error at line {idx} (beyond file end): {e}")
            idx += 1
            j -= 1
            continue
    
    # Lecture des conditions aux limites sur Haut - Mur
    if idx < len(lines):
        cara = lines[idx].strip()
        idx += 1
    
    for i in range(NI + 1):
        if idx >= len(lines):
            print(f"End of file reached at line {idx} (expected {NI + 1} top wall values)")
            break
        try:
            line = lines[idx].strip()
            values = line.split()
            
            if len(values) < 2:
                print(f"Skipping line {idx}: {line} (not enough values)")
                idx += 1
                i -= 1
                continue
            
            rr1 = float(values[0])
            rr2 = float(values[1])
            vxcl[3][i] = rr1
            vycl[3][i] = rr2
            idx += 1
        except (ValueError, IndexError) as e:
            if idx < len(lines):
                print(f"Skipping line {idx}: {lines[idx].strip()} - Error: {e}")
            else:
                print(f"Error at line {idx} (beyond file end): {e}")
            idx += 1
            i -= 1
            continue
    
    iofile.close()
    return
# ============================================================================
# Fonction application des conditions aux limites

def applimites():
    global vx, vy, p
    
    # Application des conditions aux limites sur Amont _ Vitesses
    for j in range(1, NJ - 1):
        vx[0][j] = vxcl[0][j]
        vy[0][j] = vycl[0][j]
    
    # Application des conditions aux limites sur Bas - Mur
    for i in range(NI):
        vx[i][0] = vxcl[1][i]
        vy[i][0] = vycl[1][i]
    
    # Application des conditions aux limites sur Aval - Pression
    for j in range(1, NJ - 1):
        p[NI - 1][j] = pcl[2][j]
    
    # Application des conditions aux limites sur Haut - Mur
    for i in range(NI):
        vx[i][NJ - 1] = vxcl[3][i]
        vy[i][NJ - 1] = vycl[3][i]
    
    return

# ============================================================================
# Definition du nombre de Reynolds et du temps

def donneesphysique():
    global Re, dt, vx, vy, x, y
    
    tx = dt
    ty = dt
    
    # calcul du nombre de Reynolds a l'aide de l'equation (5)
    Re = ((rho * Ur * H) / nu)
    
    # definition de dt
    for i in range(NI):
        for j in range(NJ):
            dx = (x[i + 1][j] - x[i][j])
            dy = (y[i][j + 1] - y[i][j])
            
            if vx[i][j] != 0.0:
                tx = abs(dx / vx[i][j])                 # temps sur x
            if vy[i][j] != 0.0:
                ty = abs(dy / vy[i][j])                 # temps sur y
            tdiffusion = Re * 0.5 * (pow(dx, 2) * pow(dy, 2)) / (pow(dx, 2) + pow(dy, 2))  # condition de temps liee a la diffusion
            
            if tx < dt:
                dt = 0.9 * tx
            if ty < dt:
                dt = 0.9 * ty
            if tdiffusion < dt:
                dt = tdiffusion
    
    print(f"Re {Re} \n")
    print(f"dt {dt} \n")
    
    return

# ============================================================================
# Equation du mouvement

def mouvement():
    global vx, vy, p, vx_plus1, vy_plus1
    global NI, NJ, Re, dt, x, y

    # On suppose le maillage régulier comme dans le TP
    dx = x[1][0] - x[0][0]
    dy = y[0][1] - y[0][0]

    # Boucle sur les mailles internes : i = 1..NI-2, j = 1..NJ-2
    # (on laisse la "couronne" gérée par les conditions aux limites)
    for i in range(1, NI-1):
        for j in range(1, NJ-1):

            # Vitesses moyennes aux faces (définition du poly)
            Ux1 = 0.5 * (vx[i][j] + vx[i+1][j])   # face Est
            Ux2 = 0.5 * (vx[i][j] + vx[i-1][j])   # face Ouest
            Vx1 = 0.5 * (vy[i][j] + vy[i+1][j])   # face Nord
            Vx2 = 0.5 * (vy[i][j-1] + vy[i+1][j-1])   # face Sud

            # Nombres de Peclet locaux (Pe_k = Re * Δℓ * U_k ou V_k)
            Pe1x = Re * dx * Ux1
            Pe2x = Re * dx * Ux2
            Pe3x = Re * dy * Vx1
            Pe4x = Re * dy * Vx2

            # Signe (comme dans le poly)
            def sgn(a):
                if a > 0.0:
                    return 1.0
                elif a < 0.0:
                    return -1.0
                else:
                    return 0.0

            # Coefficients α_k = sgn(U/V) * Pe_k^2 / (10 + 2 Pe_k^2)
            def alpha(Pe, vel):
                if Pe == 0.0:
                    return 0.0
                return sgn(vel) * (Pe*Pe) / (10.0 + 2.0*Pe*Pe)

            a1x = alpha(Pe1x, Ux1)
            a2x = alpha(Pe2x, Ux2)
            a3x = alpha(Pe3x, Vx1)
            a4x = alpha(Pe4x, Vx2)

            # Coefficients a_e, a_w, a_n, a_s, a_p (communs à u et v)
            if Re == 0.0:
                invReDx = 0.0
                invReDy = 0.0
            else:
                invReDx = 1.0 / (Re * dx)
                invReDy = 1.0 / (Re * dy)

            a_ex = dt/dx * ((a1x - 0.5) * Ux1 + invReDx)
            a_wx = dt/dx * ((a2x + 0.5) * Ux2 + invReDx)
            a_nx = dt/dy * ((a3x - 0.5) * Vx1 + invReDy)
            a_sx = dt/dy * ((a4x + 0.5) * Vx2 + invReDy)
            a_px = -(a_ex + a_wx + a_nx + a_sx)

            Uy1 = 0.5 * (vy[i][j] + vy[i][j+1])   # face Nord
            Uy2 = 0.5 * (vy[i-1][j+1] + vy[i-1][j])   # face Sud
            Vy1 = 0.5 * (vx[i][j] + vx[i][j+1])   # face Est
            Vy2 = 0.5 * (vx[i-1][j] + vx[i][j-1])
            
            Pe1y = Re * dx * Uy1
            Pe2y = Re * dx * Uy2
            Pe3y = Re * dy * Vy1
            Pe4y = Re * dy * Vy2

            a1y = alpha(Pe1y, Uy1)
            a2y = alpha(Pe2y, Uy2)   
            a3y = alpha(Pe3y, Vy1)
            a4y = alpha(Pe4y, Vy2)

            a_ey = dt/dx * ((a1y - 0.5) * Uy1 + invReDx)
            a_wy = dt/dx * ((a2y + 0.5) * Uy2 + invReDx)
            a_ny = dt/dy * ((a3y - 0.5) * Vy1 + invReDy)
            a_sy = dt/dy * ((a4y + 0.5) * Vy2 + invReDy)
            a_py = -(a_ey + a_wy + a_ny + a_sy)
            

            # ===== (17) - équation du mouvement en x =====
            vx_plus1[i][j] = (
                (1.0 + a_px) * vx[i][j]
                + a_ex * vx[i+1][j]
                + a_wx * vx[i-1][j]
                + a_nx * vx[i][j+1]
                + a_sx * vx[i][j-1]
                + (p[i][j] - p[i+1][j]) * dt / dx
            )

            # ===== (18) - équation du mouvement en y =====
            vy_plus1[i][j] = (
                (1.0 + a_py) * vy[i][j]
                + a_ey * vy[i+1][j]
                + a_wy * vy[i-1][j]
                + a_ny * vy[i][j+1]
                + a_sy * vy[i][j-1]
                + (p[i][j] - p[i][j+1]) * dt / dy
            )
        for i in range(1, NI-1):
            for j in range(1, NJ-1):
            # Under-relax: blend old and new velocities
                vx_plus1[i][j] = omega * vx_plus1[i][j] + (1.0 - omega) * vx[i][j]
                vy_plus1[i][j] = omega * vy_plus1[i][j] + (1.0 - omega) * vy[i][j]
    
    return
# ----------------------------------------------------------------------------
# Correction de pression - Équation de continuité (à compléter)
# ----------------------------------------------------------------------------
# 6.2 & (23-24) : Correction de pression
# ----------------------------------------------------------------------------
# 6.2 : Correction de pression (équations 23 et 24 du poly)
# ----------------------------------------------------------------------------
# 6.2 : Correction de pression (équations 23 et 24 du poly)
def corrpression():
    global vx_plus1, vy_plus1
    global vx_plus1_cp, vy_plus1_cp, cp_p, p_plus1_cp
    global p, NI, NJ, dt, x, y, pcl

    dx = x[1][0] - x[0][0]
    dy = y[0][1] - y[0][0]

    dx2 = dx * dx
    dy2 = dy * dy

    # Facteur (23) – tu gardes ta formule
    C = - dx2 * dy2 / (2.0 * dt * (dx2 + dy2))

    # 0. Initialisation (sécurité)
    for i in range(0, NI+1):
        for j in range(0, NJ+1):
            cp_p[i][j] = 0.0
            vx_plus1_cp[i][j] = vx_plus1[i][j]
            vy_plus1_cp[i][j] = vy_plus1[i][j]
            p_plus1_cp[i][j]  = p[i][j]

    # 1. Calcul de δp sur les mailles internes SEULEMENT
    #    -> on s'arrête à NI-2 pour ne PAS toucher l'aval (i = NI-1)
    for i in range(1, NI-1):
        for j in range(1, NJ):
            du_dx = (vx_plus1[i][j]   - vx_plus1[i-1][j]) / dx
            dv_dy = (vy_plus1[i][j]   - vy_plus1[i][j-1]) / dy
            # Under-relax the raw pressure correction to improve stability
            raw_cp = C * (du_dx + dv_dy)
            cp_p[i][j] = omega * raw_cp

    # 2. Correction des vitesses et de la pression sur les mailles internes
    for i in range(1, NI-1):
        for j in range(1, NJ):

            dcp_dx = (cp_p[i][j] - cp_p[i-1][j]) / dx
            dcp_dy = (cp_p[i][j] - cp_p[i][j-1]) / dy

            # Apply the (already under-relaxed) pressure correction to velocities
            vx_plus1_cp[i][j] = vx_plus1[i][j] - dt * dcp_dx
            vy_plus1_cp[i][j] = vy_plus1[i][j] - dt * dcp_dy
            # Update pressure with the under-relaxed correction
            p_plus1_cp[i][j]  = p[i][j] + cp_p[i][j]

    # 3. Réimposer la condition de pression à l'aval (Dirichlet)
    for j in range(1, NJ-1):
        p_plus1_cp[NI-1][j] = pcl[2][j]
        # Optionnel : pas de correction de vitesse en aval
        vx_plus1_cp[NI-1][j] = vx_plus1[NI-1][j]
        vy_plus1_cp[NI-1][j] = vy_plus1[NI-1][j]







# ----------------------------------------------------------------------------
# Test de convergence (optionnel)
# ----------------------------------------------------------------------------
# Test de convergence (mesure simple sur la correction de pression)
def convergence():
    global cp_p, NI, NJ

    max_corr = 0.0
    for ii in range(1, NI-1):
        for jj in range(1, NJ-1):
            val = abs(cp_p[ii][jj])
            if val > max_corr:
                max_corr = val

    print(f"  Convergence - max(|cp_p|) = {max_corr:.6e}")
    return

# ----------------------------------------------------------------------------
# Test de convergence basé sur l'évolution des vitesses
def test_convergence_vitesses():
    global vx, vy, vx_plus1_cp, vy_plus1_cp, cp_p, p_plus1_cp, NI, NJ, x, y

    maxdiff_u = 0.0
    maxdiff_v = 0.0

    imax_u = jmax_u = 0
    imax_v = jmax_v = 0

    # Différences de vitesses entre état n (vx, vy) et corrigé (vx_plus1_cp, vy_plus1_cp)
    for i in range(1, NI):
        for j in range(1, NJ):
            dvx = abs(vx_plus1_cp[i][j] - vx[i][j])
            dvy = abs(vy_plus1_cp[i][j] - vy[i][j])

            if dvx > maxdiff_u:
                maxdiff_u = dvx
                imax_u = i
                jmax_u = j

            if dvy > maxdiff_v:
                maxdiff_v = dvy
                imax_v = i
                jmax_v = j

    # === Debug: monitor pressure correction and new pressure ===
    cp_abs_max = 0.0
    cp_i = cp_j = 0

    p_abs_max = 0.0
    p_i = p_j = 0

    for i in range(1, NI-1):
        for j in range(1, NJ-1):

            # max correction
            val = abs(cp_p[i][j])
            if val > cp_abs_max:
                cp_abs_max = val
                cp_i, cp_j = i, j

            # max new pressure (UTILISER p_plus1_cp, pas p_plus1)
            val2 = abs(p_plus1_cp[i][j])
            if val2 > p_abs_max:
                p_abs_max = val2
                p_i, p_j = i, j

    print(
        f"  Pressure correction max(cp_p) = {cp_abs_max:.3e} at (i={cp_i}, j={cp_j})"
    )
    print(
        f"  New pressure max(p_plus1_cp) = {p_abs_max:.3e} at (i={p_i}, j={p_j})"
    )

    print(
        f"  Δu_max = {maxdiff_u:.6e} au point (i={imax_u}, j={jmax_u}) "
        f"coordonnées physiques x={x[imax_u][jmax_u]:.4f}, y={y[imax_u][jmax_u]:.4f}"
    )

    print(
        f"  Δv_max = {maxdiff_v:.6e} au point (i={imax_v}, j={jmax_v}) "
        f"coordonnées physiques x={x[imax_v][jmax_v]:.4f}, y={y[imax_v][jmax_v]:.4f}"
    )

    print(f"  Convergence vitesses (∞-norme) = {max(maxdiff_u, maxdiff_v):.6e}")

# ============================================================================
# Programme principal

def main():
    global resfile, temps, NI, NJ, vx, vy, p, vx_plus1_cp, vy_plus1_cp, p_plus1_cp, niter, iter
    
    # Initialisations diverses
    print("Initialisations diverses")
    resfile = open(nomfichier_res, "w")
    temps = 0.0
    niter = int(input("Nombre d'iterations : "))     # Nombre d'iterations
    resfile.write("Modele VF ")
    resfile.write(f"Nombre d'iterations : {niter}")
    
    # Lecture des donnees spatiales
    print("Lecture des donnees spatiales")
    liregeometrie()
    resfile.write("i j x y : ")
    for i in range(NI + 1):
        for j in range(NJ + 1):
            resfile.write(f"{i}  {j}  {x[i][j]}  {y[i][j]}  ")
    
    # Lecture des conditions aux limites
    print("Lecture des conditions aux limites")
    lirelimites()
    resfile.write("Conditions aux limites sur Amont: ")
    for j in range(NJ):
        resfile.write(f"vxcl vycl pcl : {vxcl[0][j]}  {vycl[0][j]}  {pcl[0][j]}  ")
    resfile.write("Conditions aux limites sur Bas: ")
    for i in range(NI):
        resfile.write(f"vxcl vycl pcl : {vxcl[1][i]}  {vycl[1][i]}  {pcl[1][i]}  ")
    resfile.write("Conditions aux limites sur Aval: ")
    for j in range(NJ):
        resfile.write(f"vxcl vycl pcl : {vxcl[2][j]}  {vycl[2][j]}  {pcl[2][j]}  ")
    resfile.write("Conditions aux limites sur Haut: ")
    for i in range(NI):
        resfile.write(f"vxcl vycl pcl : {vxcl[3][i]}  {vycl[3][i]}  {pcl[3][i]} ")
    
    # Lecture de quelques valeurs initiales
    print("Lecture des valeurs initiales")
    lireinitiales()
    print(f"Valeurs initiales, H {H} et Ur {Ur}")
    resfile.write(f"Valeurs initiales, H {H} et Ur {Ur} ")
    
    # 1. Mise en place des conditions initiales
    print("Mise en place des conditions initiales")
    condinit()
    
    # Debut des calculs
    print("Debut des calculs")
    resfile.write(f"rho = {rho} ")
    resfile.write(f"nu = {nu} ")
    
    for iter in range(1, niter + 1):                    # Boucle principale sur les iterations
        print(f"Iteration {iter} ")
        resfile.write(f"Iteration {iter} ")
        
        # Calcul du nombre de Reynolds et du pas de temps
        print("Definition Reynolds et dt")
        donneesphysique()
        print(f"Re dt : {Re} {dt} ")
        resfile.write(f"Re dt : {Re} {dt} ")
        
        # 2. Application des conditions aux limites
        print("Application des conditions aux limites")
        applimites()
        resfile.write("\nApplication des conditions aux limites sur Amont - Vitesses: ")
        for j in range(1, NJ - 1):
            resfile.write(f"vx vy : {vx[0][j]} {vy[0][j]} ")
        resfile.write("Application des conditions aux limites sur Bas - Mur: ")
        for i in range(NI):
            resfile.write(f"vx vy : {vx[i][0]} {vy[i][0]} ")
        resfile.write("Application des conditions aux limites sur Haut - Mur: ")
        for i in range(NI):
            resfile.write(f"vx vy : {vx[i][NJ - 1]} {vy[i][NJ - 1]} ")
        resfile.write("Application des conditions aux limites sur Aval - Pression: ")
        for j in range(1, NJ - 1):
            resfile.write(f"p : {p[NI - 1][j]} ")
        
        # 3. Resolution de l'equation du mouvement (17) et (18)
        print("Resolution de l'equation du mouvement")
        mouvement()
        resfile.write("Resolution de l'equation de mouvement: ")
        for i in range(1, NI):
            for j in range(1, NJ):
                resfile.write(f"vx_plus1 vy_plus1: {vx_plus1[i][j]} {vy_plus1[i][j]} ")
        
        # 4. et 5. Correction de pression (equation de continuite)
        print("Correction de pression")
        corrpression()
        resfile.write("Correction de pression: ")
        for i in range(1, NI):
            for j in range(1, NJ):
                resfile.write(f"cp_p vx_plus1_cp vy_plus1_cp p_plus1_cp: {cp_p[i][j]} {vx_plus1_cp[i][j]} {vy_plus1_cp[i][j]} {p_plus1_cp[i][j]} ")
        
        # 6. Test de convergence
        print("Test de convergence")
        convergence()
        
        # Completez ici le test de convergence si souhaite
        
        # Mettre les valeurs finales n+1 dans les variables n pour l'iteration suivante
        for i in range(1, NI):
            for j in range(1, NJ):
                vx[i][j] = vx_plus1_cp[i][j]
                vy[i][j] = vy_plus1_cp[i][j]
                p[i][j] = p_plus1_cp[i][j]
    
    # Fin de la boucle principale sur les iterations
    
    resfile.close()
    os.system("PAUSE")

if __name__ == "__main__":
    main()