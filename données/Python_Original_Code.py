# -*- coding: utf-8 -*-
"""
Created on Thu Nov  6 15:15:47 2025

@author: Franz
"""

# ----------------------------------------------------------------------------
#                                 MODELE VF (Python)
#
# Résolution des équations de Navier-Stokes à l'aide d'un modèle en volumes
# finis de type explicite et d'un schéma spatial pondéré
#
# Port Python fidèle au squelette C (fonctions & E/S conservées)
# ----------------------------------------------------------------------------

import math

# Constantes / noms de fichiers (identiques au C)
NMAX = 100                                  # Nombre de i ou j max
NTMAX = 100                                  # Nombre de pas de temps max
nomfichier_espace = "donnees_espace.txt"     # Géométrie
nomfichier_limites = "donnees_limites.txt"   # Conditions aux limites
nomfichier_initiales = "donnees_initiales.txt"  # Valeurs initiales
nomfichier_res = "res.txt"                   # Résultats

# Données physiques et variables globales
rho = 1.20                   # Masse volumique (Kg/m3)
patm = 100000.0              # Pression atmosphérique (Pa)
nu = 1.0e-5                  # Viscosité cinématique (m2/s)
Re = 0.0                  # Nombre de Reynolds
Pe = 0.0                     # Nombre de Peclet (non utilisé ici)
omega = 0.5                  # Facteur de sous-relaxation
dt = 1                    # Pas de temps initial

# Variables globales (pour coller au style C)
i = j = N = NT = NI = NJ = iter = niter = 0
H = 0
Ur = 0
temps = 0

# Allocation des tableaux (taille NMAX+1 pour supporter les accès <= NI / <= NJ)
def zeros_2d(n1, n2):
    return [[0.0 for _ in range(n2)] for __ in range(n1)]

x  = zeros_2d(NMAX+1, NMAX+1)        # Géométrie
y  = zeros_2d(NMAX+1, NMAX+1)

vx = zeros_2d(NMAX+1, NMAX+1)        # Variables
vy = zeros_2d(NMAX+1, NMAX+1)
p  = zeros_2d(NMAX+1, NMAX+1)

vxcl = zeros_2d(4, NMAX+1)           # Conditions limites
vycl = zeros_2d(4, NMAX+1)
pcl  = zeros_2d(4, NMAX+1)

vx_plus1 = zeros_2d(NMAX+1, NMAX+1)  # Variables n+1
vy_plus1 = zeros_2d(NMAX+1, NMAX+1)
p_plus1  = zeros_2d(NMAX+1, NMAX+1)

vx_plus1_cp = zeros_2d(NMAX+1, NMAX+1)  # Variables n+1 corrigées
vy_plus1_cp = zeros_2d(NMAX+1, NMAX+1)
p_plus1_cp  = zeros_2d(NMAX+1, NMAX+1)
cp_p        = zeros_2d(NMAX+1, NMAX+1)

resfile = None  # fichier résultats (ouvert dans main)


# ----------------------------------------------------------------------------
# Fonction lecture des données spatiales
def liregeometrie():
    global NI, NJ, x, y
    with open(nomfichier_espace, "r") as iofile:
        cara = iofile.readline().split()[0]  # lit un mot (comme fscanf %s)
        NI = int(iofile.readline().split()[0])
        cara = iofile.readline().split()[0]
        NJ = int(iofile.readline().split()[0])
        print(f"NI {NI},  NJ  {NJ}")
        cara = iofile.readline().split()[0]
        for ii in range(0, NI+1):
            for jj in range(0, NJ+1):
                rline = iofile.readline().split()
                r1 = float(rline[0]); r2 = float(rline[1])
                x[ii][jj] = r1
                y[ii][jj] = r2
                print(f"x {x[ii][jj]:.6f},  y  {y[ii][jj]:.6f}")
    return


# ----------------------------------------------------------------------------
# Fonction lecture des données initiales (H, Ur)
def lireinitiales():
    global H, Ur
    with open(nomfichier_initiales, "r") as fichier:
        cara = fichier.readline().split()[0]
        H = float(fichier.readline().split()[0])
        cara = fichier.readline().split()[0]
        Ur = float(fichier.readline().split()[0])
    return


# ----------------------------------------------------------------------------
# Mise en place des conditions initiales
def condinit():
    global vx, vy, p

    # Pression adimensionnée : p* = 0 partout
    for ii in range(0, NI):
        for jj in range(0, NJ):
            p[ii][jj] = 0.0

    # Vitesses u* = v* = 0 partout
    for ii in range(0, NI+1):
        for jj in range(0, NJ+1):
            vx[ii][jj] = 0.0
            vy[ii][jj] = 0.0

    for ii in range (0, NI):
        for jj in range (0,NJ):
            p[ii][jj] = p[ii][jj] + patm
    return


# ----------------------------------------------------------------------------
# Fonction lecture des conditions aux limites
def lirelimites():
    global vxcl, vycl, pcl

    with open(nomfichier_limites, "r") as f:
        lines = [line.strip() for line in f if line.strip()]

    # On prépare les sections
    sections = {}
    current_section = None
    for line in lines:
        # Si la ligne commence par une lettre -> c'est un titre de section
        if not line[0].isdigit() and not line[0] in ['-', '.']:
            current_section = line.strip()
            sections[current_section] = []
        else:
            # sinon c'est une ligne numérique
            sections[current_section].append(line)

    # ---- Section 1 : Amont ----
    amont_key = [k for k in sections if "Amont" in k or "amont" in k][0]
    for j, line in enumerate(sections[amont_key]):
        vals = line.split()
        vxcl[0][j] = float(vals[0])
        vycl[0][j] = float(vals[1])

    # ---- Section 2 : Bas ----
    bas_key = [k for k in sections if "Bas" in k or "bas" in k][0]
    for i, line in enumerate(sections[bas_key]):
        vals = line.split()
        vxcl[1][i] = float(vals[0])
        vycl[1][i] = float(vals[1])

    # ---- Section 3 : Aval ----
    aval_key = [k for k in sections if "Aval" in k or "aval" in k][0]
    for j, line in enumerate(sections[aval_key]):
        vals = line.split()
        pcl[2][j] = float(vals[0])

    # ---- Section 4 : Haut ----
    haut_key = [k for k in sections if "Haut" in k or "haut" in k][0]
    for i, line in enumerate(sections[haut_key]):
        vals = line.split()
        vxcl[3][i] = float(vals[0])
        vycl[3][i] = float(vals[1])

    print("✅ Conditions aux limites lues correctement :")
    print(f"  Amont  : {len(sections[amont_key])} lignes")
    print(f"  Bas    : {len(sections[bas_key])} lignes")
    print(f"  Aval   : {len(sections[aval_key])} lignes")
    print(f"  Haut   : {len(sections[haut_key])} lignes")



# ----------------------------------------------------------------------------
# Fonction application des conditions aux limites
def applimites():
    # Amont - Vitesses (j = 1..NJ-2)
    for jj in range(1, NJ-1):
        vx[0][jj] = vxcl[0][jj]
        vy[0][jj] = vycl[0][jj]
    # Bas - Mur (i = 0..NI-1)
    for ii in range(0, NI):
        vx[ii][0] = vxcl[1][ii]
        vy[ii][0] = vycl[1][ii]
    # Aval - Pression (j = 1..NJ-2)
    for jj in range(1, NJ-1):
        p[NI-1][jj] = pcl[2][jj]

        #vx[NI-1][jj] = vx[NI-2][jj]
        #vy[NI-1][jj] = vy[NI-2][jj]
    # Haut - Mur (i = 0..NI-1)
    for ii in range(0, NI):
        vx[ii][NJ-1] = vxcl[3][ii]
        vy[ii][NJ-1] = vycl[3][ii]
    return


# ----------------------------------------------------------------------------
# Définition du nombre de Reynolds et du pas de temps
def donneesphysique():
    global Re, dt

    # Reynolds adimensionné
    Re = rho * Ur * H / nu

    # dt courant (adimensionné)
    dt_max = 1e9
    dx = x[1][0] - x[0][0]
    dy = y[0][1] - y[0][0]

    for i in range(1, NI-1):
        for j in range(1, NJ-1):
            u = abs(vx[i][j])
            v = abs(vy[i][j])

            if u > 1e-12:
                dt_max = min(dt_max, 0.5 * dx / u)

            if v > 1e-12:
                dt_max = min(dt_max, 0.5 * dy / v)

            # diffusion
            diff = 0.5 * (dx*dx * dy*dy) / (dx*dx + dy*dy) * Re
            dt_max = min(dt_max, diff)

    dt = dt_max
    print("Re =", Re, " dt =", dt)
    return


# ----------------------------------------------------------------------------
# Équation du mouvement (à compléter selon ton modèle)
# ----------------------------------------------------------------------------
# 6.1.1 & 6.1.2 : Équations du mouvement selon x et y (schéma du poly)
# ----------------------------------------------------------------------------
# 6.1.1 & 6.1.2 : Équations du mouvement selon x et y (TP Haas)
# ----------------------------------------------------------------------------
# 6.1.1 & 6.1.2 : Équations du mouvement selon x et y (TP Haas, équations 17 et 18)
def mouvement():
    global vx, vy, p, vx_plus1, vy_plus1
    global NI, NJ, Re, dt, x, y

    # On suppose le maillage régulier comme dans le TP
    dx = x[1][0] - x[0][0]
    dy = y[0][1] - y[0][0]
    print(dx)
    # Boucle sur les mailles internes : i = 1..NI-2, j = 1..NJ-2
    # (on laisse la "couronne" gérée par les conditions aux limites)
    for j in range(1, NI-1):
        for i in range(1, NJ-1):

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

    # On ne touche pas aux bords ici : ils sont imposés par applimites()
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
    for j in range(0, NI+1):
        for i in range(0, NJ+1):
            cp_p[i][j] = 0.0
            vx_plus1_cp[i][j] = vx_plus1[i][j]
            vy_plus1_cp[i][j] = vy_plus1[i][j]
            p_plus1_cp[i][j]  = p[i][j]

    # 1. Calcul de δp sur les mailles internes SEULEMENT
    #    -> on s'arrête à NI-2 pour ne PAS toucher l'aval (i = NI-1)
    for j in range(1, NI-1):
        for i in range(1, NJ):
            du_dx = (vx_plus1[i][j]   - vx_plus1[i-1][j]) / dx
            dv_dy = (vy_plus1[i][j]   - vy_plus1[i][j-1]) / dy
            # Under-relax the raw pressure correction to improve stability
            raw_cp = C * (du_dx + dv_dy)
            cp_p[i][j] = omega * raw_cp

    # 2. Correction des vitesses et de la pression sur les mailles internes
    for j in range(1, NI-1):
        for i in range(1, NJ):

            dcp_dx = (cp_p[i][j] - cp_p[i-1][j]) / dx
            dcp_dy = (cp_p[i][j] - cp_p[i][j-1]) / dy

            # Apply the (already under-relaxed) pressure correction to velocities
            vx_plus1_cp[i][j] = vx_plus1[i][j] - dt * dcp_dx
            vy_plus1_cp[i][j] = vy_plus1[i][j] - dt * dcp_dy
            # Update pressure with the under-relaxed correction
            p_plus1_cp[i][j]  = p[i][j] + cp_p[i][j]

    # 3. Réimposer la condition de pression à l'aval (Dirichlet)
    for i in range(1, NJ-1):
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
    for jj in range(1, NI-1):
        for ii in range(1, NJ-1):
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
    for j in range(1, NI):
        for i in range(1, NJ):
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

    for j in range(1, NI-1):
        for i in range(1, NJ-1):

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






# ----------------------------------------------------------------------------
# Programme principal
def main():
    global resfile, temps, niter, dt

    print("Initialisations diverses")
    resfile = open(nomfichier_res, "w", encoding="utf-8")
    temps = 0.0
    print("Nombre d'iterations : ")
    try:
        niter = int(input().strip())
    except Exception:
        niter = 1  # fallback

    resfile.write("Modele VF \n")
    resfile.write(f"Nombre d'iterations : {niter}\n")

    # Lecture des données spatiales
    print("Lecture des donnees spatiales")
    liregeometrie()
    resfile.write("i j x y : \n")
    for ii in range(0, NI+1):
        for jj in range(0, NJ+1):
            resfile.write(f"{ii}  {jj}  {x[ii][jj]:f}  {y[ii][jj]:f}  \n")

    # Lecture des conditions aux limites
    print("Lecture des conditions aux limites")
    lirelimites()
    resfile.write("Conditions aux limites sur Amont: \n")
    for jj in range(0, NJ):
        resfile.write(f"vxcl vycl pcl : {vxcl[0][jj]:f}  {vycl[0][jj]:f}  {pcl[0][jj]:f}  \n")
    resfile.write("Conditions aux limites sur Bas: \n")
    for ii in range(0, NI):
        resfile.write(f"vxcl vycl pcl : {vxcl[1][ii]:f}  {vycl[1][ii]:f}  {pcl[1][ii]:f}  \n")
    resfile.write("Conditions aux limites sur Aval: \n")
    for jj in range(0, NJ):
        resfile.write(f"vxcl vycl pcl : {vxcl[2][jj]:f}  {vycl[2][jj]:f}  {pcl[2][jj]:f}  \n")
    resfile.write("Conditions aux limites sur Haut: \n")
    for ii in range(0, NI):
        resfile.write(f"vxcl vycl pcl : {vxcl[3][ii]:f}  {vycl[3][ii]:f}  {pcl[3][ii]:f}  \n")

    # Lecture de quelques valeurs initiales
    print("Lecture des valeurs initiales")
    lireinitiales()
    print(f"Valeurs initiales, H {H} et Ur {Ur}")
    resfile.write(f"Valeurs initiales, H {H} et Ur {Ur} \n")

    # 1. Conditions initiales
    print("Mise en place des conditions initiales")
    condinit()

    # Début des calculs
    print("Debut des calculs")
    resfile.write(f"rho = {rho:f} \n")
    resfile.write(f"nu = {nu:f} \n")

    for it in range(1, niter+1):
        print(f"\nIteration {it}")
        resfile.write(f"\nIteration {it} \n")

        # Calcul du nombre de Reynolds et du pas de temps
        print("Definition Reynolds et dt")
        # reset dt à 1.0 (comme en C, dt est ajusté à la baisse à chaque itération)
        # si tu veux garder la réduction cumulative, commente la ligne suivante
        dt = min(dt, 1.0)
        donneesphysique()
        print(f"Re dt : {Re} {dt}")
        resfile.write(f"Re dt : {Re} {dt} \n")

        # 2. Application des conditions aux limites
        print("Application des conditions aux limites")
        applimites()
        resfile.write("\nApplication des conditions aux limites sur Amont - Vitesses: \n")
        for jj in range(1, NJ-1):
            resfile.write(f"vx vy : {vx[0][jj]:f} {vy[0][jj]:f} \n")
        resfile.write("Application des conditions aux limites sur Bas - Mur: \n")
        for ii in range(0, NI):
            resfile.write(f"vx vy : {vx[ii][0]:f} {vy[ii][0]:f} \n")
        resfile.write("Application des conditions aux limites sur Haut - Mur: \n")
        for ii in range(0, NI):
            resfile.write(f"vx vy : {vx[ii][NJ-1]:f} {vy[ii][NJ-1]:f} \n")
        resfile.write("Application des conditions aux limites sur Aval - Pression: \n")
        for jj in range(1, NJ-1):
            resfile.write(f"p : {p[NI-1][jj]:f} \n")

        # 3. Équations du mouvement
        print("Resolution de l'equation du mouvement")
        mouvement()
        resfile.write("\nResolution de l'equation de mouvement: \n")
        for ii in range(1, NI):
            for jj in range(1, NJ):
                resfile.write(f"vx_plus1 vy_plus1: {vx_plus1[ii][jj]:f} {vy_plus1[ii][jj]:f} \n")

        # 4 & 5. Correction de pression (continuité)
        print("Correction de pression")
        corrpression()
        resfile.write("\nCorrection de pression: \n")
        for ii in range(1, NI):
            for jj in range(1, NJ):
                resfile.write(
                    f"cp_p vx_plus1_cp vy_plus1_cp p_plus1_cp: "
                    f"{cp_p[ii][jj]:f} {vx_plus1_cp[ii][jj]:f} {vy_plus1_cp[ii][jj]:f} {p_plus1_cp[ii][jj]:f} \n"
                )
        
        print("Test de convergence")
        convergence()
        print("Test de convergence basé sur les vitesses")
        test_convergence_vitesses()

         # Mettre les valeurs finales n+1 dans les variables n pour l'itération suivante
        for ii in range(1, NI):
            for jj in range(1, NJ):
                vx[ii][jj] = vx_plus1_cp[ii][jj]
                vy[ii][jj] = vy_plus1_cp[ii][jj]
                p[ii][jj]  = p_plus1_cp[ii][jj]

        # 6. Test de convergence (optionnel)
        applimites()  # ré-appliquer les conditions aux limites après correction

        
        


    resfile.close()
    # Pas de system("PAUSE") en Python ; fin du programme
    return


if __name__ == "__main__":
    main()
