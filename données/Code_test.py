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
Re = 0.0                     # Nombre de Reynolds
Pe = 0.0                     # Nombre de Peclet (non utilisé ici)
omega = 0.5                  # Facteur de sous-relaxation
dt = 1                  # Pas de temps initial

# Variables globales (pour coller au style C)
i = j = N = NT = NI = NJ = iter = niter = 0
H = 0.0
Ur = 0.0
temps = 0.0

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
    # p[i][j] = 0 pour 0..NI-1 / 0..NJ-1
    for ii in range(0, NI):
        for jj in range(0, NJ):
            p[ii][jj] = 0.0
    # vx, vy = 0 pour 0..NI / 0..NJ
    for ii in range(0, NI+1):
        for jj in range(0, NJ+1):
            vx[ii][jj] = 0.0
            vy[ii][jj] = 0.0
    # Mise des pressions des conditions initiales en valeurs absolues
    for ii in range(0, NI):
        for jj in range(0, NJ):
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
    # Haut - Mur (i = 0..NI-1)
    for ii in range(0, NI):
        vx[ii][NJ-1] = vxcl[3][ii]
        vy[ii][NJ-1] = vycl[3][ii]
    return


# ----------------------------------------------------------------------------
# Définition du nombre de Reynolds et du pas de temps
def donneesphysique():
    global Re, dt
    tx = dt
    ty = dt
    # Nombre de Reynolds : Re = rho * Ur * H / nu
    Re = (rho * Ur * H) / nu if nu != 0.0 else 0.0

    # Définition de dt (stabilité adv/diff)
    for ii in range(0, NI):
        for jj in range(0, NJ):
            dx = (x[ii+1][jj] - x[ii][jj])
            dy = (y[ii][jj+1] - y[ii][jj])

            if vx[ii][jj] != 0.0:
                tx = abs(dx / vx[ii][jj])
                if tx * 0.9 < dt:
                    dt = 0.9 * tx
            if vy[ii][jj] != 0.0:
                ty = abs(dy / vy[ii][jj])
                if ty * 0.9 < dt:
                    dt = 0.9 * ty

            # condition de temps liée à la diffusion
            denom = (dx*dx + dy*dy)
            if denom != 0.0:
                tdiffusion = Re * 0.5 * ((dx*dx)*(dy*dy)) / denom
                if tdiffusion < dt:
                    dt = tdiffusion

    print(f"Re {Re:.6f}")
    print(f"dt {dt:.6f}")
    return


# ----------------------------------------------------------------------------
# Équation du mouvement (à compléter selon ton modèle)
def mouvement():
    # Ajouter ici votre code pour la résolution des équations du mouvement selon x et y
    # Mettre à jour vx_plus1, vy_plus1
    global vx_plus1, vy_plus1, vx, vy, p, NI, NJ, dt, Re
    def sign(x):
        if x > 0:
            return 1
        elif x < 0:
            return -1
        else:
            return 0
    vx_plus1 = [[0.0 for j in range(NJ)] for i in range(NI)]
    vy_plus1 = [[0.0 for j in range(NJ)] for i in range(NI)]
    for ii in range(1, NI-1):
        for jj in range(1, NJ-1):
            dx = (x[ii+1][jj] - x[ii][jj])
            dy = (y[ii][jj+1] - y[ii][jj])
            #calcul de vx_plus1
            U_1x = (vx[ii+1][jj] + vx[ii][jj])/ 2.0
            U_2x = (vx[ii][jj] + vx[ii-1][jj])/ 2.0
            V_1x = (vy[ii+1][jj] + vy[ii][jj])/ 2.0
            V_2x = (vy[ii+1][jj-1] + vy[ii][jj-1])/ 2.0
            Pe_1x = Re * dx * U_1x
            Pe_2x = Re * dx * U_2x
            Pe_3x = Re * dy * V_1x
            Pe_4x = Re * dy * V_2x
            alpha_1x = sign(U_1x) * Pe_1x**2/(10+2*Pe_1x**2)
            alpha_2x = sign(U_2x) * Pe_2x**2/(10+2*Pe_2x**2)
            alpha_3x = sign(V_1x) * Pe_3x**2/(10+2*Pe_3x**2)
            alpha_4x = sign(V_2x) * Pe_4x**2/(10+2*Pe_4x**2)
            a_ex = dt/dx * ((alpha_1x-(1/2))*U_1x+1/(Re*dx))
            a_wx = dt/dx * ((alpha_2x+(1/2))*U_2x+1/(Re*dx))
            a_nx = dt/dy * ((alpha_3x-(1/2))*V_1x+1/(Re*dy))
            a_sx = dt/dy * ((alpha_4x+(1/2))*V_2x+1/(Re*dy))
            a_px = -(a_ex +a_wx +a_nx +a_sx)
            #calcul de vy_plus1
            U_1y = (vx[ii][jj+1] + vx[ii][jj]) / 2.0
            U_2y = (vx[ii-1][jj+1] + vx[ii-1][jj]) / 2.0
            V_1y = (vy[ii][jj] + vy[ii][jj+1]) / 2.0
            V_2y = (vy[ii][jj] + vy[ii][jj-1]) / 2.0
            Pe_1y = Re * dx * U_1y
            Pe_2y = Re * dx * U_2y
            Pe_3y = Re * dy * V_1y
            Pe_4y = Re * dy * V_2y
            alpha_1y = sign(U_1y) * Pe_1y**2/(10+2*Pe_1y**2)
            alpha_2y = sign(U_2y) * Pe_2y**2/(10+2*Pe_2y**2)
            alpha_3y = sign(V_1y) * Pe_3y**2/(10+2*Pe_3y**2)  
            alpha_4y = sign(V_2y) * Pe_4y**2/(10+2*Pe_4y**2)
            a_ey = dt/dx * ((alpha_1y-(1/2))*U_1y+1/(Re*dx))
            a_wy = dt/dx * ((alpha_2y+(1/2))*U_2y+1/(Re*dx))
            a_ny = dt/dy * ((alpha_3y-(1/2))*V_1y+1/(Re*dy))
            a_sy = dt/dy * ((alpha_4y+(1/2))*V_2y+1/(Re*dy))
            a_py = -(a_ey +a_wy +a_ny +a_sy)

            vx_plus1[ii][jj] = (1+a_px)*vx[ii][jj]+a_ex*vx[ii+1][jj]+a_wx*vx[ii-1][jj]+a_nx*vx[ii][jj+1]+a_sx*vx[ii][jj-1]+ (p[ii][jj]-p[ii+1][jj])*dt/(dx)
            vy_plus1[ii][jj] = (1+a_py)*vy[ii][jj]+a_ey*vy[ii+1][jj]+a_wy*vy[ii-1][jj]+a_ny*vy[ii][jj+1]+a_sy*vy[ii][jj-1]+ (p[ii][jj]-p[ii][jj+1])*dt/(dy)
   
    
    return vx_plus1, vy_plus1


# ----------------------------------------------------------------------------
# Correction de pression - Équation de continuité (à compléter)
def corrpression(vx_plus1, vy_plus1):
    # Ajouter ici votre code pour la résolution de l'équation de continuité
    # Mettre à jour cp_p, vx_plus1_cp, vy_plus1_cp, p_plus1_cp
    global cp_p, vx_plus1_cp, vy_plus1_cp, p_plus1_cp,p_plus1_cp, p, NI, NJ, dt
    cp_p = [[0.0 for j in range(NJ)] for i in range(NI)]
    vx_plus1_cp = [[0.0 for j in range(NJ)] for i in range(NI)]
    vy_plus1_cp = [[0.0 for j in range(NJ)] for i in range(NI)]
    p_plus1_cp = [[0.0 for j in range(NJ)] for i in range(NI)]
    for ii in range(0, NI):
        for jj in range(0, NJ):
            
            dx = x[ii+1][jj] - x[ii][jj]
            dy = y[ii][jj+1] - y[ii][jj]
            cp_p[ii][jj] = -(dx**2*dy**2)/(2*dt*(dx**2+dy**2)) * ((vx_plus1[ii][jj]-vx_plus1[ii-1][jj])/dx + (vy_plus1[ii][jj]-vy_plus1[ii][jj-1])/dy)
            vx_plus1_cp[ii][jj] = vx_plus1[ii][jj] - (cp_p[ii][jj]-cp_p[ii-1][jj]) * dt/dx
            vy_plus1_cp[ii][jj] = vy_plus1[ii][jj] - (cp_p[ii][jj]-cp_p[ii][jj-1]) * dt/dy
            p_plus1_cp[ii][jj] = p[ii][jj] + cp_p[ii][jj]


    return cp_p, vx_plus1_cp, vy_plus1_cp, p_plus1_cp

# ----------------------------------------------------------------------------
# Test de convergence (optionnel)
def convergence():
    # Ajouter ici votre code si vous désirez réaliser un test de convergence

    pass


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
        vx_plus1, vy_plus1 = mouvement()
        resfile.write("\nResolution de l'equation de mouvement: \n")
        for ii in range(1, NI):
            for jj in range(1, NJ):
                resfile.write(f"vx_plus1 vy_plus1: {vx_plus1[ii][jj]:f} {vy_plus1[ii][jj]:f} \n")

        # 4 & 5. Correction de pression (continuité)
        print("Correction de pression")
        corrpression(vx_plus1, vy_plus1)
        resfile.write("\nCorrection de pression: \n")
        for ii in range(1, NI):
            for jj in range(1, NJ):
                resfile.write(
                    f"cp_p vx_plus1_cp vy_plus1_cp p_plus1_cp: "
                    f"{cp_p[ii][jj]:f} {vx_plus1_cp[ii][jj]:f} {vy_plus1_cp[ii][jj]:f} {p_plus1_cp[ii][jj]:f} \n"
                )


        # 6. Test de convergence (optionnel)
        print("Test de convergence")
        convergence()

        # Mettre les valeurs finales n+1 dans les variables n pour l'itération suivante
        for ii in range(1, NI):
            for jj in range(1, NJ):
                vx[ii][jj] = vx_plus1_cp[ii][jj]
                vy[ii][jj] = vy_plus1_cp[ii][jj]
                p[ii][jj]  = p_plus1_cp[ii][jj]

    resfile.close()
    # Pas de system("PAUSE") en Python ; fin du programme
    return


if __name__ == "__main__":
    main()
