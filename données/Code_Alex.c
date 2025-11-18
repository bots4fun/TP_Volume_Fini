// ----------------------------------------------------------------------------
//                                 MODELE VF
//
// Resolution des equations de Navier-Stokes a l'aide d'un modele en volumes
// finis de type explicite et d'un schema spatial pondere
//
// Patrick Haas, prof. HES
// http://www.cmefe.ch
// HES-SO                                                             
// ----------------------------------------------------------------------------

#include <windows.h>                                                            
#include <stdio.h>                                                              
#include <stdlib.h>                                                             
#include <math.h>                                                               

#define NMAX  100				                        //Défini la taille max de la matrice
#define NTMAX  100				                        //Nombre de pas de temps max
#define nomfichier_espace "donnees_espace.txt"          //Geometrie
#define nomfichier_limites "donnees_limites.txt"        //Conditions aux limites
#define nomfichier_initiales "donnees_initiales.txt"    //Valeurs initiales
#define nomfichier_res "res.txt"                        //Création d'un fichier de résultats

// NI et NJ sont les nombres de mailles
// ----------------------------------------------------------------------------
// Définition des donnees physiques et variables globales

const float   rho = 1.20;			                    // Masse volumique de l'air en Kg/m3
const float   patm = 100000.;                           // Pression atmopsherique en Pa
const float   nu = 1.e-5;                               // Viscosite cinematique en m2/s;
float         Re = 0., Pe = 0.;                         // Nombre de Reynolds, de Peclet
const float   omega = 0.5;                              // Facteur de sous-relaxation
float         dt = 0.05;                                // Pas de temps initial (fixé pour éviter l'instabilité potentielle de la détection)
const float   TOLERANCE_CONV = 1.0e-5;                  // Tolérance pour la convergence


FILE *resfile;                                                                  // Pointeur de fichier pour les résultats
int i, j, N, NT, NI, NJ, iter, niter;                                           // Indices (i,j), tailles (NI,NJ), compteurs (iter, niter)
float H, Ur;                                                                    // Hauteur et Vitesse de référence
float x[NMAX][NMAX], y[NMAX][NMAX];                     // Geometrie (coordonnées des nœuds)
float vx[NMAX][NMAX], vy[NMAX][NMAX], p[NMAX][NMAX];    // Variables au temps n
float vxcl[4][NMAX], vycl[4][NMAX], pcl[4][NMAX];       // Conditions limites (0=Amont, 1=Bas, 2=Aval, 3=Haut)
float vx_plus1[NMAX][NMAX], vy_plus1[NMAX][NMAX], p_plus1[NMAX][NMAX];          //variables n+1 (prédites)
float vx_plus1_cp[NMAX][NMAX], vy_plus1_cp[NMAX][NMAX], p_plus1_cp[NMAX][NMAX], //variables n+1 (corrigées)
	      cp_p[NMAX][NMAX];             //correction de pression (delta P)
float temps;                                            // Temps
// ----------------------------------------------------------------------------
// Fonction lecture des donnees spatiales

void liregeometrie(void)
{
	FILE *iofile;                                                               // Pointeur de fichier local
	char cara[80];                                                              // Tampon pour lire les commentaires (chaînes)
	float r1, r2;                                                               // Variables temporaires pour lire les flottants

	iofile = fopen(nomfichier_espace,"r");                                      // Lecture du fichier des donnees d'espace
	fscanf(iofile, "%s", cara);                                                 // Lit le premier mot (commentaire)
	fscanf(iofile,"%d", &NI);                                                   // Lit l'entier suivant (NI)
	fscanf(iofile, "%s", cara);                                                 // Lit le mot suivant (commentaire)
	fscanf(iofile,"%d", &NJ);                                                   // Lit l'entier suivant (NJ)
	printf("NI %d,  NJ  %d \n", NI, NJ);                                        // Affiche les dimensions lues
	fscanf(iofile,"%s", cara);                                                  // Lit le mot suivant (commentaire)

	for (i=0; i<=NI; i++)                                                       // Boucle sur tous les nœuds en i (0 à NI)
		for (j=0; j<=NJ; j++)                                                   // Boucle sur tous les nœuds en j (0 à NJ)
        {
		fscanf(iofile,"%f %f", &r1, &r2);                                       // Lit les deux flottants (x y)
		x[i][j] = r1;                                                           // Stocke la coordonnée x
		y[i][j] = r2;                                                           // Stocke la coordonnée y
		printf("x %f,  y  %f \n", x[i][j], y[i][j]);                            // Affiche les coordonnées lues
	    }

	fclose(iofile);                                                             // Ferme le fichier
	return;                                                                     // Fin de la fonction
 }
// ----------------------------------------------------------------------------
//Fonction lecture des donnees initiales (H, Ur)

 void lireinitiales(void)
 {
    FILE *fichier;                                                              // Pointeur de fichier local
    char cara[80];                                                              // Tampon pour lire les commentaires
    float HH, UUr;                                                              // Variables temporaires pour H et Ur

    fichier = fopen(nomfichier_initiales,"r");                                  // Ouvre le fichier des initiales en lecture
    fscanf(fichier,"%s", cara);                                                 // Lit le mot (commentaire)
    fscanf(fichier,"%f", &HH);                                                  // Lit la valeur de H
    fscanf(fichier,"%s", cara);                                                 // Lit le mot (commentaire)
    fscanf(fichier,"%f", &UUr);                                                 // Lit la valeur de Ur
    H = HH;                                                                     // Affecte la valeur lue à la variable globale H
    Ur = UUr;                                                                   // Affecte la valeur lue à la variable globale Ur

    fclose(fichier);                                                            // Ferme le fichier
    return;                                                                     // Fin de la fonction
 }
// ----------------------------------------------------------------------------
// Mise en place des conditions initiales

void condinit(void)
{
	FILE *iofile;                                                               // Pointeur de fichier local (non utilisé ici)
	char cara[80];                                                              // Tampon (non utilisé ici)
	float r1, r2, r3;                                                           // Variables flottantes (non utilisées ici)

	for (i=0; i<=NI-1; i++)                                                     // Boucle sur les centres des mailles en i
        for (j=0; j<=NJ-1; j++)  p[i][j] = 0.;                                  // Initialise la pression relative à 0
	for (i=0; i<=NI; i++)                                                       // Boucle sur les nœuds/faces en i
        for (j=0; j<=NJ; j++)                                                   // Boucle sur les nœuds/faces en j
	    {
            vx[i][j] = 0.;                                                      // Initialise la vitesse x à 0
            vy[i][j] = 0.;                                                      // Initialise la vitesse y à 0
        }

// Mise des pressions des conditions initiales en valeurs absolues
	for (i=0; i<=NI-1; i++)                                                     // Boucle sur les centres des mailles
        for (j=0; j<=NJ-1; j++) p[i][j] = p[i][j]+patm;                         // Ajoute la pression atmosphérique
	return;                                                                     // Fin de la fonction
 }
// ----------------------------------------------------------------------------
// Fonction lecture des conditions aux limites

void lirelimites(void)
{
	FILE *iofile;                                                               // Pointeur de fichier local
	char cara[80];                                                              // Tampon pour lire les commentaires/mots-clés
	float rr1, rr2, r1[NMAX], r2[NMAX];                                         // Variables temporaires

	iofile = fopen(nomfichier_limites,"r");                                     // Ouvre le fichier des limites en lecture

//Lecture des conditions aux limites sur Amont _ Vitesses
	fscanf(iofile, "%s", cara);                                                 // Lit le mot-clé (ex: "Amont")
        printf("%s \n", cara);                                                      // Affiche le mot-clé lu
	for (j=0; j<=NJ; j++)                                                       // Boucle sur j (faces amont)
	{
	  fscanf(iofile,"%f %f", &rr1, &rr2);                                       // Lit vx et vy
          r1[j] = rr1;                                                              // Stocke vx temporairement
          r2[j] = rr2;                                                              // Stocke vy temporairement
	}
	printf("vxcl \n");                                                          // Affiche un titre
        for (j=0; j<=NJ-1; j++)                                                     // Boucle sur les mailles
	{
	  vxcl[0][j] = r1[j];                                                       // Stocke vx dans le tableau global CL (indice 0 = Amont)
	  printf("%d %f \n", j, vxcl[0][j]);                                        // Affiche la valeur lue
	}
        printf("vycl \n");                                                          // Affiche un titre
        for (j=0; j<=NJ-1; j++)                                                     // Boucle sur les mailles
	{
	  vycl[0][j] = r2[j];                                                       // Stocke vy dans le tableau global CL
	  printf("%d %f \n", j, vycl[0][j]);                                        // Affiche la valeur lue
	}

//Lecture des conditions aux limites sur Bas - Mur
	fscanf(iofile, "%s", cara);                                                 // Lit le mot-clé (ex: "Bas")
	for (i=0; i<=NI; i++)                                                       // Boucle sur i (faces bas)
    {
        fscanf(iofile,"%f %f", &rr1, &rr2);                                     // Lit vx et vy
        vxcl[1][i] = rr1;                                                       // Stocke vx dans CL (indice 1 = Bas)
        vycl[1][i] = rr2;                                                       // Stocke vy dans CL (indice 1 = Bas)
    }

//Lecture des conditions aux limites sur Aval - Pression
	fscanf(iofile, "%s", cara);                                                 // Lit le mot-clé (ex: "Aval")
	for (j=1; j<=NJ-1; j++)                                                     // Boucle sur j (mailles aval)
    {
        fscanf(iofile,"%f", &rr1);                                              // Lit la pression P
        pcl[2][j] = rr1;                                                        // Stocke P dans CL (indice 2 = Aval)
    }

//Lecture des conditions aux limites sur Haut - Mur
	fscanf(iofile, "%s", cara);                                                 // Lit le mot-clé (ex: "Haut")
	for (i=0; i<=NI; i++)                                                       // Boucle sur i (faces haut)
    {
        fscanf(iofile,"%f %f", &rr1, &rr2);                                     // Lit vx et vy
        vxcl[3][i] = rr1;                                                       // Stocke vx dans CL (indice 3 = Haut)
        vycl[3][i] = rr2;                                                       // Stocke vy dans CL (indice 3 = Haut)
    }

	fclose(iofile);                                                             // Ferme le fichier
	return;                                                                     // Fin de la fonction
 }
// ---------------------------------------------------------------------------
// Fonction application des conditions aux limites

void applimites(void)
{

//Application des conditions aux limites sur Amont _ Vitesses
	for (j=1; j<=NJ-2; j++)                                                     // Boucle sur les mailles internes de la frontière Amont
    {
        vx[0][j] = vxcl[0][j];                                                  // Applique vx d'entrée
        vy[0][j] = vycl[0][j];                                                  // Applique vy d'entrée
    }

//Application des conditions aux limites sur Bas - Mur
	for (i=0; i<=NI-1; i++)                                                     // Boucle sur les mailles internes de la frontière Bas
    {
        vx[i][0] = vxcl[1][i];                                                  // Applique vx du mur bas
        vy[i][0] = vycl[1][i];                                                  // Applique vy du mur bas
    }

//Application des conditions aux limites sur Aval - Pression
	for (j=1; j<=NJ-2; j++)                                                     // Boucle sur les mailles internes de la frontière Aval
    {
        p[NI-1][j] = pcl[2][j];                                                 // Applique la Pression de sortie
    }

//Application des conditions aux limites sur Haut - Mur
	for (i=0; i<=NI-1; i++)                                                     // Boucle sur les mailles internes de la frontière Haut
    {
        vx[i][NJ-1] = vxcl[3][i];                                               // Applique vx du mur haut
        vy[i][NJ-1] = vycl[3][i];                                               // Applique vy du mur haut
    }

	return;                                                                     // Fin de la fonction
}
// ----------------------------------------------------------------------------
// Definition du nombre de Reynolds et du temps

void donneesphysique(void)
{
	float tx, ty, tdiffusion, dx, dy;                                           // Variables locales pour les temps de stabilité
	tx = dt;                                                                    // Initialise le temps de convection x
	ty = dt;                                                                    // Initialise le temps de convection y

//calcul du nombre de Reynolds a l'aide de l'equation (5)
    Re = ((rho * Ur * H) /nu);                                                  // Calcule le Nombre de Reynolds global

//definition de dt (stabilité)
	for (i=0; i<=NI-1; i++)                                                     // Boucle sur les mailles en i
        for (j=0; j<=NJ-1; j++)                                                 // Boucle sur les mailles en j
        {
            dx = (x[i+1][j]-x[i][j]);                                           // Calcule le pas d'espace dx local
            dy = (y[i][j+1]-y[i][j]);                                           // Calcule le pas d'espace dy local

            if (vx[i][j] != 0.) tx = fabs(dx/vx[i][j]);                         // Calcule le temps de convection CFL en x
            if (vy[i][j] != 0.) ty = fabs(dy/vy[i][j]);                         // Calcule le temps de convection CFL en y
            tdiffusion = Re * 0.5 * (pow(dx,2)*pow(dy,2)) / (pow(dx,2)+pow(dy,2)); // Calcule le temps de diffusion critique

            if (tx < dt) dt = 0.9 * tx;                                         // Met à jour dt si la condition CFL en x est plus restrictive
            if (ty < dt) dt = 0.9 * ty;                                         // Met à jour dt si la condition CFL en y est plus restrictive
            if (tdiffusion < dt) dt = tdiffusion;                               // Met à jour dt si la condition de diffusion est plus restrictive
         }
 	 printf("Re %f \n",Re);                                                     // Affiche le Reynolds calculé
	 printf("dt %f \n",dt);                                                     // Affiche le pas de temps stable calculé
    // REMARQUE : Le dt global est fixé à 0.05 au début du code, cette fonction calcule mais n'écrase pas le dt fixe.
    return;                                                                     // Fin de la fonction
}
// ----------------------------------------------------------------------------
// Equation du mouvement

void mouvement(void) //calcul des vitesses à chaque maille en x et en y (Eq 17 et 18)
{
    float dx, dy;                                                               // Pas d'espace locaux
    float U1, U2, V1, V2;                                                       // Vitesses moyennes aux faces (selon les éqs. 17/18)
    float Pe1, Pe2, Pe3, Pe4;                                                   // Nombres de Peclet locaux
    float alpha1, alpha2, alpha3, alpha4;                                       // Coefficients de pondération (schéma de Raithby)
    float ae, aw, an, as, ap;                                                   // Coefficients de la discrétisation (Est, Ouest, Nord, Sud, Point)

    for (i = 1; i < NI; i++)                                                    // Boucle sur les mailles internes en i
        for (j = 1; j < NJ; j++)                                                // Boucle sur les mailles internes en j
        {
            dx = (x[i+1][j] - x[i][j]);                                         // Calcule dx
            dy = (y[i][j+1] - y[i][j]);                                         // Calcule dy

            // --- Calcul de vx_plus1 (vitesse u prédite, Éq. 17) ---
            U1 = (vx[i+1][j] + vx[i][j]) / 2.0;                                 // Vitesse moyenne face Est (pour u)
            U2 = (vx[i][j] + vx[i-1][j]) / 2.0;                                 // Vitesse moyenne face Ouest (pour u)
            V1 = (vy[i+1][j] + vy[i][j]) / 2.0;                                 // Vitesse moyenne face Nord (pour u)
            V2 = (vy[i+1][j-1] + vy[i][j-1]) / 2.0;                             // Vitesse moyenne face Sud (pour u)

            Pe1 = Re * dx * U1; Pe2 = Re * dx * U2;                             // Calcule Peclet faces Est, Ouest
            Pe3 = Re * dy * V1; Pe4 = Re * dy * V2;                             // Calcule Peclet faces Nord, Sud

            // Calcule les coefficients alpha (schéma pondéré)
            alpha1 = copysign(1.0, U1) * (pow(Pe1, 2.0) / (10.0 + 2.0 * pow(Pe1, 2.0)));
            alpha2 = copysign(1.0, U2) * (pow(Pe2, 2.0) / (10.0 + 2.0 * pow(Pe2, 2.0)));
            alpha3 = copysign(1.0, V1) * (pow(Pe3, 2.0) / (10.0 + 2.0 * pow(Pe3, 2.0)));
            alpha4 = copysign(1.0, V2) * (pow(Pe4, 2.0) / (10.0 + 2.0 * pow(Pe4, 2.0)));

            // Calcule les coefficients de discrétisation 'a' pour u (Éq. 17)
            ae = (dt / dx) * ((alpha1 - 0.5) * U1 + (1.0 / (Re * dx)));
            aw = (dt / dx) * ((alpha2 + 0.5) * U2 + (1.0 / (Re * dx)));
            an = (dt / dy) * ((alpha3 - 0.5) * V1 + (1.0 / (Re * dy)));
            as = (dt / dy) * ((alpha4 + 0.5) * V2 + (1.0 / (Re * dy)));
            ap = -(ae + aw + an + as);                                          

            // Calcule la vitesse u prédite (vx_plus1) à l'itération n+1 (Éq. 17)
            vx_plus1[i][j] = (1.0 + ap) * vx[i][j] + ae * vx[i+1][j] + aw * vx[i-1][j] + an * vx[i][j+1] + as * vx[i][j-1] +
                             (p[i-1][j] - p[i][j]) * (dt / dx); // Terme de gradient de pression

            // --- Calcul de vy_plus1 (vitesse v prédite, Éq. 18) ---
            U1 = (vx[i][j+1] + vx[i][j]) / 2.0;                                 // Vitesse moyenne face Est (pour v)
            U2 = (vx[i-1][j+1] + vx[i-1][j]) / 2.0;                             // Vitesse moyenne face Ouest (pour v)
            V1 = (vy[i][j] + vy[i][j+1]) / 2.0;                                 // Vitesse moyenne face Nord (pour v)
            V2 = (vy[i][j] + vy[i][j-1]) / 2.0;                                 // Vitesse moyenne face Sud (pour v)

            Pe1 = Re * dx * U1; Pe2 = Re * dx * U2;                             // Recalcule Peclet faces Est, Ouest
            Pe3 = Re * dy * V1; Pe4 = Re * dy * V2;                             // Recalcule Peclet faces Nord, Sud

            // Recalcule les coefficients alpha
            alpha1 = copysign(1.0, U1) * (pow(Pe1, 2.0) / (10.0 + 2.0 * pow(Pe1, 2.0)));
            alpha2 = copysign(1.0, U2) * (pow(Pe2, 2.0) / (10.0 + 2.0 * pow(Pe2, 2.0)));
            alpha3 = copysign(1.0, V1) * (pow(Pe3, 2.0) / (10.0 + 2.0 * pow(Pe3, 2.0)));
            alpha4 = copysign(1.0, V2) * (pow(Pe4, 2.0) / (10.0 + 2.0 * pow(Pe4, 2.0)));

            // Recalcule les coefficients 'a' pour v (Éq. 18)
            ae = (dt / dx) * ((alpha1 - 0.5) * U1 + (1.0 / (Re * dx)));
            aw = (dt / dx) * ((alpha2 + 0.5) * U2 + (1.0 / (Re * dx)));
            an = (dt / dy) * ((alpha3 - 0.5) * V1 + (1.0 / (Re * dy)));
            as = (dt / dy) * ((alpha4 + 0.5) * V2 + (1.0 / (Re * dy)));
            ap = -(ae + aw + an + as);

            // Calcule la vitesse v prédite (vy_plus1) à l'itération n+1 (Éq. 18)
            vy_plus1[i][j] = (1.0 + ap) * vy[i][j] + ae * vy[i+1][j] + aw * vy[i-1][j] + an * vy[i][j+1] + as * vy[i][j-1] +
                             (p[i][j-1] - p[i][j]) * (dt / dy); // Terme de gradient de pression
        }
	return;                                                                     // Fin de la fonction
}
// ----------------------------------------------------------------------------
// Correction de pression - Equation de continuite

void corrpression(void)
{
    float dx = x[1][0] - x[0][0];     // maillage régulier => dx constant
    float dy = y[0][1] - y[0][0];     // maillage régulier => dy constant

    // Sécurité : dt ne doit JAMAIS être nul
    if (dt < 1e-10f) {
        printf("WARNING: dt trop petit (dt = %e), clamp à 1e-10\n", dt);
        dt = 1e-10f;
    }

    // 0. Initialiser cp_p et copier les valeurs provisoires
    for (i = 0; i <= NI; i++)
        for (j = 0; j <= NJ; j++) {
            cp_p[i][j]        = 0.0f;
            vx_plus1_cp[i][j] = vx_plus1[i][j];
            vy_plus1_cp[i][j] = vy_plus1[i][j];
            p_plus1_cp[i][j]  = p[i][j];
        }

    // 1. Calcul de la correction de pression (Eq. 23) sur les mailles internes
    //    IMPORTANT : on s'arrête à NI-2 et NJ-2, on ne touche pas les bords
    for (i = 1; i < NI-1; i++)
        for (j = 1; j < NJ-1; j++)
        {
            float div_u =
                (vx_plus1[i][j] - vx_plus1[i-1][j]) / dx +
                (vy_plus1[i][j] - vy_plus1[i][j-1]) / dy;

            float num   = dx*dx * dy*dy;
            float denom = 2.0f * dt * (dx*dx + dy*dy);

            cp_p[i][j] = - (num / denom) * div_u;
        }

    // 2. Correction des vitesses et de la pression (Eq. 24) sur les mailles internes
    for (i = 1; i < NI-1; i++)
        for (j = 1; j < NJ-1; j++)
        {
            float dcp_dx = (cp_p[i][j] - cp_p[i-1][j]) / dx;
            float dcp_dy = (cp_p[i][j] - cp_p[i][j-1]) / dy;

            vx_plus1_cp[i][j] = vx_plus1[i][j] - dt * dcp_dx;
            vy_plus1_cp[i][j] = vy_plus1[i][j] - dt * dcp_dy;

            p_plus1_cp[i][j]  = p[i][j] + cp_p[i][j];
        }

    // 3. Réimposer la pression aval (Dirichlet) après la correction
    for (j = 1; j < NJ-1; j++) {
        p_plus1_cp[NI-1][j] = pcl[2][j];
        // éventuel traitement sur vx, vy à l'aval (souvent extrapolation ou copie)
        // vx_plus1_cp[NI-1][j] = vx_plus1_cp[NI-2][j];
        // vy_plus1_cp[NI-1][j] = vy_plus1_cp[NI-2][j];
    }

    return;
}

// ----------------------------------------------------------------------------
//Test de convergence

int convergence(void) // Note: retourne un entier (int)
{
    float max_residual_vx = 0.0;                                                // Résidu max pour vx
    float max_residual_vy = 0.0;                                                // Résidu max pour vy
    float max_residual_p = 0.0;                                                 // Résidu max pour p
    float residual;                                                             // Résidu local temporaire

    // Calcul du résidu maximal pour la vitesse en X (vx)
    for (i = 1; i < NI; i++)                                                    // Boucle sur les mailles internes
        for (j = 1; j < NJ; j++)
        {
            residual = fabs(vx_plus1_cp[i][j] - vx[i][j]);                      // Différence absolue entre n+1 et n
            if (residual > max_residual_vx)                                     // Si c'est le plus grand trouvé...
            {
                max_residual_vx = residual;                                     // ...on le stocke
            }
        }

    // Calcul du résidu maximal pour la vitesse en Y (vy)
    for (i = 1; i < NI; i++)
        for (j = 1; j < NJ; j++)
        {
            residual = fabs(vy_plus1_cp[i][j] - vy[i][j]);                      // Différence absolue
            if (residual > max_residual_vy)
            {
                max_residual_vy = residual;
            }
        }

    // Calcul du résidu maximal pour la Pression (p)
    for (i = 1; i < NI-1; i++)                                                  // Boucle sur les mailles (évite les bords de P)
        for (j = 1; j < NJ-1; j++)
        {
            residual = fabs(p_plus1_cp[i][j] - p[i][j]);                        // Différence absolue
            if (residual > max_residual_p)
            {
                max_residual_p = residual;
            }
        }
    
    // Vérifie si TOUS les résidus sont inférieurs à la tolérance
    if (max_residual_vx < TOLERANCE_CONV && max_residual_vy < TOLERANCE_CONV && max_residual_p < TOLERANCE_CONV)
    {
        printf("\n*** CONVERGENCE ATTEINTE après %d itérations ! ***\n", iter); // Affiche le succès
        fprintf(resfile, "\n*** CONVERGENCE ATTEINTE après %d itérations ! ***\n", iter); // Écrit le succès
        return 1;                                                               // Retourne 1 (VRAI, convergence atteinte)
    }
    
    return 0;                                                                   // Retourne 0 (FAUX, pas encore convergé)
 }

// ----------------------------------------------------------------------------
// Programme principal

int main(int argc, char *argv[])
{
  	char car[24];                                                               // Tampon local
    int converged_status = 0;                                                   // Drapeau pour suivre l'état de convergence (0 = non, 1 = oui)

    printf("Initialisations diverses\n");                                       // Affiche le statut
	resfile = fopen(nomfichier_res,"w");                                        // Ouvre le fichier de résultats en écriture
	temps = 0.;                                                                 // Initialise le temps
	printf("Nombre d'iterations : \n");                                         // Demande à l'utilisateur le nombre d'itérations a realiser
	scanf("%d", &niter);                                                        // Lit le nombre max d'itérations
	fprintf(resfile, "Modele VF \n");                                           // Écrit l'en-tête dans le fichier résultats
	fprintf(resfile, "Nombre d'iterations : %d\n", niter);                      // Écrit le nombre d'itérations

    printf("Lecture des donnees spatiales\n");                                  // Affiche le statut
	liregeometrie();                                                            // Appelle la fonction de lecture de la géométrie
    fprintf(resfile, "La taille de la matrice est de NI=%d NJ=%d \n", NI, NJ);  // Écrit la taille du maillage lue

    printf("Lecture des conditions aux limites\n");                             // Affiche le statut
  	lirelimites();                                                              // Appelle la fonction de lecture des CL

    printf("Lecture des valeurs initiales\n");                                  // Affiche le statut
    lireinitiales();                                                            // Appelle la fonction de lecture de H et Ur

    printf("Mise en place des conditions initiales\n");                         // Affiche le statut
	condinit();                                                                 // Appelle la fonction d'initialisation (met tout à 0 et Patm)

	printf("Debut des calculs\n");                                              // Affiche le statut
    fprintf(resfile, "rho = %f \n", rho);                                       // Écrit la masse volumique
    fprintf(resfile, "nu = %f \n", nu);                                         // Écrit la viscosité

// --- DÉBUT DE LA BOUCLE PRINCIPALE ---
	for (iter=1; iter<=niter; iter++)                                           // Boucle de 1 jusqu'au nombre max d'itérations
    {
        // (Les printf et fprintf pour l'itération ont été retirés pour alléger la sortie)
		donneesphysique();                                                      // Calcule Re et dt (basé sur le dt fixe de 0.05)

        printf("Application des conditions aux limites\n");                     // Affiche le statut
		applimites();                                                           // Applique les CL (entrée, murs, sortie)

        printf("Resolution de l'equation du mouvement\n");                      // Affiche le statut
		mouvement();                                                            // Calcule vx_plus1 et vy_plus1 (prédites)
        // (Pas d'impression intermédiaire)

		printf("Correction de pression\n");                                     // Affiche le statut
		corrpression();                                                         // Calcule cp_p, vx_plus1_cp, vy_plus1_cp, p_plus1_cp
        // (Pas d'impression intermédiaire)

		printf("Test de convergence\n");                                        // Affiche le statut
        converged_status = convergence();                                       // Vérifie la convergence, récupère le statut (0 ou 1)

		if (converged_status == 1)                                              // Si le statut est 1 (convergence atteinte)...
        {
            break;                                                              // ...on arrête la boucle 'for'
		}

         // Mise à jour des variables pour la prochaine itération
         for (i=1; i<NI; i++)                                                   // Boucle sur les mailles
            for (j=1; j<NJ; j++)
            {
                vx[i][j] = vx_plus1_cp[i][j];                                   // vx(n) = vx(n+1) corrigé
				vy[i][j] = vy_plus1_cp[i][j];                                   // vy(n) = vy(n+1) corrigé
                p[i][j] = p_plus1_cp[i][j];                                     // p(n) = p(n+1) corrigé
            }
   
    } // --- FIN DE LA BOUCLE PRINCIPALE ---

    
// --- IMPRESSION DES RÉSULTATS FINAUX (Après la boucle) ---

    if (converged_status == 0)                                                  // Si la boucle s'est terminée sans que le statut soit 1
    {
        printf("\n*** CONVERGENCE NON ATTEINTE après %d itérations. ***\n", niter); // Affiche l'échec
		fprintf(resfile, "\n*** CONVERGENCE NON ATTEINTE après %d itérations. ***\n", niter); // Écrit l'échec
	}

    // Titre pour les résultats finaux
    fprintf(resfile, "\n\nLes résultats corrigés de la dernière iteration sont les suivants:\n");
    fprintf(resfile, "Re: %f \n", Re);                                          // Écrit le Reynolds final
    fprintf(resfile, "dt: %f \n", dt);                                          // Écrit le pas de temps final

    // Impression du tableau de la dernière itération pour la vitesse X (vx)
    fprintf(resfile, "\nVitesses Corrigées Finales Vx (m/s) [j=lignes, i=colonnes]:\n");
	for (j = NJ-1; j >= 1; j--)                                                 // Boucle sur les lignes (j), du haut (NJ-1) vers le bas (1)
    {
        for (i = 1; i < NI; i++)                                                // Boucle sur les colonnes (i)
        {
            fprintf(resfile, "%-14.5e ", vx[i][j]);                             // Imprime la valeur de vx formatée
		}
        fprintf(resfile, "\n");                                                 // Saut de ligne à la fin de chaque ligne (j)
	}

    // Impression du tableau de la dernière itération pour la vitesse Y (vy)
    fprintf(resfile, "\nVitesses Corrigées Finales Vy (m/s) [j=lignes, i=colonnes]:\n");
	for (j = NJ-1; j >= 1; j--)                                                 // Boucle sur les lignes (j)
    {
        for (i = 1; i < NI; i++)                                                // Boucle sur les colonnes (i)
        {
            fprintf(resfile, "%-14.5e ", vy[i][j]);                             // Imprime la valeur de vy formatée
		}
        fprintf(resfile, "\n");                                                 // Saut de ligne
	}

    // Impression du tableau de la dernière itération pour la Pression (p)
    fprintf(resfile, "\nPression Corrigée Finale p (Pa) [j=lignes, i=colonnes]:\n");
	for (j = NJ-1; j >= 1; j--)                                                 // Boucle sur les lignes (j)
    {
        for (i = 1; i < NI; i++)                                                // Boucle sur les colonnes (i)
        {
            fprintf(resfile, "%-14.5e ", p[i][j]);                              // Imprime la valeur de p formatée
		}
        fprintf(resfile, "\n");                                                 // Saut de ligne
	}

    // --- FIN DU BLOC D'IMPRESSION FINAL ---

    fclose(resfile);                                                            // Ferme le fichier de résultats
    system("PAUSE");                                                            // Met la console en pause (Windows)
	return 0;                                                                   // Termine le programme avec succès
}