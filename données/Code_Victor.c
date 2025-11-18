// ----------------------------------------------------------------------------
//                                 MODELE VF
//
// Resolution des equations de Navier-Stokes a l'aide d'un modele en volumes
// finis de type explicite et d'un schema spatial pondere
//
// Patrick Haas, prof. HES
// http://www.cmefe.ch
// HES-SO                                                              V0.2
// ----------------------------------------------------------------------------

#include <windows.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NMAX  100				                        //Nombre de i ou j max
#define NTMAX  100				                        //Nombre de pas de temps max
#define nomfichier_espace "donnees_espace.txt"          //Geometrie
#define nomfichier_limites "donnees_limites.txt"        //Conditions aux limites
#define nomfichier_initiales "donnees_initiales.txt"    //Valeurs initiales
#define nomfichier_res "res.txt"                        //Resultats

// NI et NJ sont les nombres de mailles
//
// ----------------------------------------------------------------------------
// Donnees physiques et variables globales

const float   rho = 1.20;			                    // Masse volumique de l'air en Kg/m3
const float   patm = 100000.;                           // Pression atmopsherique en Pa
const float   nu = 1.e-5;                               // Viscosite cinematique en m2/s;
float         Re = 0., Pe = 0.;                         // Nombre de Reynolds, de Peclet
const float   omega = 0.5;                              // Facteur de sous-relaxation
float         dt = 1.0;                                 // Pas de temps initial


FILE *resfile;
int i, j, N, NT, NI, NJ, iter, niter;
float H, Ur;
float x[NMAX][NMAX], y[NMAX][NMAX];                     // Geometrie
float vx[NMAX][NMAX], vy[NMAX][NMAX], p[NMAX][NMAX];    // Variables
float vxcl[4][NMAX], vycl[4][NMAX], pcl[4][NMAX];       // Conditions limites
float vx_plus1[NMAX][NMAX], vy_plus1[NMAX][NMAX], p_plus1[NMAX][NMAX];          //variables n+1
float vx_plus1_cp[NMAX][NMAX], vy_plus1_cp[NMAX][NMAX], p_plus1_cp[NMAX][NMAX],
	      cp_p[NMAX][NMAX];             //variables n+1 avec correction de pression(continuite)
float temps;                                            // Temps




// ----------------------------------------------------------------------------
// Fonction lecture des donnees spatiales

void liregeometrie(void)
{
	FILE *iofile;
	char cara[80];
	float r1, r2;

	iofile = fopen(nomfichier_espace,"r");

	fscanf(iofile, "%s", cara);
	fscanf(iofile,"%d", &NI);
	fscanf(iofile, "%s", cara);
	fscanf(iofile,"%d", &NJ);
	printf("NI %d,  NJ  %d \n", NI, NJ);
	fscanf(iofile,"%s", cara);

	for (i=0; i<=NI; i++)
		for (j=0; j<=NJ; j++)
        {
		fscanf(iofile,"%f %f", &r1, &r2);
		x[i][j] = r1;
		y[i][j] = r2;
		printf("x %f,  y  %f \n", x[i][j], y[i][j]);
	    }

	fclose(iofile);
	return;
 }
// ----------------------------------------------------------------------------
//Fonction lecture des donnees initiales (H, Ur)

 void lireinitiales(void)
 {
    FILE *fichier;
    char cara[80];
    float HH, UUr;

    fichier = fopen(nomfichier_initiales,"r");
    fscanf(fichier,"%s", cara);
    fscanf(fichier,"%f", &HH);
    fscanf(fichier,"%s", cara);
    fscanf(fichier,"%f", &UUr);
    H = HH;
    Ur = UUr;

    fclose(fichier);
    return;
 }
// ----------------------------------------------------------------------------
// Mise en place des conditions initiales

void condinit(void)
{
	FILE *iofile;
	char cara[80];
	float r1, r2, r3;

//	printf("%d  %d \n", NI, NJ);

	for (i=0; i<=NI-1; i++)
        for (j=0; j<=NJ-1; j++)  p[i][j] = 0.;
    for (i=0; i<=NI; i++)
        for (j=0; j<=NJ; j++)
	    {
            vx[i][j] = 0.;
            vy[i][j] = 0.;
        }

// Mise des pressions des conditions initiales en valeurs absolues
	for (i=0; i<=NI-1; i++)
        for (j=0; j<=NJ-1; j++) p[i][j] = p[i][j]+patm;

	return;
 }
// ----------------------------------------------------------------------------
// Fonction lecture des conditions aux limites

void lirelimites(void)
{
	FILE *iofile;
	char cara[80];
	float rr1, rr2, r1[NMAX], r2[NMAX];

	iofile = fopen(nomfichier_limites,"r");

//Lecture des conditions aux limites sur Amont _ Vitesses
	fscanf(iofile, "%s", cara);
        printf("%s \n", cara);
	for (j=0; j<=NJ; j++)
	{
	  fscanf(iofile,"%f %f", &rr1, &rr2);
          r1[j] = rr1;
          r2[j] = rr2;
	}
        //Pour vxcl
	printf("vxcl \n");
        for (j=0; j<=NJ-1; j++)
	{
	  vxcl[0][j] = r1[j];
	  printf("%d %f \n", j, vxcl[0][j]);
	}
        //Pour vycl
        printf("vycl \n");
        for (j=0; j<=NJ-1; j++)
	{
	  vycl[0][j] = r2[j];
	  printf("%d %f \n", j, vycl[0][j]);
	}

//Lecture des conditions aux limites sur Bas - Mur
	fscanf(iofile, "%s", cara);
	for (i=0; i<=NI; i++)
    {
        fscanf(iofile,"%f %f", &rr1, &rr2);
        vxcl[1][i] = rr1;
        vycl[1][i] = rr2;
    }

//Lecture des conditions aux limites sur Aval - Pression
	fscanf(iofile, "%s", cara);
	for (j=1; j<=NJ-1; j++)
    {
        fscanf(iofile,"%f", &rr1);
        pcl[2][j] = rr1;
    }

//Lecture des conditions aux limites sur Haut - Mur
	fscanf(iofile, "%s", cara);
	for (i=0; i<=NI; i++)
    {
        fscanf(iofile,"%f %f", &rr1, &rr2);
        vxcl[3][i] = rr1;
        vycl[3][i] = rr2;
    }

	fclose(iofile);
	return;
 }
 // ---------------------------------------------------------------------------
// Fonction application des conditions aux limites

void applimites(void)
{

//Application des conditions aux limites sur Amont _ Vitesses
	for (j=1; j<=NJ-2; j++)
    {
        vx[0][j] = vxcl[0][j];
        vy[0][j] = vycl[0][j];
    }

//Application des conditions aux limites sur Bas - Mur
	for (i=0; i<=NI-1; i++)
    {
        vx[i][0] = vxcl[1][i];
        vy[i][0] = vycl[1][i];
    }

//Application des conditions aux limites sur Aval - Pression
	for (j=1; j<=NJ-2; j++)
    {
        p[NI-1][j] = pcl[2][j];
    }

//Application des conditions aux limites sur Haut - Mur
	for (i=0; i<=NI-1; i++)
    {
        vx[i][NJ-1] = vxcl[3][i];
        vy[i][NJ-1] = vycl[3][i];
    }

	return;
}
// ----------------------------------------------------------------------------
// Definition du nombre de Reynolds et du temps

void donneesphysique(void)
{
	float tx, ty, tdiffusion, dx, dy;

	tx = dt;
	ty = dt;

//calcul du nombre de Reynolds a l'aide de l'equation (5)

    Re = ((rho * Ur * H) /nu);

//definition de dt

	for (i=0; i<=NI-1; i++)
        for (j=0; j<=NJ-1; j++)
        {
            dx = (x[i+1][j]-x[i][j]);
            dy = (y[i][j+1]-y[i][j]);

            if (vx[i][j] != 0.) tx = fabs(dx/vx[i][j]);      //temps sur x
            if (vy[i][j] != 0.) ty = fabs(dy/vy[i][j]);      //temps sur y
            tdiffusion = Re * 0.5 * (pow(dx,2)*pow(dy,2)) / (pow(dx,2)+pow(dy,2));      //condition de temps liee a la diffusion

            if (tx < dt) dt = 0.9 * tx;
            if (ty < dt) dt = 0.9 * ty;
            if (tdiffusion < dt) dt = tdiffusion;
         }
 	 printf("Re %f \n",Re);
	 printf("dt %f \n",dt);

    return;
}
// ----------------------------------------------------------------------------
// Equation du mouvement
int sign(double x) {
    if (x > 0.0) return 1;
    if (x < 0.0) return -1;
    return 0;
}

void mouvement(
    int NI, int NJ,
    double dt, double Re,
    double **x, double **y,
    double **p,
    double **vx, double **vy,
    double **vx_plus1, double **vy_plus1
){
    // Initialisation
    for (int i = 0; i < NI; i++) {
        for (int j = 0; j < NJ; j++) {
            vx_plus1[i][j] = 0.0;
            vy_plus1[i][j] = 0.0;
        }
    }

    for (int ii = 1; ii < NI - 1; ii++) {
        for (int jj = 1; jj < NJ - 1; jj++) {

            double dx = x[ii+1][jj] - x[ii][jj];
            double dy = y[ii][jj+1] - y[ii][jj];

            // --------- CALCUL vx_plus1 ----------
            double U_1x = (vx[ii+1][jj] + vx[ii][jj]) / 2.0;
            double U_2x = (vx[ii][jj] + vx[ii-1][jj]) / 2.0;
            double V_1x = (vy[ii+1][jj] + vy[ii][jj]) / 2.0;
            double V_2x = (vy[ii+1][jj-1] + vy[ii][jj-1]) / 2.0;

            double Pe_1x = Re * dx * U_1x;
            double Pe_2x = Re * dx * U_2x;
            double Pe_3x = Re * dy * V_1x;
            double Pe_4x = Re * dy * V_2x;

            double alpha_1x = sign(U_1x) * Pe_1x * Pe_1x / (10.0 + 2.0 * Pe_1x * Pe_1x);
            double alpha_2x = sign(U_2x) * Pe_2x * Pe_2x / (10.0 + 2.0 * Pe_2x * Pe_2x);
            double alpha_3x = sign(V_1x) * Pe_3x * Pe_3x / (10.0 + 2.0 * Pe_3x * Pe_3x);
            double alpha_4x = sign(V_2x) * Pe_4x * Pe_4x / (10.0 + 2.0 * Pe_4x * Pe_4x);

            double a_ex = dt/dx * ((alpha_1x - 0.5) * U_1x + 1.0/(Re*dx));
            double a_wx = dt/dx * ((alpha_2x + 0.5) * U_2x + 1.0/(Re*dx));
            double a_nx = dt/dy * ((alpha_3x - 0.5) * V_1x + 1.0/(Re*dy));
            double a_sx = dt/dy * ((alpha_4x + 0.5) * V_2x + 1.0/(Re*dy));

            double a_px = -(a_ex + a_wx + a_nx + a_sx);

            // --------- CALCUL vy_plus1 ----------
            double U_1y = (vx[ii][jj+1] + vx[ii][jj]) / 2.0;
            double U_2y = (vx[ii-1][jj+1] + vx[ii-1][jj]) / 2.0;
            double V_1y = (vy[ii][jj] + vy[ii][jj+1]) / 2.0;
            double V_2y = (vy[ii][jj] + vy[ii][jj-1]) / 2.0;

            double Pe_1y = Re * dx * U_1y;
            double Pe_2y = Re * dx * U_2y;
            double Pe_3y = Re * dy * V_1y;
            double Pe_4y = Re * dy * V_2y;

            double alpha_1y = sign(U_1y) * Pe_1y*Pe_1y / (10.0 + 2.0*Pe_1y*Pe_1y);
            double alpha_2y = sign(U_2y) * Pe_2y*Pe_2y / (10.0 + 2.0*Pe_2y*Pe_2y);
            double alpha_3y = sign(V_1y) * Pe_3y*Pe_3y / (10.0 + 2.0*Pe_3y*Pe_3y);
            double alpha_4y = sign(V_2y) * Pe_4y*Pe_4y / (10.0 + 2.0*Pe_4y*Pe_4y);

            double a_ey = dt/dx * ((alpha_1y - 0.5) * U_1y + 1.0/(Re*dx));
            double a_wy = dt/dx * ((alpha_2y + 0.5) * U_2y + 1.0/(Re*dx));
            double a_ny = dt/dy * ((alpha_3y - 0.5) * V_1y + 1.0/(Re*dy));
            double a_sy = dt/dy * ((alpha_4y + 0.5) * V_2y + 1.0/(Re*dy));

            double a_py = -(a_ey + a_wy + a_ny + a_sy);

            // --------- ASSEMBLAGE FINAL ----------
            vx_plus1[ii][jj] =
                    (1.0 + a_px) * vx[ii][jj]
                  + a_ex * vx[ii+1][jj]
                  + a_wx * vx[ii-1][jj]
                  + a_nx * vx[ii][jj+1]
                  + a_sx * vx[ii][jj-1]
                  + (p[ii][jj] - p[ii+1][jj]) * dt / dx;

            vy_plus1[ii][jj] =
                    (1.0 + a_py) * vy[ii][jj]
                  + a_ey * vy[ii+1][jj]
                  + a_wy * vy[ii-1][jj]
                  + a_ny * vy[ii][jj+1]
                  + a_sy * vy[ii][jj-1]
                  + (p[ii][jj] - p[ii][jj+1]) * dt / dy;
        }
    }
}

// ----------------------------------------------------------------------------
// Correction de pression - Equation de continuite
void corrpression(
    int NI, int NJ,
    double dt,
    double **x, double **y,
    double **vx_plus1, double **vy_plus1,
    double **vx_plus1_cp, double **vy_plus1_cp,
    double **cp_p, double **p_plus1_cp,
    double **p,
    double **pcl,
    double omega
){
    double dx = x[1][0] - x[0][0];
    double dy = y[0][1] - y[0][0];

    double dx2 = dx * dx;
    double dy2 = dy * dy;

    // Facteur (23)
    double C = - dx2 * dy2 / (2.0 * dt * (dx2 + dy2));

    // 0. Initialisation
    for (int i = 0; i <= NI; i++) {
        for (int j = 0; j <= NJ; j++) {

            cp_p[i][j]       = 0.0;
            vx_plus1_cp[i][j] = vx_plus1[i][j];
            vy_plus1_cp[i][j] = vy_plus1[i][j];
            p_plus1_cp[i][j]  = p[i][j];
        }
    }

    // 1. Calcul de δp sur les mailles internes
    for (int i = 1; i < NI - 1; i++) {
        for (int j = 1; j < NJ; j++) {

            double du_dx = (vx_plus1[i][j] - vx_plus1[i-1][j]) / dx;
            double dv_dy = (vy_plus1[i][j] - vy_plus1[i][j-1]) / dy;

            double raw_cp = C * (du_dx + dv_dy);
            cp_p[i][j] = omega * raw_cp;  // sous-détente
        }
    }

    // 2. Correction des vitesses + pression
    for (int i = 1; i < NI - 1; i++) {
        for (int j = 1; j < NJ; j++) {

            double dcp_dx = (cp_p[i][j] - cp_p[i-1][j]) / dx;
            double dcp_dy = (cp_p[i][j] - cp_p[i][j-1]) / dy;

            vx_plus1_cp[i][j] = vx_plus1[i][j] - dt * dcp_dx;
            vy_plus1_cp[i][j] = vy_plus1[i][j] - dt * dcp_dy;

            p_plus1_cp[i][j] = p[i][j] + cp_p[i][j];
        }
    }

    // 3. Condition aval Dirichlet
    for (int j = 1; j < NJ - 1; j++) {
        p_plus1_cp[NI-1][j] = pcl[2][j];

        // Pas de correction de vitesse en aval
        vx_plus1_cp[NI-1][j] = vx_plus1[NI-1][j];
        vy_plus1_cp[NI-1][j] = vy_plus1[NI-1][j];
    }
}

// ----------------------------------------------------------------------------
//Test de convergence

void convergence(void)
{



//Ajouter ici votre code si vous d�sirez r�aliser un test de convergence



    return;
}


// ----------------------------------------------------------------------------
// Programme principal

int main(int argc, char *argv[])
{
  	char car[24];


// Initialisations diverses

    printf("Initialisations diverses\n");
	resfile = fopen(nomfichier_res,"w");
	temps = 0.;
    printf("Nombre d'iterations : \n");
	scanf("%d", &niter);                                  //Nombre d'iterations
	fprintf(resfile, "Modele VF \n");
	fprintf(resfile, "Nombre d'iterations : %d\n", niter);

// Lecture des donnees spatiales

    printf("Lecture des donnees spatiales\n");
	liregeometrie();
    fprintf(resfile, "i j x y : \n");
	for (i=0; i<=NI; i++)
        for (j=0; j<=NJ; j++) fprintf(resfile, "%d  %d  %f  %f  \n", i, j, x[i][j], y[i][j]);

// Lecture des conditions aux limites

    printf("Lecture des conditions aux limites\n");
  	lirelimites();
    fprintf(resfile, "Conditions aux limites sur Amont: \n");
    for (j=0; j<=NJ-1; j++)fprintf(resfile, "vxcl vycl pcl : %f  %f  %f  \n",
           vxcl[0][j], vycl[0][j], pcl[0][j]);
    fprintf(resfile, "Conditions aux limites sur Bas: \n");
    for (i=0; i<=NI-1; i++)fprintf(resfile, "vxcl vycl pcl : %f  %f  %f  \n",
           vxcl[1][i], vycl[1][i], pcl[1][i]);
    fprintf(resfile, "Conditions aux limites sur Aval: \n");
    for (j=0; j<=NJ-1; j++)fprintf(resfile, "vxcl vycl pcl : %f  %f  %f  \n",
           vxcl[2][j], vycl[2][j], pcl[2][j]);
    fprintf(resfile, "Conditions aux limites sur Haut: \n");
    for (i=0; i<=NI-1; i++)fprintf(resfile, "vxcl vycl pcl : %f  %f  %f  \n",
           vxcl[3][i], vycl[3][i], pcl[3][i]);

// Lecture de quelques valeurs initiales

    printf("Lecture des valeurs initiales\n");
    lireinitiales();
    printf("Valeurs initiales, H %f et Ur %f\n", H, Ur);
    fprintf(resfile, "Valeurs initiales, H %f et Ur %f \n", H, Ur);

// 1. Mise en place des conditions initiales

    printf("Mise en place des conditions initiales\n");
	condinit();

// Debut des calculs

    printf("Debut des calculs\n");
    fprintf(resfile, "rho = %f \n", rho);
    fprintf(resfile, "nu = %f \n", nu);

    for (iter=1; iter<=niter; iter++)           // Boucle principale sur les iterations
  {

        printf("\nIteration %d \n", iter);
        fprintf(resfile,"\nIteration %d \n", iter);

// Calcul du nombre de Reynolds et du pas de temps

        printf("Definition Reynolds et dt\n");
        donneesphysique();
        printf("Re dt : %f %f \n", Re, dt);
        fprintf(resfile,"Re dt : %f %f \n", Re, dt);

// 2. Application des conditions aux limites

        printf("Application des conditions aux limites\n");
        applimites();
        fprintf(resfile,"\nApplication des conditions aux limites sur Amont - Vitesses: \n");
        for (j=1; j<=NJ-2; j++)fprintf(resfile, "vx vy : %f %f \n", vx[0][j],vy[0][j]);
        fprintf(resfile,"Application des conditions aux limites sur Bas - Mur: \n");
        for (i=0; i<=NI-1; i++)fprintf(resfile, "vx vy : %f %f \n", vx[i][0], vy[i][0]);
        fprintf(resfile,"Application des conditions aux limites sur Haut - Mur: \n");
        for (i=0; i<=NI-1; i++)fprintf(resfile, "vx vy : %f %f \n", vx[i][NJ-1], vy[i][NJ-1]);
        fprintf(resfile,"Application des conditions aux limites sur Aval - Pression: \n");
        for (j=1; j<=NJ-2; j++)fprintf(resfile, "p : %f \n", p[NI-1][j]);

// 3. Resolution de l'equation du mouvement (17) et (18)

        printf("Resolution de l'equation du mouvement\n");
        mouvement(
    NI, NJ,
    dt, Re,
    x, y,
    p,
    vx, vy,
    vx_plus1, vy_plus1
);
        fprintf(resfile, "\nResolution de l'equation de mouvement: \n");
        for (i=1; i<NI; i++)
            for (j=1; j<NJ; j++)fprintf(resfile, "vx_plus1 vy_plus1: %f %f \n",
                vx_plus1[i][j],vy_plus1[i][j]);

// 4. et 5. Correction de pression (equation de continuite)

        printf("Correction de pression\n");
        corrpression(
    NI, NJ,
    dt,
    x, y,
    vx_plus1, vy_plus1,
    vx_plus1_cp, vy_plus1_cp,
    cp_p, p_plus1_cp,
    p,
    pcl,
    omega
);
        fprintf(resfile, "\nCorrection de pression: \n");
        for (i=1; i<NI; i++)
            for (j=1; j<NJ; j++)fprintf(resfile, "cp_p vx_plus1_cp vy_plus1_cp p_plus1_cp: %f %f %f %f \n",
                cp_p[i][j], vx_plus1_cp[i][j], vy_plus1_cp[i][j], p_plus1_cp[i][j]);

// 6. Test de convergence

        printf("Test de convergence\n");
        convergence();

    // Completez ici le test de convergence si souhait�

// Mettre les valeurs finales n+1 dans les variables n pour l'it�ration suivante

         for (i=1; i<NI; i++)
            for (j=1; j<NJ; j++)
            {
                vx[i][j] = vx_plus1_cp[i][j];
                vy[i][j] = vy_plus1_cp[i][j];
                p[i][j] = p_plus1_cp[i][j];
            }


   }                                            // Fin de la boucle principale sur les iterations

    fclose(resfile);
    system("PAUSE");
    return 0;
}
