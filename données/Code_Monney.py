# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 07:48:06 2023

@author: ermon
"""

import numpy as np
import matplotlib.pyplot as plt
import math

"""Definition des fonctions de calcul"""

def mvmt_x(Nj,Ni,Re,dx,dy,dt,u,v,j,i):

    U_1 = (u[j,i+1]+u[j,i])/2
    U_2 = (u[j,i]+u[j,i-1])/2
    V_1 = (v[j,i+1]+v[j,i])/2
    V_2 = (v[j-1,i+1]+v[j-1,i])/2
    Pe_1 = U_1*dx*Re
    Pe_2 = U_2*dx*Re
    Pe_3 = V_1*dy*Re
    Pe_4 = V_2*dy*Re
    alpha_1 = np.sign(U_1)*(Pe_1**2/(10 + 2*Pe_1**2))
    alpha_2 = np.sign(U_2)*(Pe_2**2/(10 + 2*Pe_2**2))
    alpha_3 = np.sign(V_1)*(Pe_3**2/(10 + 2*Pe_3**2))
    alpha_4 = np.sign(V_2) * (Pe_4**2 /(10 + 2*Pe_4**2))
 
    a_e = (dt/dx)*((alpha_1-0.5)*U_1 + (1/(Re*dx)))
    a_w = (dt/dx)*((alpha_2+0.5)*U_2 + (1/(Re*dx)))
    a_n = (dt/dy)*((alpha_3-0.5)*V_1 + (1/(Re*dy)))
    a_s = (dt/dy)*((alpha_4+0.5)*V_2 + (1/(Re*dy)))
    a_p = -(a_e+a_w+a_n+a_s)
    un[j,i] = (1+a_p)*u[j,i] + a_e*u[j,i+1] + a_w*u[j,i-1] + a_n*u[j+1,i] + a_s*u[j-1,i] + (P[j,i]-P[j,i+1])*(dt/dx)
    return un[j,i]

def mvmt_y(Nj,Ni,Re,dx,dy,dt,u,v,j,i):
 
    U_1 = (u[j+1,i]+u[j,i])/2
    U_2 = (u[j,i]+u[j-1,i])/2
    V_1 = (v[j,i]+v[j+1,i])/2
    V_2 = (v[j+1,i+1]+v[j,i+1])/2
    Pe_1 = U_1*dx*Re
    Pe_2 = U_2*dx*Re
    Pe_3 = V_1*dy*Re
    Pe_4 = V_2*dy*Re
    alpha_1 = np.sign(U_1)*(Pe_1**2/(10 + 2*Pe_1**2))
    alpha_2 = np.sign(U_2)*(Pe_2**2/(10 + 2*Pe_2**2))
    alpha_3 = np.sign(V_1)*(Pe_3**2/(10 + 2*Pe_3**2))
    alpha_4 = np.sign(V_2) * (Pe_4**2 /(10 + 2*Pe_4**2))
 
    a_e = (dt/dx)*((alpha_1-0.5)*U_1 + (1/(Re*dx)))
    a_w = (dt/dx)*((alpha_2+0.5)*U_2 + (1/(Re*dx)))
    a_n = (dt/dy)*((alpha_3-0.5)*V_1 + (1/(Re*dy)))
    a_s = (dt/dy)*((alpha_4+0.5)*V_2 + (1/(Re*dy)))
    a_p = -(a_e+a_w+a_n+a_s)
    vn[j,i] = (1+a_p)*v[j,i] + a_e*v[j,i+1] + a_w*v[j,i-1] + a_n*v[j+1,i] + a_s*v[j-1,i] + (P[j,i]-P[j+1,i])*(dt/dy)
    return vn[j,i]

def dP(Ni,Nj,un,vn,dx,dy,dt,j,i):
    delta_P[j,i] = (-(dx**2 * dy**2)/(2*dt*(dx**2+dy**2)))*((un[j,i]-un[j,i-1])/dx+(vn[j,i]-vn[j-1,i])/dy)
 
    return delta_P[j,i]

def corr(P,Pn,un,vn,delta_P,dx,dy,dt,j,i):
    for i in range(1,Ni+1):
        for j in range(1,Nj+1):
            un[j,i] = un[j,i] - (delta_P[j,i]-delta_P[j,i-1])*(dt/dx)
            vn[j,i] = vn[j,i] - (delta_P[j,i]-delta_P[j-1,i])*(dt/dy)
            Pn[j,i] = P[j,i] + delta_P[j,i]
    return u_corr,v_corr,P_corr

def d_t(u,v,Re,dx,dy): 
    dt1 = dx/max(abs(u.max()),abs(u.min()))
    dt2 = dy/max(abs(v.max()),abs(v.min()))
    dt3 = Re*0.5*(dx**2*dy**2)/(dx**2+dy**2)
    
    return min(dt1,dt2,dt3)
 
"""Definition du maillage"""
 
Ni = 40 #Nb maille x
Nj = 10 #Nb maille y
 
x_0 = 0
x_fin = 4
y_0 = 0
y_fin =1
 
x,y = np.meshgrid(np.linspace(x_0,x_fin,Ni+1),np.linspace(y_0,y_fin,Nj+1))
 
dx = ((x_fin-x_0)/(Ni))
dy = ((y_fin-y_0)/(Nj))
 
"""Paramètre physique et donnée initiale"""

H = 0.1 #[m]
u_r = 10 #[m/s]
rho = 1.2
p_atm = 1e5 
nu = 1.20e-5
 
Re = (rho*u_r*H)/nu
P_r = u_r**2*rho
 
omega = 0.75

""" Initialisation des matrice"""
 
u, v = np.meshgrid(np.zeros(Ni+2),np.zeros(Nj+2))

u[:,0] = 1
P = np.zeros(((Nj+2,Ni+2)))
delta_P = np.zeros(((Nj+2,Ni+2)))
P[:,:] = 830
Pn = P.copy()

un = u.copy()
vn = v.copy()
u_corr = u.copy()
v_corr = v.copy()
P_corr = P.copy()

""" Paramètres itérations"""

dt = dx/u_r # dt pour le 1er pas de temps 

T = 200 #[s] Temps simulation
t=0

n_it = 1000
n=0

""" Paramètres des noeud de controle de la convergence"""
 
track_node1 = (3, 35)  
track_node2 = (5, 35)
track_node3 = (7, 35)
convergence_values1 = []
convergence_values2 = []
convergence_values3 = []

"""----------Start boucle----------"""

while t<T:
    u[:,0] = 1
    u[0,:] = -u[1,:]
    u[Nj+1,:] = -u[Nj,:]
    u[:,Ni+1] = u[:,Ni] 
    v[0,:] = 0
    v[Nj+1,:] = 0
    v[:,Ni+1] = v[:,Ni]
    
    for i in range(1,Ni+1):
        for j in range(1,Nj+1):

            un[j,i] = mvmt_x(Nj, Ni, Re, dx, dy, dt, u, v,j,i)
            vn[j,i] = mvmt_y(Nj, Ni, Re, dx, dy, dt, u, v,j,i)
            delta_P[j,i] = dP(Ni, Nj, un, vn, dx, dy, dt,j,i)
            
    un[:,Ni+1] = un[:,Ni] 
    vn[:,Ni+1] = vn[:,Ni]
    un, vn, Pn = corr(P,Pn, un, vn, delta_P, dx, dy, dt,j,i)
    u = (1-omega) * un + omega * u
    v = (1-omega) * vn + omega * v
    P = (1-omega) * Pn + omega * P
 
    convergence_values1.append(un[track_node1])
    convergence_values2.append(un[track_node2])
    convergence_values3.append(un[track_node3])
    
    t=t+dt
    n+=1
    
    dt=d_t(u, v, Re, dx, dy)

"""----------End boucle----------"""

""" Paramètres plot des noeud de convergence"""

fig,ax0 = plt.subplots()
ax0.plot(range(n), convergence_values1,color='r', label=f'Node {track_node1}')
ax0.plot(range(n), convergence_values2,color='b', label=f'Node {track_node2}')
ax0.plot(range(n), convergence_values3,color='g', label=f'Node {track_node3}')
plt.title('Convergence of Node Value Across Iterations')
plt.xlabel('Iteration')
plt.ylabel('Node Value')
plt.legend()
plt.grid(True)
plt.show()

""" Paramètres plot résultats"""
 
fig,ax = plt.subplots(4)

fig.suptitle('Résultats après un temps de simulation de '+str(T)+' secondes et '+str(n)+' itérations.')

ax1 = ax[0].imshow(un*10,cmap='plasma')
ax[0].set_title('Vitesse en X')
ax[0].set_xlabel('Maille en x')
ax[0].set_ylabel('Maille en y')
cbar1 = plt.colorbar(ax1, ax=ax[0])
cbar1.set_label('vitesse [m/s]')
ax[0].scatter(track_node1[1],track_node1[0] , color='r')
ax[0].scatter(track_node2[1],track_node2[0] , color='b')
ax[0].scatter(track_node3[1],track_node3[0] , color='g')

ax2 = ax[1].imshow(vn*10,cmap='plasma')
ax[1].set_title('Vitesse en Y')
ax[1].set_xlabel('Maille en x')
ax[1].set_ylabel('Maille en y')
cbar2 = plt.colorbar(ax2, ax=ax[1])
cbar2.set_label('vitesse [m/s]')

ax3 = ax[2].imshow(delta_P*1,cmap='plasma')
ax[2].set_title('Différence de pression')
ax[2].set_xlabel('Maille en x')
ax[2].set_ylabel('Maille en y')
cbar3 = plt.colorbar(ax3, ax=ax[2])
cbar3.set_label('Pression [Pa]')

ax4 = ax[3].imshow(P*1,cmap='plasma')
ax[3].set_title('Pression')
ax[3].set_xlabel('Maille en x')
ax[3].set_ylabel('Maille en y')
cbar4 = plt.colorbar(ax4, ax=ax[3])
cbar4.set_label('Pression [Pa]')

plt.subplots_adjust(left=0.1, right=0.75, bottom=0.1, top=0.9, wspace=0, hspace=0.5)
plt.show()
