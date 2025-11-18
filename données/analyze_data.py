import pandas as pd
import numpy as np
import glob
import os
import matplotlib.pyplot as plt

# Folder where your CSV files are
data_folder = r"C:\Users\vgarn\Documents\School App\HES\MA_CFD\week 8\OneDrive_2025-11-06\5_TP volumes finis\TP_Python\données"

# Patterns for velocity CSVs
vx_pattern = os.path.join(data_folder, "vx_plus1_cp_iter*.csv")
vy_pattern = os.path.join(data_folder, "vy_plus1_cp_iter*.csv")

# List all matching files and sort them
vx_files = sorted(glob.glob(vx_pattern))
vy_files = sorted(glob.glob(vy_pattern))

if not vx_files or not vy_files:
    raise RuntimeError("No CSV files found! Check folder and file names.")

# Load all iterations into 3D arrays: [iteration, i, j]
vx_history = []
vy_history = []

for f in vx_files:
    df = pd.read_csv(f, header=None)  # no header in your CSVs
    vx_history.append(df.values)

for f in vy_files:
    df = pd.read_csv(f, header=None)
    vy_history.append(df.values)

vx_history = np.array(vx_history)
vy_history = np.array(vy_history)

print(f"Loaded {vx_history.shape[0]} iterations, grid size {vx_history.shape[1]} x {vx_history.shape[2]}")

# Example: plot velocity convergence at a single point
i_point = 0  # first row
j_point = 0  # first column

vx_point = vx_history[:, i_point, j_point]
vy_point = vy_history[:, i_point, j_point]

plt.figure()
plt.plot(vx_point, label="vx")
plt.plot(vy_point, label="vy")
plt.xlabel("Iteration")
plt.ylabel("Velocity")
plt.title(f"Velocity convergence at point ({i_point},{j_point})")
plt.legend()
plt.show()
