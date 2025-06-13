import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

# --- Einträge ---
g1= r"Momentum predictor step:"+ "\n" + r"$H^{n} =  -\frac{1}{\rho}\nabla p^{n} + \frac{1}{Re} \nabla^2 u^{n}$ "+ "\n" + r" where the data is stored in: " + "\n" + r" MF1: $u^{n}$, $H^{n}$ " + "\n" + r" MF2: $p^{n}$"
g2= r"$\nabla^2 p_{corr}^{n+1} = \frac{\rho}{\Delta t} \nabla \cdot u^{*}$ " + "\n" + r" solve poisson solver for p_corr" + "\n" + r" $p^{n+1} = p^{n} + p_{corr}^{n+1}$"+ "\n" + r" $\nabla p^{n+1} = f_{press}^{n+1}$" + "\n" + r"where the data is stored in:" + "\n" + r" MF1: $u^{*}$, f_{press} " + "\n" + r"  MF2: $p^{n}, $p^{n+1}, $p_{corr}$ "
p1= "$u^{n}$"
p2= r"$u^{*} = u^{n} + \Delta t * H^{n}$"
p3 = r"$u^{n+1}= u^{*} -\frac{\Delta t}{\rho} f_{press}$"
particle_entries = [p1, p2, p3]

grid_entries     = [g1, g2]

x_particle = 0.5
x_grid = 5.0
y_start = 2.5
y_gap_p = 1.2
y_gap_g = 1.8

fig, ax = plt.subplots(figsize=(10, 5))

# --- Große Blöcke ---
ax.add_patch(FancyBboxPatch((x_particle - 1, -0.2), 2, 4,
                            boxstyle="round,pad=0.05", fc="#e0f7fa", label='Particle'))

ax.add_patch(FancyBboxPatch((x_grid - 1, -0.2), 2, 4,
                            boxstyle="round,pad=0.05", fc="#ffe0b2", label='Grid'))

# Titel
ax.text(x_particle, 3.3, "Particle", fontsize=24, weight='bold', ha='center')
ax.text(x_grid,     3.3, "Grid",     fontsize=24, weight='bold', ha='center')

# Koordinaten speichern
particle_coords = []
grid_coords = []

# Particle-Zellen
for i, text in enumerate(particle_entries):
    y = y_start - i * y_gap_p
    box = FancyBboxPatch((x_particle - 0.8, y - 0.4), 1.6, 0.8,
                         boxstyle="round,pad=0.05", fc='white', ec='black')
    ax.add_patch(box)
    ax.text(x_particle, y, text, ha='center', va='center', fontsize=16)
    particle_coords.append((x_particle + 0.8, y))  # rechter Rand

# Grid-Zellen
for i, text in enumerate(grid_entries):
    y = y_start - i * y_gap_g
    box = FancyBboxPatch((x_grid - 0.8, y - 0.7), 1.6, 1.5,
                         boxstyle="round,pad=0.05", fc='white', ec='black')
    ax.add_patch(box)
    ax.text(x_grid, y, text, ha='center', va='center', fontsize=16)
    grid_coords.append((x_grid - 0.8, y))  # linker Rand

# --- Pfeile mit Beschriftung ---
# Pfeile von Particle -> Grid (links nach rechts)
arrows = [
    (0, 0, "interpolate from particles onto the grid"),
    (1, 1, "interpolate from particles onto the grid"),
]

for p_idx, g_idx, label in arrows:
    start = particle_coords[p_idx]
    end = grid_coords[g_idx]
    arrow = FancyArrowPatch(start, end,
                            connectionstyle="arc3,rad=0.05",
                            arrowstyle='-|>',
                            color='gray',
                            linewidth=2.0,
                            mutation_scale=20)
    ax.add_patch(arrow)
    offset = 0.2
    mid_x = (start[0] + end[0]) / 2
    mid_y = (start[1] + end[1]) / 2 + offset
    # Richtung des Pfeils (Vektor)
    dx = end[0] - start[0]
    dy = end[1] - start[1]

    angle =  np.degrees(np.arctan2(dy, dx)) +2.5 # Winkel in Grad

    # Normale auf den Pfeil-Vektor (für Versatz)
    length = (dx**2 + dy**2)**0.5
    norm_x = -dy / length
    norm_y = dx / length

    # Text etwas über den Pfeil platzieren
    offset = -0.15  # Abstand zum Pfeil, kannst anpassen

    ax.text(mid_x + norm_x*offset, mid_y + norm_y*offset, label,
            fontsize=14, color='black', ha='center', va='center', rotation=angle)
    #ax.text(mid_x, mid_y, label, fontsize=12, color='black', ha='center')


# Pfeile von Grid -> Particle (rechts nach links)
reverse_arrows = [
    (0, 1, "apply and interpolate forces from MF1 onto the particle"),   # Beispiel: Grid entry 1 -> Particle entry 0
    (1, 2, "apply and interpolate forces from MF1 onto the particle"), # Beispiel: Grid entry 1 -> Particle entry 2
]

for g_idx, p_idx, label in reverse_arrows:
    start = grid_coords[g_idx]
    end = particle_coords[p_idx]
    arrow = FancyArrowPatch(start, end,
                            connectionstyle="arc3,rad=-0.05",  # negativer Radius für Krümmung nach unten
                            arrowstyle='-|>',
                            color='gray',
                            linewidth=2.0,
                            mutation_scale=20)
    ax.add_patch(arrow)
    mid_x = (start[0] + end[0]) / 2
    mid_y = (start[1] + end[1]) / 2 - 0.15  # Beschriftung etwas unter dem Pfeil
    # Richtung des Pfeils (Vektor)
    dx = end[0] - start[0]
    dy = end[1] - start[1]

    angle =  np.degrees(np.arctan2(dy, dx)) + 180.0 -5.0# Winkel in Grad

    # Normale auf den Pfeil-Vektor (für Versatz)
    length = (dx**2 + dy**2)**0.5
    norm_x = -dy / length
    norm_y = dx / length

    # Text etwas über den Pfeil platzieren
    offset = -0.2  # Abstand zum Pfeil, kannst anpassen

    ax.text(mid_x + norm_x*offset, mid_y + norm_y*offset, label,
            fontsize=14, color='black', ha='center', va='center', rotation=angle)
    #ax.text(mid_x, mid_y, label, fontsize=9, color='black', ha='center')
# --- Layout ---
ax.set_xlim(-0.5, 7)
ax.set_ylim(-1, 4)
ax.axis('off')
ax.set_aspect('auto')  # falls aspect ratio stört

plt.tight_layout()
plt.savefig("particle_grid_arrows.png", dpi=300)
plt.show()