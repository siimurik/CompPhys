import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm

# 1. Parameetrite seadistamine
k_e = 8.99e9
grid_resolution = 200

# y-telg on mõlemas suunas suurendatud (-8 kuni 8)
x = np.linspace(-4, 4, grid_resolution)
y = np.linspace(-8, 8, grid_resolution)
X, Y = np.meshgrid(x, y)

# Laengute positsioonid ja väärtused
q_pos = 1e-9
pos_coord = np.array([-1.5, 0.0])

q_neg = -1e-9
neg_coord = np.array([1.5, 0.0])

# Kaugused ja tippude teravuse määramine (r_min = 0.3)
# Baaskaugused (skalaarid potentsiaali jaoks)
r_pos = np.sqrt((X - pos_coord[0])**2 + (Y - pos_coord[1])**2)
r_neg = np.sqrt((X - neg_coord[0])**2 + (Y - neg_coord[1])**2)

# Vektorite jaoks säilitame suunad (dx ja dy), enne kui r_min-iga tippe piirame
dx_pos = X - pos_coord[0]
dy_pos = Y - pos_coord[1]
dx_neg = X - neg_coord[0]
dy_neg = Y - neg_coord[1]

r_min = 0.3  
r_pos_clipped = np.clip(r_pos, r_min, None)
r_neg_clipped = np.clip(r_neg, r_min, None)

# Potentsiaali arvutamine (kasutame piiratud raadiust)
V = k_e * (q_pos / r_pos_clipped + q_neg / r_neg_clipped)

# === UUS OSA: Elektrivälja tugevuse vektorite arvutamine (E = -grad V) ===
# Positiivse laengu panus väljale (tõukab eemale)
E_pos_mag = k_e * q_pos / (r_pos_clipped**2)
Ex_pos = E_pos_mag * (dx_pos / r_pos_clipped)
Ey_pos = E_pos_mag * (dy_pos / r_pos_clipped)

# Negatiivse laengu panus väljale (tõmbab enda poole)
E_neg_mag = k_e * q_neg / (r_neg_clipped**2)
Ex_neg = E_neg_mag * (dx_neg / r_neg_clipped)
Ey_neg = E_neg_mag * (dy_neg / r_neg_clipped)

# Summeerime mõlema laengu tekitatud vektorid igas punktis
Ex = Ex_pos + Ex_neg
Ey = Ey_pos + Ey_neg

# ==================== JOONIS 1: 2D X-Y Vaade ====================
fig_2d = plt.figure(figsize=(10, 8))
ax_2d = fig_2d.add_subplot(111)

# Kasutame contourf funktsiooni sujuvaks värvikaardiks (taustapotentsiaal)
cp = ax_2d.contourf(X, Y, V, levels=50, cmap=cm.coolwarm, extend='both', alpha=0.85)
cbar_2d = fig_2d.colorbar(cp, ax=ax_2d)
cbar_2d.set_label('Elektriline potentsiaal V (Voldid)')

# --- UUS OSA: Lisame vektorvälja jõujooned (mustad nooltega jooned) ---
# density=1.2 määrab joonte tiheduse, et nad ei risustaks pilti
ax_2d.streamplot(X, Y, Ex, Ey, color='black', linewidth=0.8, 
                 density=1.2, arrowstyle='->', arrowsize=1.0)

# Laengute punktid
ax_2d.scatter(pos_coord[0], pos_coord[1], color='red', s=150, zorder=5)
ax_2d.scatter(neg_coord[0], neg_coord[1], color='blue', s=150, zorder=5)
ax_2d.text(pos_coord[0], pos_coord[1], '+', color='white', fontsize=14, ha='center', va='center', weight='bold', zorder=6)
ax_2d.text(neg_coord[0], neg_coord[1], '-', color='white', fontsize=14, ha='center', va='center', weight='bold', zorder=6)

ax_2d.set_title('Elektrivälja potentsiaali 2D X-Y pealtvaade koos jõujoontega')
ax_2d.set_xlabel('X-telg')
ax_2d.set_ylabel('Y-telg')
ax_2d.set_xlim(-4, 4)
ax_2d.set_ylim(-8, 8)
ax_2d.grid(True, linestyle=':', alpha=0.4)

# Salvestame faili
fig_2d.savefig('potentsiaal_2d_vaade.png', dpi=150, bbox_inches='tight')
plt.close(fig_2d)

# ==================== JOONIS 2: 3/4 Ruumiline Vaade ====================
fig_3d = plt.figure(figsize=(12, 9))
ax_3d = fig_3d.add_subplot(111, projection='3d')

surf = ax_3d.plot_surface(X, Y, V, cmap=cm.coolwarm, linewidth=0, antialiased=True, alpha=0.85)

# Määrame 3/4 ruumilise vaatenurga (tõus 30 kraadi, pööre -45 kraadi)
ax_3d.view_init(elev=30, azim=-45)

ax_3d.set_title('Elektrivälja potentsiaali 3/4 ruumiline vaade (3D)')
ax_3d.set_xlabel('X-telg')
ax_3d.set_ylabel('Y-telg')
ax_3d.set_zlabel('Potentsiaal V (Kõrgus)')
ax_3d.set_xlim(-4, 4)
ax_3d.set_ylim(-8, 8)

cbar_3d = fig_3d.colorbar(surf, ax=ax_3d, shrink=0.5, aspect=10)
cbar_3d.set_label('Elektriline potentsiaal (V)')

# Salvestame faili
fig_3d.savefig('potentsiaal_3d_vaade.png', dpi=150, bbox_inches='tight')
plt.close(fig_3d)

print("Mõlemad failid salvestatud töökataloogi!")

