import numpy as np

# Données
Pc = 1.1353e7      # Pa
Tc = 405.4         # K
Fa = 0.256         # facteur acentrique
R = 8.314          # J/mol.K
T = 300            # K
P = 1e6            # Pa 

# Grandeurs réduites
Tr = T / Tc

# Constantes de Peng-Robinson
Ac = 0.45724 * (R*2 * Tc*2) / Pc
Bc = 0.07780 * (R * Tc) / Pc

k = 0.37464 + 1.54226 * Fa - 0.26992 * Fa**2
alpha = (1 + k * (1 - np.sqrt(Tr)))**2
aT = Ac * alpha

# Affichage
print("Ac =", Ac)
print("Bc =", Bc)
print("Tr =", Tr)
print("k =", k)
print("alpha =", alpha)
print("aT =", aT)

# Coefficients du polynôme cubique en Vm
# Vm³ + x Vm² + y Vm + z = 0
x = Bc - R * T / P
y = Ac / P - 3 * Bc**2 - 2 * Bc * R * T / P
z = Bc*3 + Bc*2 * R * T / P - Ac * Bc / P

# Résolution
Vm = np.roots([1, x, y, z])

# Garder uniquement les racines réelles et positives
Vm = Vm[np.isreal(Vm)].real
Vm = Vm[Vm > 0]

print("Volumes molaires Vm =", Vm)