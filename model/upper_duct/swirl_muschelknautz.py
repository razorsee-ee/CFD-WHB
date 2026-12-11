"""Tangential velocity at the vortex finder radius of cyclone 1, Muschelknautz model
(Hoffmann & Stein, Gas Cyclones and Swirl Tubes, ch. 6), gas only vs. with solids loading.
Gas per cyclone: half of the WHB gas; 750 C, 1.12 bar. Inputs marked EST in PLAN.md."""
import math
R, RX = 2.5, 1.10                       # body, vortex finder inner radius (ID 2200, bare pipe)
import os
b, H_IN = 1.38, float(os.environ.get("H_IN", 56.079 - 51.98))   # inlet width at the edge; height HC 4.10, RC 3.485
MDOT = 89.16 / 2                         # kg/s gas per cyclone
RHO = 0.366                               # kg/m3 at 756 C, 1.12 bar (bypass thread 11.12)
Q = MDOT / RHO
v_in = Q / (b * H_IN)
xi = b / R
# wall friction area: roof annulus, cylinder, cone, vortex finder outside
A_R = (math.pi * (R**2 - 1.105**2) + 2 * math.pi * R * (56.079 - 49.545)
       + math.pi * (R + 0.5) * math.hypot(2.0, 7.464) + 2 * math.pi * 1.105 * (56.079 - 53.525))
def alpha(c0):
    return (1 / xi) * (1 - math.sqrt(1 + 4 * ((xi / 2)**2 - xi / 2)
                                     * math.sqrt(1 - (1 - xi**2) * (2 * xi - xi**2) / (1 + c0))))
def vtheta(c0):
    a = alpha(c0)
    vw = v_in * (R - b / 2) / (a * R)
    f = 0.005 * (1 + 3 * math.sqrt(c0))  # Muschelknautz wall friction with solids loading
    return vw, f, vw * (R / RX) / (1 + f * A_R * vw * math.sqrt(R / RX) / (2 * Q))
vx = Q / (math.pi * RX**2)
print(f"Q {Q:.1f} m3/s per cyclone, v_in {v_in:.1f} m/s, v_x (axial in VF) {vx:.1f} m/s, A_R {A_R:.0f} m2")
for tph in (0, 300, 600, 900):          # solids per cyclone (user 11.12: 600 t/h each)
    c0 = tph / 3.6 / MDOT if tph else 0.0
    vw, f, vt = vtheta(c0)
    print(f"solids {tph:5d} t/h per cyclone  c0 {c0:4.2f} kg/kg  v_wall {vw:5.1f}  f {f:.4f}  "
          f"v_theta(Rx) {vt:5.1f} m/s  swirl v_theta/v_x {vt/vx:4.2f}")
