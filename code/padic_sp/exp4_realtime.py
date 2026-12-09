"""Step 4: real-time Strang split-step. Mass and energy conservation.

(i) The ground state evolved in real time should only rotate its phase.
(ii) Perturbed run: ground state for G, evolved with G' = 1.3 G (sudden deepening).
     Energy drift should scale as dt^2; mass should be conserved to round-off.
"""
import numpy as np
from padic_sp import Grid, SP
from plotstyle import plt, SERIES

a, b, G, M = 2.0, 0.5, 1000.0, 1.0
g = Grid(2, 10)
s = SP(g, a, b, G)
psi_gs, _, _ = s.ground_state(np.random.default_rng(0).standard_normal(g.N) + 0j, M, 1e-4,
                              resid_tol=1e-6)
lines = []

# (i) stationarity
_, mu = s.residual(psi_gs)
T = 0.01
psi_T, _ = s.evolve(psi_gs.copy(), 1e-5, int(T / 1e-5), record_every=100)
dev = np.abs(np.abs(psi_T) - np.abs(psi_gs)).max() / np.abs(psi_gs).max()
expected_phase = np.exp(-1j * mu * T)
ph_err = np.abs(psi_T[np.argmax(np.abs(psi_gs))] / psi_gs[np.argmax(np.abs(psi_gs))] / expected_phase - 1)
lines.append(f"(i) ground state, T={T}: max change in |psi| = {dev:.1e}; "
             f"phase vs exp(-i mu T) error = {ph_err:.1e} rad out of mu*T = {abs(mu) * T:.1f} rad (dt = 1e-5)")

# (ii) perturbed run
s2 = SP(g, a, b, 1.3 * G)
T = 0.02
res = {}
for dt in [4e-5, 2e-5, 1e-5, 5e-6]:
    nsteps = int(round(T / dt))
    rec = max(1, nsteps // 400)
    psi, out = s2.evolve(psi_gs.copy(), dt, nsteps, record_every=rec)
    res[dt] = out
    E0, M0 = out[0, 2], out[0, 1]
    lines.append(f"(ii) dt={dt:.0e}: max |dE/E0| = {np.abs(out[:, 2] / E0 - 1).max():.2e}, "
                 f"max |dM/M0| = {np.abs(out[:, 1] / M0 - 1).max():.1e}")
dts = sorted(res)
errs = [np.abs(res[d][:, 2] / res[d][0, 2] - 1).max() for d in dts]
order = np.polyfit(np.log(dts), np.log(errs), 1)[0]
lines.append(f"    fitted order of energy error in dt: {order:.2f} (Strang: 2)")
txt = "\n".join(lines)
print(txt)
open("output/exp4_realtime.txt", "w").write(txt + "\n")

# central density of the finest run, to show the breathing
psi = psi_gs.copy()
c = int(np.argmax(np.abs(psi_gs) ** 2))
dt, nsteps = 5e-6, int(T / 5e-6)
ts, rc = [0.0], [np.abs(psi[c]) ** 2]
for k in range(1, nsteps // 4 + 1):
    psi, _ = s2.evolve(psi, dt, 4, record_every=10 ** 9)
    ts.append(4 * k * dt); rc.append(np.abs(psi[c]) ** 2)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.4))
for i, d in enumerate(dts[::-1]):
    o = res[d]
    ax1.semilogy(o[1:, 0], np.abs(o[1:, 2] / o[0, 2] - 1), color=SERIES[i], lw=1.2,
                 label=f"dt = {d:.0e}")
ax1.set_xlabel("t"); ax1.set_ylabel("|E(t) - E(0)| / |E(0)|")
ax1.set_title(f"Energy error, Strang split-step (order {order:.2f})")
ax1.legend()
ax2.plot(ts, np.array(rc) / rc[0], color=SERIES[0], lw=1.2)
ax2.set_xlabel("t"); ax2.set_ylabel("central density / initial")
ax2.set_title("Response to G -> 1.3 G, p = 2, n = 10")
fig.tight_layout()
fig.savefig("output/exp4_realtime.png")
