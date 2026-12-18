"""Minimal evidence (MF6 6.8.1): a horizontal K tensor rotated against the grid (ANGLE1) is represented fully only
with the XT3D option. Without it MF6 still runs, without a message, using only the directional K along each
connection (the cross terms are missing). Test: a square confined block with constant heads on the west and east
edges and a well in the centre; K11 = 10 m/d along 30 degrees from the x axis, K22 = 2 m/d. With XT3D the cone of
depression is elongated along the rotated major axis; without XT3D it is symmetric about the grid axes."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
N, DX = 21, 10.0


def run(xt3d):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nrow=N, ncol=N, delr=DX, delc=DX, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, k22=2.0, angle1=30.0, xt3doptions="XT3D" if xt3d else None)
    x = (np.arange(N) + 0.5) * DX
    # well in the centre, constant head 10 m on the west and east edges, no-flow north and south
    chd = [((0, i, 0), 10.0) for i in range(N)] + [((0, i, N - 1), 10.0) for i in range(N)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, N // 2, N // 2), -50.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    lst = (ws / "m.lst").read_text().upper()
    return flopy.utils.HeadFile(ws / "m.hds").get_data()[0], ("WARNING" in lst)


h1, w1 = run(True)
h0, w0 = run(False)
c = N // 2
print("drawdown (m) around a well of 50 m3/d, K11 = 10 m/d along 30 degrees from the x axis, K22 = 2 m/d:")
for name, (di, dj) in {"40 m along the major axis (NE of the well)": (-2, 3), "40 m across it (NW of the well)": (-3, -2),
                       "40 m east": (0, 4), "40 m north": (-4, 0)}.items():
    print(f"  {name:45s} with XT3D {10 - h1[c + di, c + dj]:.4f}   without XT3D {10 - h0[c + di, c + dj]:.4f}")
print("  largest difference between the two head fields:", round(float(np.abs(h1 - h0).max()), 4), "m; warnings:", w1, w0)
print("  with XT3D the cone is elongated along the rotated major axis (NE - SW points differ from NW - SE points);")
print("  without XT3D the field is symmetric about the grid axes: the rotation of the tensor is lost.")
print("  symmetry check |h(NE) - h(NW)| at 3 cells diagonal: with XT3D",
      round(float(abs(h1[c - 3, c + 3] - h1[c - 3, c - 3])), 4), " without", round(float(abs(h0[c - 3, c + 3] - h0[c - 3, c - 3])), 4))
