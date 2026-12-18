"""Evidence model for the two TVS traps of HSS04 (MF6 6.8.1).

One closed cell (10 x 10 m in plan, 10 m thick, no boundary package, so no water can enter or leave), transient,
3 stress periods of 1 day with one step each. TVS changes a storage property at the start of period 2.

Part A (is the change applied at all?): the STO file has a PERIOD block for period 1 only (TRANSIENT, which stays
in force for the later periods), or one PERIOD block for every period.
Part B (what does the change do to the head?): each case is run with the TVS default and with
DISABLE_STORAGE_CHANGE_INTEGRATION (STO PERIOD block in every period).

Run:  python ev_tvs_integration.py     -> writes ev_tvs_integration.txt
"""
import sys
from pathlib import Path
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent
c = (0, 0, 0)


def run(name, bot, h0, iconvert, ss, sy, change, disable, sto_blocks=(0, 1, 2)):
    ws = scratch("HSS04", f"ev_tvs_{name}_{'off' if disable else 'on'}")
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0)] * 3)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         rcloserecord=1e-10, outer_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=bot + 10.0, botm=bot)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=iconvert, k=1.0)
    sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=ss, sy=sy, transient={k: True for k in sto_blocks})
    flopy.mf6.ModflowUtltvs(sto, disable_storage_change_integration=disable, print_input=True, perioddata={1: change})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="ev.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "ev.hds").get_alldata()[:, 0, 0, 0]
    nset = (ws / "ev.lst").read_text().count("TVS package: Setting")
    clean_binaries(ws)
    return [float(v) for v in h] + [nset]


out = ["TVS evidence, MF6 6.8.1. One closed cell, 10 m thick (bottom at 'bot'), no flow in or out.",
       "Heads at the end of period 1 (before), period 2 (the property changed at its start) and period 3.", "",
       "Part A. Convertible cell with a water table at 6 m; TVS: SY 0.02 -> 0.10 at the start of period 2.",
       "The STO file has its own PERIOD block (TRANSIENT) ..."]
a1 = run("A_sto_block_p1_only", 0.0, 6.0, 1, 1e-5, 0.02, [[c, "SY", 0.10]], False, sto_blocks=(0,))
a2 = run("A_sto_block_every_period", 0.0, 6.0, 1, 1e-5, 0.02, [[c, "SY", 0.10]], False, sto_blocks=(0, 1, 2))
out += [f"    ... for period 1 only : heads {a1[0]:.4f}  {a1[1]:.4f}  {a1[2]:.4f}   'TVS package: Setting' lines in the listing: {a1[3]}",
        f"    ... for every period  : heads {a2[0]:.4f}  {a2[1]:.4f}  {a2[2]:.4f}   'TVS package: Setting' lines in the listing: {a2[3]}",
        "  Reading: MF6 6.8.1 reads the TVS data of a stress period only when the STO file itself has a PERIOD block",
        "  for that period (gwf-sto.f90, sto_rp: 'if (this%iper /= kper) return' comes before 'call this%tvs%rp()').",
        "  With the usual single 'BEGIN PERIOD 1 / TRANSIENT' block every later TVS change is skipped without any",
        "  message: the run ends normally and the storage properties never change. (TVK has no such condition.)",
        "", "Part B. STO PERIOD block in every period."]
assert a1[3] == 0 and abs(a1[1] - 6.0) < 1e-9 and a2[3] >= 1 and abs(a2[1] - 1.2) < 0.01
R = {}
cases = [
    ("1_convertible_watertable_SY", 0.0, 6.0, 1, 1e-5, 0.02, [[c, "SY", 0.10]],
     "convertible cell with a water table (head 6 m, 4 m unsaturated); SY 0.02 -> 0.10"),
    ("2_convertible_fullysaturated_SY", 0.0, 50.0, 1, 1e-5, 0.02, [[c, "SY", 0.10]],
     "convertible cell, head 50 m (40 m above its top); SY 0.02 -> 0.10"),
    ("3_convertible_fullysaturated_SS", 0.0, 205.0, 1, 1e-5, 0.02, [[c, "SS", 1e-4]],
     "convertible cell, head 205 m; SS 1e-5 -> 1e-4"),
    ("4_confined_SS_datum0", 0.0, 50.0, 0, 1e-5, 0.02, [[c, "SS", 1e-4]],
     "non-convertible cell (ICONVERT 0), bottom at 0 m, head 50 m; SS 1e-5 -> 1e-4"),
    ("5_confined_SS_datum1000", 1000.0, 1050.0, 0, 1e-5, 0.02, [[c, "SS", 1e-4]],
     "the same cell and the same pressure, all elevations 1000 m higher; SS 1e-5 -> 1e-4"),
]
for name, bot, h0, ic, ss, sy, change, desc in cases:
    on = run(name, bot, h0, ic, ss, sy, change, False)
    off = run(name, bot, h0, ic, ss, sy, change, True)
    R[name] = (on, off)
    out.append(f"{name}: {desc}")
    out.append(f"    default (integration on) : {on[0]:.4f}  {on[1]:.4f}  {on[2]:.4f}")
    out.append(f"    integration disabled     : {off[0]:.4f}  {off[1]:.4f}  {off[2]:.4f}")

# hand values: the stored volume per unit area is  SY*dz*SF + SS*dz*SF*(h - bot - dz*SF/2)
def stored(h, ss, sy, dz=10.0):
    sf = min(max(h / dz, 0.0), 1.0)
    return sy * dz * sf + ss * dz * sf * (h - dz * sf / 2)

v1 = stored(6.0, 1e-5, 0.02)
v2 = stored(50.0, 1e-5, 0.02)
out += ["",
        "Reading:",
        " With the default the volume of water stored in the cell is kept and the head follows:",
        f"  1: stored volume 0.02 x 6 m = {v1:.5f} m; with SY 0.10 that is a saturated thickness of {v1 / 0.10:.3f} m:",
        "     the water table falls from 6 m to 1.2 m although no water leaves. Disabled: the head stays at 6 m, so the",
        "     cell now holds 0.10 x 6 = 0.6 m of drainable water: five times the water that was there.",
        f"  2: a cell that was full (0.02 x 10 m + compressible part = {v2:.5f} m) becomes about one fifth saturated:",
        "     the head falls from 50 m to about 2 m. Disabled: the head stays at 50 m.",
        "  3: SS x (head above the centre of the saturated part) is kept: (205 - 5) x 1e-5 = (h - 5) x 1e-4 -> h = 25 m.",
        "  4, 5: in a non-convertible cell SS x head is kept, with the head counted from the elevation datum:",
        "     50 m -> 5.0 m with the datum at the cell bottom, but 1050 m -> 105 m (895 m below the cell) when the same",
        "     cell sits 1000 m higher. The result depends on the datum; only convertible cells (cases 1 to 3) behave",
        "     physically.",
        " With DISABLE_STORAGE_CHANGE_INTEGRATION (and equally when a run is stopped and restarted from its heads with",
        " new storage values) the head is kept instead and the stored volume jumps.",
        ]
assert abs(R["1_convertible_watertable_SY"][0][1] - 1.2) < 0.01 and abs(R["1_convertible_watertable_SY"][1][1] - 6.0) < 1e-6
assert abs(R["2_convertible_fullysaturated_SY"][0][1] - 2.0) < 0.1 and abs(R["2_convertible_fullysaturated_SY"][1][1] - 50) < 1e-6
assert abs(R["3_convertible_fullysaturated_SS"][0][1] - 25.0) < 0.01
assert abs(R["4_confined_SS_datum0"][0][1] - 5.0) < 0.01 and abs(R["5_confined_SS_datum1000"][0][1] - 105.0) < 0.01
(HERE / "ev_tvs_integration.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))
