"""Post-run checks for a MODFLOW 6 GWF model with a CSUB package. Exit code 1 if any check FAILs.
[SKIP] = not checked (an output file is missing; the line says what to add), [WARN] = worth a look;
neither makes the exit code 1.

Usage:
  python check_csub.py WS [--gwf gwf] [--csub PNAME] [--tol 1] [--max-strain 0.05]
                          [--stress-path [--path-tol 2]]
                          [--terzaghi KV SSV B RNB DH [--icsub N] [--u-tol 0.02]]

Needs the CSUB options compaction_filerecord (and, for check 4, compaction_interbed_filerecord and
compaction_coarse_filerecord), save_flows, OC saverecord HEAD ALL + BUDGET ALL and printrecord BUDGET ALL
(all as in reference/csub_template.py). DIS grids only.

Checks (always):
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not)
  2. worst PERCENT DISCREPANCY <= --tol over the model-level VOLUME BUDGET tables (SKIP without them)
  3. compaction output saved (compaction_filerecord); SKIP of checks 3-6 if missing
  4. total compaction = interbed + coarse-grained compaction, every cell and saved time (needs the
     interbed and coarse files, else SKIP); z-displacement of the top layer = column sum of compaction
  5. budget vs compaction: cumulative CSUB-CGELASTIC + CSUB-ELASTIC + CSUB-INELASTIC volume from the
     GWF budget file = sum(cell area x compaction) at the last saved time (water compressibility,
     CSUB-WATERCOMP, is storage but not compaction)
  6. strain: compaction / cell thickness <= --max-strain (default 0.05; 0.01 gives a WARN): catches
     Cc typed as Ss, Ss typed per cell instead of per m, feet vs m (details.md P3, P4)
  7. input consistency: HEAD_BASED + COMPRESSION_INDICES (FAIL, P3); interbeds in CHD cells (FAIL, no
     compaction is simulated there, P13); WARN for: transient first period (P16), water-table cells with
     compaction in CONVERTIBLE cells (sign reversed, P12; confined cells are fine), pcs0 offset > 0.5 sigma'0 (looks
     absolute, P1); FAIL for a positive pcs0 under HEAD_BASED (a no-op = normally consolidated: the sign of an
     overconsolidation slipped, P1); WARN for
     specified pcs below the initial effective stress (P1), nonzero relative h0 (P10), ndelaycells < 11
     or a first time step with Tv > 0.05 (P11), flopy default cg_ske_cr 1e-5 / cg_theta 0.2 (P7),
     default SI gammaw/beta with non-metre length units (P15), delay beds that barely drain (kv units, P15)

Analytical options:
  --stress-path   recompute coarse-grained and no-delay interbed compaction from the simulated heads:
                  geostatic stress from sgm/sgs/sig0 and the heads (stresses at the cell bottom, Ss
                  scaled at the cell centre as MF6 does), elastic/inelastic switch at the
                  preconsolidation stress (pcs0 offset or absolute), HEAD_BASED: Ss x b x dh;
                  effective stress: Ss0 x sigma'0 x b x ln(sigma'/sigma'0) (COMPRESSION_INDICES:
                  b C/(1+e0) log10). Confined cells only (head >= top); cells with delay beds are left
                  out of the interbed comparison. PASS if max |MF6 - hand| <= --path-tol % of the
                  largest hand value. (verified template: coarse 0.46 %, nodelay 0.23 %/0.23 %,
                  subsidence 1.29 %/0.56 % (coarse/interbeds); shallow cell sigma' 15 -> 20 m in ONE
                  step: 13.1 % -> FAIL, the implicit end-of-step Ss of P2)
  --terzaghi KV SSV B RNB DH
                  delay interbed --icsub N (1-based, default the first delay bed) vs Terzaghi 1D
                  consolidation, doubly drained: H = B/2, cv = KV/SSV, U(t) = compaction/(RNB B SSV DH),
                  t from the start of the step in which the cell head first moves. PASS if RMSE(U) <=
                  --u-tol and the final U is within --u-tol of Terzaghi. Uses the interbed-compaction obs
                  of N if the CSUB obs file has one, else the interbed file (only bed in its cell).
                  (verified template: RMSE 0.0064; ndelaycells 3: 0.0785 -> FAIL; B as the total thickness
                  of 20 m instead of one 4 m bed: 0.487 -> FAIL; kv in m/s: 0.657 -> FAIL)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

NOVAL = 1e29
LOG10E = 0.434294481903252


def model_budgets(lst: str):
    """(rate TOTAL IN, rate IN - OUT, rate PERCENT DISCREPANCY) of every model-level VOLUME BUDGET table."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        dif = re.findall(r"IN - OUT =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc and dif:
            out.append((abs(float(tin[-1])), abs(float(dif[-1])), float(pdc[-1])))
    return out


def terzaghi_u(tv):
    """Average degree of consolidation, doubly drained layer, step load (Tv = cv t / H^2)."""
    tv = np.atleast_1d(np.asarray(tv, float))
    u = np.ones_like(tv)
    for m in range(400):
        mm = np.pi * (2 * m + 1) / 2
        u -= 2.0 / mm**2 * np.exp(-mm * mm * np.maximum(tv, 0.0))
    return np.where(tv <= 0, 0.0, u)


def opt(pkg, name):
    try:
        v = getattr(pkg, name).get_data()
    except Exception:
        return None
    return v


def arr(pkg, name, shape, default):
    try:
        a = getattr(pkg, name).array
    except Exception:
        a = None
    if a is None:
        return np.full(shape, float(default))
    return np.asarray(a, float).reshape(shape)


def fileout(pkg, name):
    v = opt(pkg, name)
    if v is None or len(v) == 0:
        return None
    return str(v[0][0])


def binfile(ws: Path, fname, text):
    f = flopy.utils.HeadFile(str(ws / fname), text=text, precision="double")
    return np.array(f.get_times()), f.get_alldata()


def obs_columns(ws: Path, csub_file: Path):
    """{(obstype, id-tuple 1-based): (csv path, column)} from the CSUB OBS6 file."""
    out = {}
    txt = csub_file.read_text(errors="replace")
    m = re.search(r"^\s*OBS6\s+FILEIN\s+(\S+)", txt, flags=re.M | re.I)
    if not m:
        return out
    of = ws / m.group(1).strip("'\"")
    if not of.exists():
        return out
    csv = None
    for line in of.read_text(errors="replace").splitlines():
        s = re.split(r"[#!]", line, 1)[0].strip()
        if not s:
            continue
        mm = re.match(r"BEGIN\s+CONTINUOUS\s+FILEOUT\s+(\S+)", s, flags=re.I)
        if mm:
            csv = ws / mm.group(1).strip("'\"")
            continue
        if s.upper().startswith("END") or csv is None:
            continue
        tok = s.split()
        if len(tok) >= 3:
            try:
                ids = tuple(int(t) for t in tok[2:])
            except ValueError:
                continue
            out[(tok[1].lower(), ids)] = (csv, tok[0].upper())
    return out


class Stress:
    """Geostatic / effective stress as MF6 CSUB computes it (m of water), DIS grids."""

    def __init__(self, top, botm, sgm, sgs, sig0):
        self.bot = botm
        self.top = np.concatenate([top[None], botm[:-1]], axis=0)
        self.thk = self.top - self.bot
        self.sgm, self.sgs, self.sig0 = sgm, sgs, sig0

    def __call__(self, h):
        sat = np.clip(h - self.bot, 0.0, self.thk)
        layer = self.sgm * (self.thk - sat) + self.sgs * sat + self.sig0
        gs_bot = np.cumsum(layer, axis=0)
        es_bot = gs_bot - np.maximum(h - self.bot, 0.0)
        es_c = es_bot - (sat / 2.0) * (self.sgs - 1.0)           # centre of the saturated part
        return gs_bot, es_bot, es_c


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--csub", default=None, help="CSUB package name (default: the first CSUB package)")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--max-strain", type=float, default=0.05)
    ap.add_argument("--stress-path", action="store_true")
    ap.add_argument("--path-tol", type=float, default=2.0, help="percent of the largest hand compaction")
    ap.add_argument("--terzaghi", nargs=5, type=float, metavar=("KV", "SSV", "B", "RNB", "DH"))
    ap.add_argument("--icsub", type=int, default=None, help="1-based interbed number for --terzaghi")
    ap.add_argument("--u-tol", type=float, default=0.02)
    a = ap.parse_args()
    ws = a.ws
    res: list[tuple[str, str, str]] = []           # (status, name, info)

    def add(ok, name, info=""):
        res.append(("PASS" if ok else "FAIL", name, info))

    def warn(name, info=""):
        res.append(("WARN", name, info))

    sim_lst = (ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        if "CONVERGENCE FAILURE" in sim_lst.upper() or "convergence failure" in sim_lst:
            print("  (CSUB convergence failure: outer_dvclose >= 1e-6 with delay beds, kv in m/d, h0 offsets; P17)")
        return 1
    add(True, "normal termination")

    lst = (ws / f"{a.gwf}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        # a step with ~no flow (full recovery) prints ~200 %: judge IN - OUT against max(step flow, 1e-3 x the
        # run's flow) instead (details.md, notes). v2.6.3: the run's flow is the larger of the peak printed table
        # and the mean flow of the cumulative column (mf6_read.lst_balance): with only a steady step at rest and
        # one late step printed, the printed peak alone was ~0 (7e7 % on 2.9e-14 m3/d, a closed cumulative budget)
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
        import mf6_read as R
        b = R.lst_balance(ws / f"{a.gwf}.lst", kinds=("VOLUME",))
        if b is not None:
            worst, raw = max(b["worst"], abs(b["cum_pct"])), b["worst_raw"]
            add(worst <= a.tol, f"model budget |%diff| <= {a.tol}",
                f"max={worst:.3g}% over {b['n']} steps (printed max {raw:.3g}%, cumulative {b['cum_pct']:.3g}%; steps "
                "with ~no flow judged against 1e-3 of the run's peak or mean flow)")
        else:
            big = max(t for t, _, _ in steps)
            eff = [100 * d / max(t, 1e-3 * big, 1e-30) for t, d, _ in steps]
            worst = max(eff)
            raw = max(abs(p) for _, _, p in steps)
            add(worst <= a.tol, f"model budget |%diff| <= {a.tol}",
                f"max={worst:.3g}% over {len(steps)} steps (printed max {raw:.3g}%, steps with ~no flow judged "
                "against 1e-3 of the peak inflow)")
    else:
        res.append(("SKIP", f"model budget |%diff| <= {a.tol}", "no VOLUME BUDGET in .lst (add printrecord BUDGET ALL "
                    "to OC to check it)"))

    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["dis", "tdis", "csub", "chd", "ic", "sto"],
                                      verbosity_level=0)
    gwf = sim.get_model(a.gwf)
    if gwf.modelgrid.grid_type != "structured":
        print("[SKIP] check_csub.py reads DIS grids only")
        return 0
    cs = [p for p in gwf.packagelist if p.package_type == "csub"]
    if not cs:
        print("[FAIL] no CSUB package in the model")
        return 1
    csub = next((p for p in cs if p.package_name.lower() == (a.csub or "").lower()), cs[0])
    mg = gwf.modelgrid
    nlay, nrow, ncol = mg.shape
    shape = (nlay, nrow, ncol)
    top = np.asarray(mg.top, float)
    botm = np.asarray(mg.botm, float)
    area = np.outer(mg.delc, mg.delr)
    idomain = np.ones(shape, int) if mg.idomain is None else np.asarray(mg.idomain).reshape(shape)
    act = idomain > 0

    hb = bool(opt(csub, "head_based"))
    ci = bool(opt(csub, "compression_indices"))
    cfrac = bool(opt(csub, "cell_fraction"))
    spec_all = bool(opt(csub, "specified_initial_interbed_state"))
    spec_pcs = spec_all or bool(opt(csub, "specified_initial_preconsolidation_stress"))
    spec_dh = spec_all or bool(opt(csub, "specified_initial_delay_head"))
    ndc = opt(csub, "ndelaycells") or 19
    gammaw = opt(csub, "gammaw")
    beta = opt(csub, "beta")
    cg = arr(csub, "cg_ske_cr", shape, 1e-5)
    cgt = arr(csub, "cg_theta", shape, 0.2)
    sgm = arr(csub, "sgm", shape, 1.7)
    sgs = arr(csub, "sgs", shape, 2.0)
    pk = csub.packagedata.get_data()
    nib = 0 if pk is None else len(pk)
    tdis = sim.tdis
    per = tdis.perioddata.get_data()
    sto = gwf.get_package("sto")
    steady0 = True                                   # MF6 default without a STO period block
    if sto is not None:
        m = re.search(r"BEGIN\s+PERIOD\s+1\b(.*?)END\s+PERIOD", (ws / sto.filename).read_text(errors="replace"),
                      flags=re.S | re.I)
        steady0 = not (m and re.search(r"^\s*TRANSIENT", m.group(1), flags=re.M | re.I))
    thk = np.concatenate([top[None], botm[:-1]], axis=0) - botm

    # ---------------------------------------------------------------- sig0 (period 1; carried over)
    sig0 = np.zeros(shape)
    spd = opt(csub, "stress_period_data")
    sig_periods = sorted(spd) if isinstance(spd, dict) else []
    if sig_periods:
        first = spd[sig_periods[0]]
        if first is not None:
            for r in first:
                sig0[tuple(int(v) for v in r["cellid"])] += float(r["sig0"])
        if len(sig_periods) > 1:
            warn("sig0 changes between periods", "--stress-path uses the first sig0 block only")

    # ---------------------------------------------------------------- outputs
    fn_c = fileout(csub, "compaction_filerecord")
    comp = tc = ci_ = cg_ = None
    if fn_c is None:
        res.append(("SKIP", "compaction output saved", "CSUB has no compaction_filerecord: compaction, budget-vs-"
                    "compaction and strain are not checked; add compaction_filerecord (and interbed/coarse/"
                    "zdisplacement) to CSUB"))
    else:
        add(True, "compaction output saved", fn_c)
        tc, comp = binfile(ws, fn_c, "CSUB-COMPACTION")
        fn_i, fn_g = fileout(csub, "compaction_interbed_filerecord"), fileout(csub, "compaction_coarse_filerecord")
        fn_z = fileout(csub, "zdisplacement_filerecord")
        if fn_i and fn_g:
            _, ci_ = binfile(ws, fn_i, "CSUB-INTERBED")
            _, cg_ = binfile(ws, fn_g, "CSUB-COARSE")
            d = np.abs(comp - ci_ - cg_)
            scale = max(float(np.abs(comp).max()), 1e-12)
            add(float(d.max()) <= 1e-6 * scale + 1e-12, "compaction = interbed + coarse-grained",
                f"max |diff| {float(d.max()):.2e} m (max compaction {scale:.4g} m)")
        else:
            ci_ = cg_ = None
            res.append(("SKIP", "compaction = interbed + coarse-grained", "not checked: add "
                        "compaction_interbed_filerecord and compaction_coarse_filerecord"))
        if fn_z:
            _, zd = binfile(ws, fn_z, "CSUB-ZDISPLACE")
            colsum = np.where(act[None], comp, 0.0).sum(axis=1)
            d = float(np.abs(zd[:, 0] - colsum).max())
            add(d <= 1e-6 * max(float(np.abs(colsum).max()), 1e-12) + 1e-12,
                "z-displacement of layer 1 = column sum of compaction (land subsidence)", f"max |diff| {d:.2e} m")
            subs = zd[-1, 0]
            i, j = np.unravel_index(int(np.argmax(np.abs(subs))), subs.shape)
            print(f"  land subsidence (z-displacement layer 1), last saved time t={tc[-1]:.4g}: max {subs[i, j]:.5g} m "
                  f"at (row {i + 1}, col {j + 1}); max over time {float(np.abs(zd[:, 0]).max()):.5g} m")

        # ---------------------------------------------------------------- budget vs compaction
        gcp = ws / f"{a.gwf}.cbc"
        cbc = flopy.utils.CellBudgetFile(str(gcp), precision="double") if gcp.exists() and gcp.stat().st_size else None
        names = [n.decode().strip() for n in cbc.get_unique_record_names()] if cbc is not None else []
        bt = np.array(cbc.get_times()) if cbc is not None else np.array([])
        dts = np.diff(np.concatenate([[0.0], bt]))

        def qsum(dd):
            if getattr(dd, "dtype", None) is not None and dd.dtype.names:
                return float(dd["q"].sum())
            return float(np.sum(dd))

        vol = {}
        for n in ("CSUB-CGELASTIC", "CSUB-ELASTIC", "CSUB-INELASTIC", "CSUB-WATERCOMP"):
            if n in names:
                vol[n] = sum(qsum(dd) * dt for dd, dt in zip(cbc.get_data(text=n), dts))
        if vol and len(bt) == len(tc):
            skel = sum(v for k, v in vol.items() if k != "CSUB-WATERCOMP")
            cvol = float((np.where(act, comp[-1], 0.0) * area[None]).sum())
            err = abs(skel - cvol) / max(abs(cvol), abs(skel), 1e-12)
            add(err <= 1e-4 or abs(skel - cvol) < 1e-9, "budget skeletal storage volume = compacted volume",
                f"CSUB budget {skel:.6g} m3 vs sum(area x compaction) {cvol:.6g} m3 (rel {err:.1e}); "
                f"water compressibility {vol.get('CSUB-WATERCOMP', 0.0):.4g} m3 (not compaction)")
        else:
            res.append(("SKIP", "budget skeletal storage volume = compacted volume",
                        "not checked: needs save_flows and OC BUDGET ALL with the same saved times as the compaction "
                        "file"))

        # ---------------------------------------------------------------- strain
        strain = np.where(act[None], comp, 0.0) / np.maximum(thk, 1e-12)[None]
        smax = float(np.abs(strain).max())
        k = np.unravel_index(int(np.argmax(np.abs(strain))), strain.shape)
        info = f"max |compaction|/cell thickness = {smax:.3g} at (lay {k[1] + 1}, row {k[2] + 1}, col {k[3] + 1}), t={tc[k[0]]:.4g}"
        if smax > a.max_strain:
            add(False, f"strain <= {a.max_strain}", info + " -> Cc typed as Ss, Ss in wrong units? (P3, P15)")
        elif smax > 0.01:
            warn("strain > 1 %", info)
        else:
            add(True, f"strain <= {a.max_strain}", info)

    # ---------------------------------------------------------------- input consistency
    if hb and ci:
        add(False, "HEAD_BASED with COMPRESSION_INDICES", "runs without an error but Ss is wrong (28x, P3): drop one")
    chd_cells = set()
    for p in gwf.packagelist:
        if p.package_type == "chd":
            d_ = p.stress_period_data.get_data()
            for recs in (d_ or {}).values():
                if recs is not None:
                    chd_cells |= {tuple(int(v) for v in r["cellid"]) for r in recs}
    ib_cells = [tuple(int(v) for v in r["cellid"]) for r in pk] if nib else []
    in_chd = [c for c in ib_cells if c in chd_cells]
    add(not in_chd, "no interbeds in CHD cells",
        f"{len(in_chd)} interbeds in CHD cells get NO compaction (P13), e.g. {in_chd[:3]}" if in_chd else "")
    ncc = sum(1 for c in chd_cells if cg[c] > 0)
    if ncc:
        print(f"  note: {ncc} CHD cells with cg_ske_cr > 0: MF6 simulates no compaction there (P13)")
    if not steady0:
        warn("first stress period is transient", "initial stresses come from strt; strt off equilibrium "
             "compacts/swells at step 1 (P16): start with a steady period")
    if np.allclose(cg, 1e-5) and np.allclose(cgt, 0.2):
        warn("cg_ske_cr = 1e-5 and cg_theta = 0.2 everywhere", "flopy defaults: state the values or set them (P7)")
    lu = (opt(gwf.get_package("dis"), "length_units") or "").upper()
    if lu in ("FEET", "CENTIMETERS") and gammaw is not None and abs(float(gammaw) - 9806.65) < 1e-6:
        warn("gammaw/beta in SI with length units " + lu, "water compressibility 3.28x too large in feet (P15)")

    # ---------------------------------------------------------------- heads and stresses
    hf = flopy.utils.HeadFile(str(ws / f"{a.gwf}.hds"))
    th = np.array(hf.get_times())
    H = hf.get_alldata()
    if steady0:
        h_init = H[0]
    else:
        h_init = np.broadcast_to(np.asarray(gwf.ic.strt.array, float).reshape(shape), shape) \
            if gwf.get_package("ic") is not None else H[0]
    stress = Stress(top, botm, sgm, sgs, sig0)
    gs0, esb0, esc0 = stress(h_init)
    comp_chd = sorted(c for c in chd_cells if cg[c] > 0 or c in ib_cells)
    if comp_chd:
        idx = tuple(np.array(comp_chd).T)
        dh_chd = float(np.abs(H[(slice(None),) + idx] - h_init[idx]).max())
        dh_all = float(np.abs(H - h_init[None]).max())
        if dh_chd > 0.01 * max(dh_all, 1e-12) and dh_chd > 1e-6:
            warn("CHD heads change during the run", f"up to {dh_chd:.4g} m, but CHD cells get no compaction (P13): "
                 "impose the head change on a neighbour cell or report the missing compaction")
    wtc = (H < np.concatenate([top[None], botm[:-1]], axis=0)[None] - 1e-9) & act[None]
    wt_any = wtc.any(axis=0)
    # only CONVERTIBLE cells (STO iconvert != 0) reverse the sign: a confined cell with head < top compacts
    # with the right sign (P12: +5.09e-3 m confined vs -6.01e-3 m convertible, same head drop)
    try:
        iconv = np.asarray(sto.iconvert.array).reshape(shape) != 0 if sto is not None else np.zeros(shape, bool)
    except Exception:          # noqa: BLE001  unreadable iconvert: assume convertible (the old behaviour)
        iconv = np.ones(shape, bool)
    if (wt_any & iconv).any() and comp is not None:
        moving = np.abs(comp).max(axis=0) > 1e-9
        n = int((wt_any & iconv & moving).sum())
        if n:
            warn("water-table cells with compaction", f"{n} convertible cells have head < top: MF6 reverses the sign "
                 "of their compaction (falling water table -> expansion, P12); keep compressible units below the "
                 "water table")

    ib = []
    if nib:
        for r in pk:
            c = tuple(int(v) for v in r["cellid"])
            b = float(r["thick_frac"]) * (thk[c] if cfrac else 1.0)
            ib.append(dict(n=int(r["icsubno"]) + 1, cell=c, delay=str(r["cdelay"]).lower() == "delay",
                           pcs0=float(r["pcs0"]), b=b, rnb=float(r["rnb"]), ssv=float(r["ssv_cc"]),
                           sse=float(r["sse_cr"]), theta=float(r["theta"]), kv=float(r["kv"]), h0=float(r["h0"])))
        # pcs0 / h0 sanity
        rel_big = [x for x in ib if not hb and not spec_pcs and x["pcs0"] > 0.5 * esc0[x["cell"]]]
        if rel_big:
            warn("pcs0 offsets above half the initial effective stress",
                 f"{len(rel_big)} interbeds (e.g. {rel_big[0]['pcs0']:.4g} vs sigma'0 {esc0[rel_big[0]['cell']]:.4g} m at "
                 "the cell centre): "
                 "pcs0 is an OFFSET unless SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS; an absolute value typed here "
                 "keeps the bed elastic (P1)")
        pos_hb = [x for x in ib if hb and not spec_pcs and x["pcs0"] > 0]
        # under HEAD_BASED a positive head offset is a no-op (identical to 0 to 10 digits: normally consolidated),
        # so a nonzero value can only be the overconsolidation with the wrong sign (P1; bench3 MSP02: +21 %/+104 %)
        add(not pos_hb, "no positive pcs0 under HEAD_BASED",
            f"{len(pos_hb)} interbeds have pcs0 > 0 (e.g. {pos_hb[0]['pcs0']:+.4g}): under HEAD_BASED that is a no-op "
            "(= 0, normally consolidated); overconsolidated by X m is pcs0 = -X (P1). Write 0 if normally "
            "consolidated is meant" if pos_hb else "")
        low = [x for x in ib if spec_pcs and not hb and x["pcs0"] < esb0[x["cell"]] - 1e-6]
        if low:
            warn("absolute pcs0 below the initial effective stress", f"{len(low)} interbeds (e.g. "
                 f"{low[0]['pcs0']:.4g} < {esb0[low[0]['cell']]:.4g} m at the cell bottom): MF6 raises it silently "
                 "(normally consolidated, P1)")
        d_ib = [x for x in ib if x["delay"]]
        if d_ib:
            h0s = [x for x in d_ib if not spec_dh and abs(x["h0"]) > 1e-9]
            if h0s:
                warn("delay-bed h0 offsets are nonzero", f"{len(h0s)} delay beds start {h0s[0]['h0']:+.4g} m from the "
                     "aquifer head: h0 is an OFFSET unless SPECIFIED_INITIAL_DELAY_HEAD (P10)")
            if ndc < 11:
                warn(f"ndelaycells = {ndc}", "Terzaghi RMSE 0.078 with 3 cells, 0.040 with 5; use >= 19 (P11)")
            # first time step of each transient period vs the consolidation time scale
            tv1, slow = [], []
            ssum = 0.0
            for kp, (perlen, nstp, tsm) in enumerate(per):
                dt1 = perlen / nstp if abs(tsm - 1) < 1e-12 else perlen * (tsm - 1) / (tsm**nstp - 1)
                for x in d_ib:
                    cv = x["kv"] / max(x["ssv"] if not ci else x["ssv"], 1e-30)
                    tv1.append(cv * dt1 / (x["b"] / 2) ** 2)
                ssum += perlen
            tvmax = max(tv1) if tv1 else 0.0
            if tvmax > 0.05 and not ci:
                warn("first time step of a period is long for the delay beds",
                     f"Tv of the first step up to {tvmax:.3g} (> 0.05): early consolidation too slow (P11)")
            if not ci:
                tend = [x["kv"] / x["ssv"] * ssum / (x["b"] / 2) ** 2 for x in d_ib]
                if max(tend) < 0.01:
                    warn("delay beds barely drain", f"Tv at the end of the run {max(tend):.2e}: kv in m/s? (P15)")

    # ---------------------------------------------------------------- stress path
    if (a.stress_path or a.terzaghi) and comp is None:
        res.append(("SKIP", "stress path / Terzaghi", "needs the CSUB compaction file (compaction_filerecord)"))
        a.stress_path = a.terzaghi = None
    if a.stress_path:
        nsteps = sum(int(p[1]) for p in per)
        if len(th) != nsteps:
            warn("stress path", f"heads saved at {len(th)} of {nsteps} steps: OC saverecord HEAD ALL")
        if len(th) != len(tc):
            res.append(("SKIP", "stress path", "head and compaction files have different saved times: save both at "
                        "every step (OC HEAD ALL, CSUB compaction) to check it"))
        else:
            conf = ~wt_any & act
            if chd_cells:
                for c in chd_cells:
                    conf[c] = False
            topz = np.concatenate([top[None], botm[:-1]], axis=0)
            conf &= (h_init >= topz - 1e-9)
            # hand coarse-grained compaction (path independent: elastic)
            ibthk = np.zeros(shape)
            for x in ib:
                ibthk[x["cell"]] += x["b"] * (x["rnb"] if x["delay"] else 1.0)
            bcg = thk - ibthk
            e0 = cgt / (1 - cgt)
            if hb:
                x0 = -h_init
                hand_cg = cg[None] * bcg[None] * (h_init[None] - H)
            else:
                x0 = esc0
                xs = np.stack([stress(H[n])[2] for n in range(len(th))])
                ratio = np.log(np.maximum(xs, 1e-12) / np.maximum(x0, 1e-12)[None])
                if ci:
                    hand_cg = bcg[None] * cg[None] / (1 + e0[None]) * ratio * LOG10E
                else:
                    hand_cg = cg[None] * x0[None] * bcg[None] * ratio
            if cg_ is not None:
                sim_cg = cg_
                m = conf[None] & np.ones_like(sim_cg, bool)
                ref = float(np.abs(hand_cg[m]).max()) if m.any() else 0.0
                err = float(np.abs(sim_cg[m] - hand_cg[m]).max()) if m.any() else 0.0
                pct = 100 * err / max(ref, 1e-15)
                if ref > 1e-12:
                    add(pct <= a.path_tol, "coarse-grained compaction vs stress path (hand)",
                        f"max |MF6 - hand| {err:.3g} m = {pct:.2f}% of max {ref:.4g} m over {int(conf.sum())} confined cells "
                        f"({'HEAD_BASED' if hb else 'effective stress' + (', indices' if ci else '')})")
            # no-delay interbeds, cells without delay beds
            nd = [x for x in ib if not x["delay"]]
            dcells = {x["cell"] for x in ib if x["delay"]}
            nd = [x for x in nd if x["cell"] not in dcells and conf[x["cell"]]]
            if nd and ci_ is not None:
                hand = np.zeros((len(th),) + shape)
                if hb:
                    X = -H
                else:
                    X = xs
                for x in nd:
                    c = x["cell"]
                    x0c = float(x0[c])
                    if hb:
                        pc = max(x0c, x0c - x["pcs0"]) if not spec_pcs else max(x0c, -x["pcs0"])
                    else:
                        if spec_pcs:
                            pc = max(x["pcs0"], float(esb0[c])) - (float(esb0[c]) - x0c)
                        else:
                            pc = max(x0c, x0c + x["pcs0"])
                    e0i = x["theta"] / (1 - x["theta"])

                    def inc(s, xa, xb, x0c=x0c, e0i=e0i, b=x["b"]):
                        if hb:
                            return s * b * (xb - xa)
                        if ci:
                            return b * s / (1 + e0i) * LOG10E * np.log(xb / xa)
                        return s * x0c * b * np.log(xb / xa)
                    xa, tot = x0c, 0.0
                    for n in range(len(th)):
                        xb = float(X[n][c])
                        if xb > xa:                                     # loading
                            el_top = min(xb, max(pc, xa))
                            tot += inc(x["sse"], xa, el_top) if el_top > xa else 0.0
                            if xb > pc:
                                tot += inc(x["ssv"], max(xa, pc), xb)
                                pc = xb
                        elif xb < xa:
                            tot += inc(x["sse"], xa, xb)
                        xa = xb
                        hand[n][c] += tot
                cells = sorted({x["cell"] for x in nd})
                idx = tuple(np.array(cells).T)
                sim_v = ci_[(slice(None),) + idx]
                hand_v = hand[(slice(None),) + idx]
                ref = float(np.abs(hand_v).max())
                err = float(np.abs(sim_v - hand_v).max())
                pct = 100 * err / max(ref, 1e-15)
                if ref > 1e-12:
                    add(pct <= a.path_tol, "no-delay interbed compaction vs stress path (hand)",
                        f"max |MF6 - hand| {err:.3g} m = {pct:.2f}% of max {ref:.4g} m over {len(cells)} cells "
                        "(elastic/inelastic switch at the preconsolidation stress)")
            if not nd and not (cg_ is not None):
                warn("stress path", "nothing to compare (no interbed/coarse files or no confined no-delay beds)")

    # ---------------------------------------------------------------- Terzaghi
    if a.terzaghi:
        kv, ssv, b, rnb, dh = a.terzaghi
        d_ib = [x for x in ib if x["delay"]]
        x = None
        if a.icsub is not None:
            x = next((y for y in ib if y["n"] == a.icsub), None)
        elif d_ib:
            x = d_ib[0]
        if x is None:
            add(False, "Terzaghi", "no delay interbed (or --icsub not found)")
        else:
            c = x["cell"]
            oc = obs_columns(ws, ws / csub.filename)
            src = oc.get(("interbed-compaction", (x["n"],)))
            if src is not None and src[0].exists():
                import csv as _csv
                with open(src[0]) as f:
                    rows = list(_csv.DictReader(f))
                t = np.array([float(r["time"]) for r in rows])
                cv_ = np.array([float(r[src[1]]) for r in rows])
                how = f"obs {src[1]}"
            else:
                same = [y for y in ib if y["cell"] == c]
                if len(same) > 1 or ci_ is None:
                    res.append(("SKIP", "Terzaghi", f"interbed {x['n']} shares its cell: add an interbed-compaction obs "
                                "for it to check it"))
                    t = cv_ = None
                else:
                    t, cv_ = tc, ci_[(slice(None),) + c]
                    how = "interbed file"
            if t is not None:
                hc = H[(slice(None),) + c]
                moved = np.nonzero(np.abs(hc - h_init[c]) > 1e-6 * max(abs(dh), 1e-9))[0]
                if not len(moved):
                    add(False, "Terzaghi", "the head in the interbed cell never changes")
                else:
                    t0 = th[moved[0] - 1] if moved[0] > 0 else 0.0
                    m = t > t0 + 1e-12
                    ult = rnb * b * ssv * dh
                    tv = kv / ssv * (t[m] - t0) / (b / 2) ** 2
                    u_ana = terzaghi_u(tv)
                    u_sim = cv_[m] / ult
                    rmse = float(np.sqrt(np.mean((u_sim - u_ana) ** 2)))
                    fin = abs(u_sim[-1] - u_ana[-1])
                    i50 = int(np.argmin(np.abs(u_ana - 0.5)))
                    print(f"  Terzaghi interbed {x['n']} ({how}): cv={kv / ssv:.4g} m2/d H={b / 2:g} m ult={ult:.5g} m; "
                          f"t={t[m][i50] - t0:.4g} d: U sim {u_sim[i50]:.4f} ana {u_ana[i50]:.4f}; "
                          f"end: U sim {u_sim[-1]:.4f} ana {u_ana[-1]:.4f}")
                    add(rmse <= a.u_tol and fin <= a.u_tol, "delay interbed vs Terzaghi (degree of consolidation)",
                        f"RMSE(U)={rmse:.4f}, final |dU|={fin:.4f} (tol {a.u_tol})")

    for st, n, info in res:
        print(f"[{st}] {n} {info}")
    return 0 if all(st != "FAIL" for st, _, _ in res) else 1


if __name__ == "__main__":
    sys.exit(main())
