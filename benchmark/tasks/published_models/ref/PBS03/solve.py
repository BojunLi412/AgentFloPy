"""Reference solution for PBS03 (Big Sioux aquifer capture, USGS SIR 2019-5117).
Run from a fresh workspace holding only inputs/: copies the published model, makes it run on MODFLOW 6.8.1
(Windows paths, IMS keyword names of 6.0.3, output folders, starting-heads file with one header per layer),
adds the hypothetical well, runs the model without and with it, and writes answer.json."""
import json, os, shutil, struct, subprocess, sys, time
import numpy as np
import flopy

CONFIG = {'kind': 'ss',
 'folder': 'big_sioux',
 'cases': [{'tag': 'L1',
            'x': 2237700.0,
            'y': 15919700.0,
            'gpm': 450.0,
            'keys': {'stream_capture_pct_L1': ('stream', 0)}},
           {'tag': 'L2',
            'x': 2242500.0,
            'y': 15891100.0,
            'gpm': 450.0,
            'keys': {'stream_capture_pct_L2': ('stream', 0), 'et_capture_pct_L2': ('ET', 0)}},
           {'tag': 'L3',
            'x': 2237900.0,
            'y': 15865900.0,
            'gpm': 450.0,
            'keys': {'stream_capture_pct_L3': ('stream', 0)}},
           {'tag': 'L4',
            'x': 2239300.0,
            'y': 15886500.0,
            'gpm': 450.0,
            'keys': {'stream_capture_pct_L4': ('stream', 0)}}]}

WS = os.getcwd()
MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
if not os.path.exists(MF6):
    MF6 = shutil.which('mf6')
GAL_PER_FT3 = 1728.0 / 231.0  # gallons per cubic foot (1 ft3 = 1728 in3, 1 gal = 231 in3)
SIM = {'tr': ('tr_mf6_capture', 'sfbsa_tr6'), 'ss': ('ss_mf6_capture', 'sfbsa_ss6')}[CONFIG['kind']]


def prepare(dst):
    """copy inputs/<folder> to dst and make it run on MODFLOW 6.8.1"""
    src = os.path.join(WS, 'inputs', CONFIG['folder'])
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(src, dst, symlinks=False)
    mdir = os.path.join(dst, 'model')
    for root, _, files in os.walk(mdir):
        for f in files:
            p = os.path.join(root, f)
            if p.endswith('.hds'):
                continue
            b = open(p, 'rb').read()
            if b'\\' in b:  # Windows path separators
                open(p, 'wb').write(b.replace(b'\\', b'/'))
    simdir = os.path.join(mdir, SIM[0])
    ims = os.path.join(simdir, SIM[1] + '.ims')
    t = open(ims).read()  # keywords renamed after 6.0.3
    t = t.replace('OUTER_HCLOSE', 'OUTER_DVCLOSE').replace('INNER_HCLOSE', 'INNER_DVCLOSE')
    t = t.replace('CSV_OUTPUT', 'CSV_OUTER_OUTPUT')
    open(ims, 'w').write(t)
    os.makedirs(os.path.join(dst, 'output', 'output.' + SIM[0], 'obs'), exist_ok=True)
    # starting heads: head file with one record per layer, read as one array -> write one record
    ic = os.path.join(simdir, SIM[1] + '.ic')
    t = open(ic).read()
    hname = t.split('OPEN/CLOSE')[1].split()[0]
    hpath = os.path.normpath(os.path.join(simdir, hname))
    hf = flopy.utils.HeadFile(hpath, precision='double')
    a = hf.get_data(totim=hf.get_times()[0])
    hf.close()
    nlay, nrow, ncol = a.shape
    new = hname.rsplit('.', 1)[0] + '_1hdr.bin'
    with open(os.path.normpath(os.path.join(simdir, new)), 'wb') as fh:
        fh.write(struct.pack('<iidd', 1, 1, 1.0, 1.0) + b'            HEAD' + struct.pack('<iii', ncol, nrow * nlay, 1))
        fh.write(np.ascontiguousarray(a, dtype='<f8').tobytes())
    open(ic, 'w').write(t.replace(hname, new))
    return simdir


def grid(simdir):
    """origin, cell size and shape from the DIS file"""
    nam = open(os.path.join(simdir, SIM[1] + '.nam')).read().split()
    dis = os.path.normpath(os.path.join(simdir, nam[[i for i, s in enumerate(nam) if s.upper() == 'DIS6'][0] + 1]))
    tok = open(dis).read().split()
    up = [s.upper() for s in tok]
    g = {k: float(tok[up.index(k) + 1]) for k in ('XORIGIN', 'YORIGIN', 'ANGROT', 'NROW', 'NCOL')}
    g['DELR'] = float(tok[up.index('DELR') + 2])  # CONSTANT value
    g['DELC'] = float(tok[up.index('DELC') + 2])
    return g


def cell(simdir, x, y):
    g = grid(simdir)
    assert g['ANGROT'] == 0
    col = int((x - g['XORIGIN']) // g['DELR']) + 1
    row = int((g['YORIGIN'] + g['NROW'] * g['DELC'] - y) // g['DELC']) + 1  # rows from the north edge
    return row, col


def year_ends(simdir):
    """totim at the end of each stress period"""
    t = open(os.path.join(simdir, SIM[1] + '.tdis')).read()
    blk = t.upper().split('BEGIN PERIODDATA')[1].split('END PERIODDATA')[0]
    per = [float(l.split()[0]) for l in blk.splitlines() if l.split() and not l.strip().startswith('#')]
    return list(np.cumsum(per))


def write_well(simdir, lay, row, col, q):
    """hypothetical well in the model's own capture-well package (no flow reduction), pumping only in the
    transient periods (period 2 on) of the timing model, or in the single period of the steady model"""
    p = 2 if CONFIG['kind'] == 'tr' else 1
    txt = ('BEGIN options\n  BOUNDNAMES\n  PRINT_INPUT\n  SAVE_FLOWS\nEND options\n\n'
           'BEGIN dimensions\n  MAXBOUND  1\nEND dimensions\n\n'
           f'BEGIN period  {p}\n  {lay} {row} {col}  {q:.8f}  hyp_well\nEND period  {p}\n')
    open(os.path.join(simdir, SIM[1] + '.wel'), 'w').write(txt)


def run(simdir):
    r = subprocess.run([MF6], cwd=simdir, capture_output=True, text=True)
    if 'Normal termination' not in r.stdout:
        sys.exit('mf6 failed in ' + simdir + '\n' + r.stdout[-2000:])
    lst = os.path.normpath(os.path.join(simdir, '..', '..', 'output', 'output.' + SIM[0], 'output__' + SIM[1] + '.lst'))
    if 'FAILED TO MEET SOLVER CONVERGENCE' in open(lst).read():
        sys.exit('no convergence in ' + simdir)


def budget(simdir):
    """{totim: {term: net flow into the aquifer, ft3/d}}; WEL split by package name"""
    f = os.path.normpath(os.path.join(simdir, '..', '..', 'output', 'output.' + SIM[0], 'output__' + SIM[1] + '.cbb'))
    cbb = flopy.utils.CellBudgetFile(f, precision='double')
    out = {}
    for i, h in enumerate(cbb.recordarray):
        text = h['text'].decode().strip()
        if text in ('FLOW-JA-FACE', 'DATA-SPDIS', 'DATA-SAT'):
            continue
        rec = cbb.get_record(i)
        v = float(np.sum(rec)) if text.startswith('STO') else (float(np.sum(rec['q'])) if len(rec) else 0.0)
        key = text if text != 'WEL' else 'WEL_' + h['paknam2'].decode().strip()
        d = out.setdefault(round(float(h['totim']), 6), {})
        d[key] = d.get(key, 0.0) + v
    cbb.close()
    for d in out.values():
        d['stream'] = d.get('SFR', 0.0) + d.get('RIV', 0.0) + d.get('DRN', 0.0)  # all surface-water features
        d['ET'] = sum(v for k, v in d.items() if k.startswith('EVT'))
    return out


def main():
    t0 = time.time()
    answer, issues = {}, []
    base_dir = prepare(os.path.join(WS, 'run_base'))
    run(base_dir)
    base = budget(base_dir)
    ends = year_ends(base_dir)
    for case in CONFIG['cases']:
        d = prepare(os.path.join(WS, 'run_' + case['tag']))
        row, col = cell(d, case['x'], case['y'])
        q = case['gpm'] * 1440.0 / GAL_PER_FT3  # gal/min -> ft3/d
        write_well(d, 1, row, col, -q)
        run(d)
        b = budget(d)
        for key, (term, year) in case['keys'].items():
            t = round(ends[year], 6) if CONFIG['kind'] == 'tr' else round(ends[0], 6)
            dq = b[t][term] - base[t][term]  # increase of net inflow to the aquifer caused by the well
            if term == 'WEL_BACKGROUND_WEL':
                answer[key] = dq * GAL_PER_FT3 / 1440.0  # reduction of existing withdrawals, gal/min
            else:
                answer[key] = 100.0 * dq / q
        print(case['tag'], (row, col), round(time.time() - t0), 's', flush=True)
    answer = {k: round(v, 4) for k, v in answer.items()}
    answer['verified'] = True
    answer['issues'] = issues
    json.dump(answer, open(os.path.join(WS, 'answer.json'), 'w'), indent=1)
    print(json.dumps(answer))


if __name__ == '__main__':
    main()
