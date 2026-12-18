"""PGM04 truth: average travel time to discharge per release area from USGS's MODPATH 7.2.001 forward run
(archive model.gca_Modpath2 on the flow field of output.gca): endpoint file
output/output.gca_Modpath2/gca_Modpath2.endpoint7. Particle -> area by its release cell (cells and labels from
model.gca_Modpath2/gca_Modpath2.mpsim comments; the unlabelled cell (1,106,261) is Hazmat Pad 3 = site SW-7 of
model.scen1/scen1.wel and report table 1.3). Per particle the time is its final tracking time: the time it
terminated at a discharge point, or 3,650 d (stop time) if still active. Area value = mean over all its particles.
Cross-check: report table 5 (p. 23): Hangar 4020 1,267; WPAFB Fire Training Area 296; Hazmat Pad 3 3,186;
Trey Landfill 2,210; Outfall 1 2,640; Building 60, Buildings 478/479, City of Dayton FTA 3,650 (not discharged)."""
import json
D = '/opt/agentflopy/published_models/great_miami/'
area_of = {}
for c in [(107, 207), (107, 206)]: area_of[c] = 'dayton_fta'
area_of[(108, 218)] = 'trey'; area_of[(110, 218)] = 'outfall1'; area_of[(106, 261)] = 'hazmat3'
for c in [(120, 233), (120, 234), (119, 234), (119, 233)]: area_of[c] = 'bldg478'
for c in [(97, 260), (97, 261), (96, 261), (96, 260)]: area_of[c] = 'wpafb_fta'
for c in [(91, 273), (91, 274), (90, 274), (90, 273)]: area_of[c] = 'hangar4020'
for c in [(110, 272), (110, 273)]: area_of[c] = 'bldg60'
NROW, NCOL = 230, 370
L = open(D + 'x_output/output/output.gca_Modpath2/gca_Modpath2.endpoint7').read().splitlines()
j = [i for i, l in enumerate(L) if l.strip() == 'END HEADER'][0]
t = {}
for l in L[j + 1:]:
    v = l.split()
    if not v: continue
    status, tfinal, cell0 = int(v[3]), float(v[5]), int(v[6]) - 1
    lay, rem = divmod(cell0, NROW * NCOL); row, col = divmod(rem, NCOL)
    assert status in (1, 2, 5) and (status != 1 or tfinal == 3650.0)
    t.setdefault(area_of[(row + 1, col + 1)], []).append(tfinal)
assert sum(len(v) for v in t.values()) == 65
mean = {a: sum(v) / len(v) for a, v in t.items()}
print('# all areas:', {a: (len(t[a]), round(m, 2)) for a, m in mean.items()})
# Trey Landfill, Outfall 1 and City of Dayton FTA are not keys: their means hinge on particles staying exactly on the
# water table (see REVIEW.txt); a release 1e-6 of the cell thickness lower changes them by 15-36 percent.
keys = {'t_hangar4020_d': mean['hangar4020'], 't_wpafb_fta_d': mean['wpafb_fta'], 't_hazmat3_d': mean['hazmat3'],
        't_bldg60_d': mean['bldg60']}
print(json.dumps(keys))
