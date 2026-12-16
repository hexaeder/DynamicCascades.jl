"""
Builds data/IEEE118/{bus,gen,branch}.csv of DynamicCascades from

  case118.m        MATPOWER (topology, loads, dispatch, voltages of the power-flow solution),
                   https://github.com/MATPOWER/matpower/blob/master/data/case118.m
  pglib_opf_case118_ieee.m  pglib-opf v23.07 pglib_opf_case118_ieee.m (branch ratings, column rateA),
                   https://github.com/power-grid-lib/pglib-opf/blob/master/pglib_opf_case118_ieee.m
  ieee118cdf.txt   UW Power Systems Test Case Archive (bus names),
                   https://labs.ece.uw.edu/pstca/pf118/ieee118cdf.txt

Column names follow data/RTS-GMLC so that `import_system(:ieee118)` reads them like
`import_system(:rtsgmlc)`. Inertia constants (not part of any IEEE 118 data):
  - the 19 machines with P > 0: fossil steam unit, H = 4.25 s
    (Machowski et al. 2020, Table 17.1, "Fossil hard coal"; middle of the range 2.5 to 6.0 s
    for 2-pole thermal units in Kundur 1994, Table 3.2),
  - the 35 machines with P = 0 (synchronous condensers): H = 1.25 s
    (Grainger & Stevenson 1994, Table 16.1, "Synchronous condenser, large").

    python3 -I sources/make_ieee118_csv.py .   (from data/IEEE118)
"""
import csv, re, sys

H_STEAM = 4.25
H_SYNCOND = 1.25


def load(fn):
    txt = open(fn).read()

    def block(name):
        m = re.search(r'mpc\.%s\s*=\s*\[(.*?)\];' % name, txt, re.S)
        rows = []
        for line in m.group(1).strip().splitlines():
            line = line.split('%')[0].strip().rstrip(';')
            if line:
                rows.append([float(x) for x in line.split()])
        return rows
    return block('bus'), block('gen'), block('branch')


out = sys.argv[1]
here = __file__.rsplit('/', 1)[0]
bus, gen, br = load(f'{here}/case118.m')
_, _, brp = load(f'{here}/pglib_opf_case118_ieee.m')
assert len(bus) == 118 and len(gen) == 54 and len(br) == 186 and len(brp) == 186

names = {}
lines = open(f'{here}/ieee118cdf.txt', errors='ignore').read().splitlines()
i0 = next(i for i, l in enumerate(lines) if l.startswith('BUS DATA FOLLOWS'))
for line in lines[i0 + 1:]:
    if line.strip().startswith('-999'):
        break
    m = re.match(r'\s*(\d+)\s(.{8})', line)
    if m:
        names[int(m.group(1))] = m.group(2).strip()

TYPE = {1: 'PQ', 2: 'PV', 3: 'Ref'}
with open(f'{out}/bus.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(["Bus ID", "Bus Name", "BaseKV", "Bus Type", "MW Load", "MVAR Load",
                "V Mag", "V Angle", "MW Shunt G", "MVAR Shunt B", "Area"])
    for b in bus:
        i = int(b[0])
        w.writerow([i, names[i], b[9], TYPE[int(b[1])], b[2], b[3], b[7], b[8], b[4], b[5], int(b[6])])

n_steam = n_sc = 0
with open(f'{out}/gen.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(["GEN UID", "Bus ID", "Unit Type", "Category", "MW Inj", "MVAR Inj",
                "PMax MW", "QMax MVAR", "QMin MVAR", "Inertia MJ/MW"])
    for g in gen:
        i = int(g[0])
        assert g[7] == 1  # in service
        if g[1] > 0:
            utype, cat, H = "STEAM", "Steam", H_STEAM; n_steam += 1
        else:
            assert g[1] == 0
            utype, cat, H = "SYNC_COND", "Sync_Cond", H_SYNCOND; n_sc += 1
        w.writerow([f"{i}_1", i, utype, cat, g[1], g[2], g[8], g[3], g[4], H])
assert (n_steam, n_sc) == (19, 35)

with open(f'{out}/branch.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(["UID", "From Bus", "To Bus", "R", "X", "B", "STE Rating", "Tr Ratio", "Angle Shift"])
    for k, (b, bp) in enumerate(zip(br, brp), 1):
        assert int(b[0]) == int(bp[0]) and int(b[1]) == int(bp[1])
        assert (b[2], b[3], b[4]) == (bp[2], bp[3], bp[4])  # same impedances in both files
        assert bp[5] > 0
        w.writerow([f"L{k}", int(b[0]), int(b[1]), b[2], b[3], b[4], bp[5], b[8], b[9]])
print(f"written to {out}: 118 buses, {n_steam} steam units, {n_sc} synchronous condensers, 186 branches")
