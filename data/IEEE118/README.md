# IEEE 118-bus test case

Data read by `import_system(:ieee118)` (`src/import_ieee118.jl`). Same file layout and column
names as `data/RTS-GMLC/`.

## Sources

- Topology, line impedances, loads, dispatch and voltages of the power-flow solution: MATPOWER
  [`case118.m`](https://github.com/MATPOWER/matpower/blob/master/data/case118.m), converted from
  the IEEE Common Data Format file of the
  [UW Power Systems Test Case Archive](https://labs.ece.uw.edu/pstca/pf118/pg_tca118bus.htm)
  (AEP system of December 1962). The same case is distributed by
  [Texas A&M](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/ieee-118-bus-system/)
  ("19 generators, 35 synchronous condensers, 177 lines, 9 transformers").
- Line ratings (`STE Rating`): column `rateA` of pglib-opf v23.07
  [`pglib_opf_case118_ieee.m`](https://github.com/power-grid-lib/pglib-opf/blob/master/pglib_opf_case118_ieee.m)
  (the original data has no ratings; pglib-opf derives them from the line impedances, see
  [arXiv:1908.02788](https://arxiv.org/abs/1908.02788), Sec. V B).
- Bus names: [`ieee118cdf.txt`](https://labs.ece.uw.edu/pstca/pf118/ieee118cdf.txt).

## Machines and inertia

The data gives no unit types and no inertia. The 54 machines are split by their active power:

- 19 machines with P > 0: `STEAM` (fossil steam units), `Inertia MJ/MW` = 4.25. This is the value
  for "fossil hard coal" in Machowski, Lubosny, Bialek, Bumby, *Power System Dynamics: Stability
  and Control*, 3rd ed., Wiley 2020, Table 17.1, p. 746, and the middle of the range 2.5 to 6.0 s
  for thermal units with 3600 r/min (2 poles) in Kundur, *Power System Stability and Control*,
  McGraw-Hill 1994, Table 3.2, p. 134.
- 35 machines with P = 0: `SYNC_COND` (synchronous condensers), `Inertia MJ/MW` = 1.25, the
  value for a large synchronous condenser in Grainger, Stevenson, *Power System Analysis*,
  McGraw-Hill 1994, Table 16.1, p. 703. In the original data 15 of them have a negative active
  power (net withdrawal at a voltage-controlled bus); MATPOWER adds it to the load of the bus.

Every bus has at most one machine. The RTS-GMLC data gives 3.0 for coal steam units and 0 for
its synchronous condensers (`import_system(:rtsgmlc)` sets 5 for them).

`sources/make_ieee118_csv.py` builds the three CSV files from the three source files in
`sources/` (`python3 -I sources/make_ieee118_csv.py .` in this folder).
