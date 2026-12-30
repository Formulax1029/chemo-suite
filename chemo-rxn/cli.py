#!/usr/bin/env python3
"""chemo-rxn: offline small-molecule bonding and reaction CLI (thermodynamic data + rules)."""
import argparse
import json
import math
import re
import sys

R = 8.314462618e-3  # kJ/(mol*K)

# Standard-state thermodynamic data at 298.15 K.
# hf, gf in kJ/mol; s in J/(mol*K). Sources: NIST Chemistry WebBook / JANAF / CRC.
SPECIES = {
    "C(s)":   {"name": "Carbon (graphite)", "state": "solid", "hf": 0.0, "gf": 0.0, "s": 5.74},
    "C(g)":   {"name": "Carbon atom", "state": "gas", "hf": 716.68, "gf": 671.26, "s": 158.10},
    "O(g)":   {"name": "Oxygen atom", "state": "gas", "hf": 249.18, "gf": 231.73, "s": 161.06},
    "O2(g)":  {"name": "Oxygen", "state": "gas", "hf": 0.0, "gf": 0.0, "s": 205.15},
    "O3(g)":  {"name": "Ozone", "state": "gas", "hf": 142.67, "gf": 163.14, "s": 238.93},
    "H(g)":   {"name": "Hydrogen atom", "state": "gas", "hf": 218.00, "gf": 203.28, "s": 114.72},
    "H2(g)":  {"name": "Hydrogen", "state": "gas", "hf": 0.0, "gf": 0.0, "s": 130.68},
    "N(g)":   {"name": "Nitrogen atom", "state": "gas", "hf": 472.68, "gf": 455.56, "s": 153.30},
    "N2(g)":  {"name": "Nitrogen", "state": "gas", "hf": 0.0, "gf": 0.0, "s": 191.61},
    "S(s)":   {"name": "Sulfur (rhombic)", "state": "solid", "hf": 0.0, "gf": 0.0, "s": 31.88},
    "S(g)":   {"name": "Sulfur atom", "state": "gas", "hf": 277.00, "gf": 236.53, "s": 167.83},
    "Cl2(g)": {"name": "Chlorine", "state": "gas", "hf": 0.0, "gf": 0.0, "s": 223.08},
    "HCl(g)": {"name": "Hydrogen chloride", "state": "gas", "hf": -92.31, "gf": -95.30, "s": 186.90},
    "CO(g)":  {"name": "Carbon monoxide", "state": "gas", "hf": -110.53, "gf": -137.17, "s": 197.66},
    "CO2(g)": {"name": "Carbon dioxide", "state": "gas", "hf": -393.51, "gf": -394.36, "s": 213.79},
    "H2O(g)": {"name": "Water vapor", "state": "gas", "hf": -241.83, "gf": -228.57, "s": 188.84},
    "H2O(l)": {"name": "Liquid water", "state": "liquid", "hf": -285.83, "gf": -237.13, "s": 69.91},
    "H2O2(g)":{"name": "Hydrogen peroxide", "state": "gas", "hf": -136.11, "gf": -120.35, "s": 232.96},
    "CH4(g)": {"name": "Methane", "state": "gas", "hf": -74.87, "gf": -50.72, "s": 186.25},
    "CH3OH(g)":{"name": "Methanol", "state": "gas", "hf": -201.00, "gf": -162.30, "s": 239.90},
    "HCOOH(g)":{"name": "Formic acid", "state": "gas", "hf": -378.70, "gf": -351.00, "s": 248.70},
    "NH3(g)": {"name": "Ammonia", "state": "gas", "hf": -46.11, "gf": -16.45, "s": 192.77},
    "NO(g)":  {"name": "Nitric oxide", "state": "gas", "hf": 90.29, "gf": 86.60, "s": 210.76},
    "NO2(g)": {"name": "Nitrogen dioxide", "state": "gas", "hf": 33.18, "gf": 51.31, "s": 240.06},
    "N2O(g)": {"name": "Nitrous oxide", "state": "gas", "hf": 82.05, "gf": 104.20, "s": 219.96},
    "N2O4(g)":{"name": "Dinitrogen tetroxide", "state": "gas", "hf": 9.16, "gf": 97.89, "s": 304.30},
    "SO2(g)": {"name": "Sulfur dioxide", "state": "gas", "hf": -296.84, "gf": -300.19, "s": 248.22},
    "SO3(g)": {"name": "Sulfur trioxide", "state": "gas", "hf": -395.72, "gf": -371.06, "s": 256.76},
    "H2S(g)": {"name": "Hydrogen sulfide", "state": "gas", "hf": -20.63, "gf": -33.56, "s": 205.77},
    "SO(g)":  {"name": "Sulfur monoxide radical", "state": "gas", "hf": 4.99, "gf": -18.67, "s": 221.21},
    "OH(g)":  {"name": "Hydroxyl radical", "state": "gas", "hf": 37.30, "gf": 32.55, "s": 183.71},
    "Fe(s)":  {"name": "Iron", "state": "solid", "hf": 0.0, "gf": 0.0, "s": 27.28},
    "Fe2O3(s)":{"name": "Iron(III) oxide", "state": "solid", "hf": -824.20, "gf": -742.20, "s": 87.40},
    "Cu(s)":  {"name": "Copper", "state": "solid", "hf": 0.0, "gf": 0.0, "s": 33.15},
    "CuO(s)": {"name": "Copper(II) oxide", "state": "solid", "hf": -157.30, "gf": -129.70, "s": 42.63},
    "CaO(s)": {"name": "Calcium oxide", "state": "solid", "hf": -635.09, "gf": -604.03, "s": 39.75},
    "CaCO3(s)":{"name": "Calcium carbonate", "state": "solid", "hf": -1206.92, "gf": -1128.79, "s": 92.90},
    "Ca(OH)2(s)":{"name": "Calcium hydroxide", "state": "solid", "hf": -986.09, "gf": -898.49, "s": 83.40},
}

# Diatomic covalent bond parameters: bond order, bond length (pm), dissociation energy D0 (kJ/mol).
DIATOMIC = {
    "H2(g)":  {"order": 1,   "length_pm": 74.1,  "d0_kjmol": 436},
    "O2(g)":  {"order": 2,   "length_pm": 120.7, "d0_kjmol": 498},
    "N2(g)":  {"order": 3,   "length_pm": 109.8, "d0_kjmol": 945},
    "CO(g)":  {"order": 3,   "length_pm": 112.8, "d0_kjmol": 1072,
               "note": "Triple bond (includes one dative bond from an oxygen lone pair); one of the strongest known chemical bonds"},
    "NO(g)":  {"order": 2.5, "length_pm": 115.1, "d0_kjmol": 631},
    "OH(g)":  {"order": 1,   "length_pm": 97.1,  "d0_kjmol": 428},
    "SO(g)":  {"order": 2,   "length_pm": 148.1, "d0_kjmol": 523},
    "HCl(g)": {"order": 1,   "length_pm": 127.5, "d0_kjmol": 431},
    "Cl2(g)": {"order": 1,   "length_pm": 198.8, "d0_kjmol": 243},
}

# Curated weak non-covalent complexes (literature interaction energies, kJ/mol).
NONCOVALENT = {
    frozenset(["CO(g)", "H2O(g)"]): {
        "name": "CO...H2O weak complex", "interaction_kjmol": -8.0,
        "range": "approx. -4 to -11", "type": "weak electrostatic / van der Waals",
        "note": "No new covalent bond; CO and H2O interact weakly via the C or O end, with a very short lifetime at room temperature"},
    frozenset(["H2O(g)", "H2O(g)"]): {
        "name": "Water dimer (H2O)2", "interaction_kjmol": -20.0,
        "range": "approx. -18 to -21", "type": "hydrogen bond",
        "note": "Single hydrogen bond; no new chemical species"},
    frozenset(["NH3(g)", "H2O(g)"]): {
        "name": "NH3...H2O complex", "interaction_kjmol": -25.0,
        "range": "approx. -20 to -28", "type": "hydrogen bond",
        "note": "Ammonia and water form a hydrogen bond with partial proton transfer; a weak complex in the gas phase"},
    frozenset(["CO2(g)", "H2O(g)"]): {
        "name": "CO2...H2O complex", "interaction_kjmol": -12.0,
        "range": "approx. -10 to -15", "type": "weak electrostatic / van der Waals",
        "note": "No new covalent bond; one of the weak interactions involved in dissolution in water"},
}

# Balanced reaction rules. All formulas must exist in SPECIES.
RULES = [
    {"id": "wgs", "reactants": {"CO(g)": 1, "H2O(g)": 1}, "products": {"CO2(g)": 1, "H2(g)": 1},
     "name": "Water-gas shift reaction", "type": "Redox reaction", "reversible": True,
     "redox": "C: +2 to +4 (oxidation); H: +1 to 0 (reduction)",
     "conditions": "Fe-Cr catalyst at 350-450 C, or Cu-Zn catalyst at 180-250 C",
     "kinetics": "Thermodynamically favorable, but extremely slow at room temperature without a catalyst; requires heat and a catalyst in practice"},
    {"id": "water_gas", "reactants": {"C(s)": 1, "H2O(g)": 1}, "products": {"CO(g)": 1, "H2(g)": 1},
     "name": "Water-gas reaction", "type": "Redox reaction", "reversible": True,
     "redox": "C: 0 to +2 (oxidation); H: +1 to 0 (reduction)",
     "conditions": "1000-1300 C (coal gasification)",
     "kinetics": "Strongly endothermic; requires high temperature"},
    {"id": "boudouard", "reactants": {"CO2(g)": 1, "C(s)": 1}, "products": {"CO(g)": 2},
     "name": "Boudouard reaction", "type": "Redox (reverse disproportionation)", "reversible": True,
     "redox": "C(s): 0 to +2; C in CO2: +4 to +2",
     "conditions": "800-1200 C, excess carbon",
     "kinetics": "Endothermic; favored at high temperature"},
    {"id": "co_combustion", "reactants": {"CO(g)": 2, "O2(g)": 1}, "products": {"CO2(g)": 2},
     "name": "Carbon monoxide combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "C: +2 to +4 (oxidation); O: 0 to -2 (reduction)",
     "conditions": "Ignition or catalyst, in the presence of O2",
     "kinetics": "Slow at room temperature, rapid when heated; activation energy approx. 167 kJ/mol"},
    {"id": "c_combustion", "reactants": {"C(s)": 1, "O2(g)": 1}, "products": {"CO2(g)": 1},
     "name": "Complete carbon combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "C: 0 → +4；O: 0 → -2", "conditions": "Excess O2 and ignition",
     "kinetics": "Strongly exothermic after ignition"},
    {"id": "c_partial_combustion", "reactants": {"C(s)": 2, "O2(g)": 1}, "products": {"CO(g)": 2},
     "name": "Incomplete carbon combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "C: 0 → +2；O: 0 → -2", "conditions": "Limited O2",
     "kinetics": "Produces CO rather than CO2"},
    {"id": "h2_combustion", "reactants": {"H2(g)": 2, "O2(g)": 1}, "products": {"H2O(g)": 2},
     "name": "Hydrogen combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "H: 0 → +1；O: 0 → -2", "conditions": "Ignition or spark",
     "kinetics": "Extremely fast after ignition"},
    {"id": "ch4_combustion", "reactants": {"CH4(g)": 1, "O2(g)": 2}, "products": {"CO2(g)": 1, "H2O(g)": 2},
     "name": "Complete methane combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "C: -4 → +4；O: 0 → -2", "conditions": "Excess O2 and ignition",
     "kinetics": "Strongly exothermic"},
    {"id": "steam_reforming", "reactants": {"CH4(g)": 1, "H2O(g)": 1}, "products": {"CO(g)": 1, "H2(g)": 3},
     "name": "Methane steam reforming", "type": "Redox / reforming", "reversible": True,
     "redox": "C: -4 → +2；H: +1 → 0", "conditions": "Ni catalyst, 700-1000 C",
     "kinetics": "Strongly endothermic; requires high temperature"},
    {"id": "dry_reforming", "reactants": {"CH4(g)": 1, "CO2(g)": 1}, "products": {"CO(g)": 2, "H2(g)": 2},
     "name": "Methane dry reforming", "type": "Redox / reforming", "reversible": True,
     "redox": "C in CH4: -4 to +2; C in CO2: +4 to +2", "conditions": "Ni catalyst, 700-1000 C",
     "kinetics": "Strongly endothermic"},
    {"id": "methanol_synthesis", "reactants": {"CO(g)": 1, "H2(g)": 2}, "products": {"CH3OH(g)": 1},
     "name": "Methanol synthesis", "type": "Redox / hydrogenation", "reversible": True,
     "redox": "C: +2 → -2；H: 0 → +1", "conditions": "Cu-ZnO-Al2O3 catalyst, 200-300 C, 50-100 atm",
     "kinetics": "Requires a catalyst and high pressure"},
    {"id": "co2_methanol", "reactants": {"CO2(g)": 1, "H2(g)": 3}, "products": {"CH3OH(g)": 1, "H2O(g)": 1},
     "name": "CO2 hydrogenation to methanol", "type": "Redox / hydrogenation", "reversible": True,
     "redox": "C: +4 → -2", "conditions": "Cu-ZnO-type catalyst, 200-300 C, high pressure",
     "kinetics": "Standard free energy near zero at 298 K; requires temperature control and heat removal"},
    {"id": "haber", "reactants": {"N2(g)": 1, "H2(g)": 3}, "products": {"NH3(g)": 2},
     "name": "Haber-Bosch ammonia synthesis", "type": "Redox / hydrogenation", "reversible": True,
     "redox": "N: 0 → -3；H: 0 → +1", "conditions": "Iron catalyst, 400-500 C, 150-250 atm",
     "kinetics": "Strong N=N triple bond; requires high temperature, high pressure and a catalyst"},
    {"id": "ostwald", "reactants": {"NH3(g)": 4, "O2(g)": 5}, "products": {"NO(g)": 4, "H2O(g)": 6},
     "name": "Catalytic ammonia oxidation (Ostwald process)", "type": "Redox reaction", "reversible": False,
     "redox": "N: -3 → +2；O: 0 → -2", "conditions": "Pt-Rh catalyst, approx. 800 C",
     "kinetics": "Catalyst needed to control selectivity"},
    {"id": "no_oxidation", "reactants": {"NO(g)": 2, "O2(g)": 1}, "products": {"NO2(g)": 2},
     "name": "Nitric oxide oxidation", "type": "Redox reaction", "reversible": True,
     "redox": "N: +2 → +4；O: 0 → -2", "conditions": "Occurs at room temperature and pressure",
     "kinetics": "Rate scales with the square of NO concentration; favored at low temperature"},
    {"id": "so2_oxidation", "reactants": {"SO2(g)": 2, "O2(g)": 1}, "products": {"SO3(g)": 2},
     "name": "Catalytic SO2 oxidation", "type": "Redox reaction", "reversible": True,
     "redox": "S: +4 → +6；O: 0 → -2", "conditions": "V2O5 catalyst, 400-500 C",
     "kinetics": "Extremely slow without a catalyst"},
    {"id": "h2s_combustion", "reactants": {"H2S(g)": 2, "O2(g)": 3}, "products": {"SO2(g)": 2, "H2O(g)": 2},
     "name": "H2S combustion", "type": "Redox / combustion", "reversible": False,
     "redox": "S: -2 → +4；O: 0 → -2", "conditions": "Excess O2 and ignition",
     "kinetics": "Elemental sulfur may form under limited O2"},
    {"id": "ozone_decomp", "reactants": {"O3(g)": 2}, "products": {"O2(g)": 3},
     "name": "Ozone decomposition", "type": "Decomposition / redox", "reversible": False,
     "redox": "Some O: 0 (O3) to 0 (O2); disproportionation-like electron rearrangement", "conditions": "Slow at room temperature; accelerated by heat or catalyst",
     "kinetics": "High activation energy for gas-phase self-decomposition"},
    {"id": "h2o2_decomp", "reactants": {"H2O2(g)": 2}, "products": {"H2O(g)": 2, "O2(g)": 1},
     "name": "Hydrogen peroxide decomposition", "type": "Disproportionation / redox", "reversible": False,
     "redox": "O: -1 to -2 (in water) and 0 (in O2)", "conditions": "Heat, light, or catalysts such as MnO2",
     "kinetics": "Pure substance is fairly stable; decomposes vigorously with a catalyst"},
    {"id": "caco3_decomp", "reactants": {"CaCO3(s)": 1}, "products": {"CaO(s)": 1, "CO2(g)": 1},
     "name": "Calcium carbonate calcination", "type": "Decomposition reaction", "reversible": True,
     "redox": "Non-redox (oxidation states unchanged)", "conditions": "approx. 800-900 C",
     "kinetics": "Endothermic; requires high temperature and CO2 removal"},
    {"id": "cao_hydration", "reactants": {"CaO(s)": 1, "H2O(g)": 1}, "products": {"Ca(OH)2(s)": 1},
     "name": "Quicklime hydration", "type": "Combination reaction", "reversible": False,
     "redox": "Non-redox", "conditions": "Contact with water vapor or liquid water at room temperature",
     "kinetics": "Rapid exothermic reaction"},
    {"id": "fe2o3_co_reduction", "reactants": {"Fe2O3(s)": 1, "CO(g)": 3}, "products": {"Fe(s)": 2, "CO2(g)": 3},
     "name": "Iron oxide reduction by CO", "type": "Redox / smelting reduction", "reversible": True,
     "redox": "Fe: +3 → 0；C: +2 → +4", "conditions": "Blast furnace, 500-1000 C",
     "kinetics": "Stepwise reduction (Fe2O3 -> Fe3O4 -> FeO -> Fe)"},
    {"id": "cuo_h2_reduction", "reactants": {"CuO(s)": 1, "H2(g)": 1}, "products": {"Cu(s)": 1, "H2O(g)": 1},
     "name": "CuO reduction by H2", "type": "Redox / displacement reduction", "reversible": True,
     "redox": "Cu: +2 → 0；H: 0 → +1", "conditions": "Heating to approx. 200-300 C",
     "kinetics": "Requires heating to initiate"},
    {"id": "n2o_decomp", "reactants": {"N2O(g)": 2}, "products": {"N2(g)": 2, "O2(g)": 1},
     "name": "Nitrous oxide decomposition", "type": "Decomposition / redox", "reversible": False,
     "redox": "N: +1 → 0；O: -2 → 0", "conditions": ">600 C or a catalyst",
     "kinetics": "Stable at room temperature; gas-phase thermal decomposition requires high temperature"},
    {"id": "no2_dimer", "reactants": {"NO2(g)": 2}, "products": {"N2O4(g)": 1},
     "name": "NO2 dimerization", "type": "Combination (dimerization)", "reversible": True,
     "redox": "Non-redox", "conditions": "Favored by cooling (equilibrium mixture at room temperature)",
     "kinetics": "Fast equilibrium; heating shifts toward NO2 dissociation"},
    {"id": "hcl_synthesis", "reactants": {"H2(g)": 1, "Cl2(g)": 1}, "products": {"HCl(g)": 2},
     "name": "HCl synthesis", "type": "Combination / redox", "reversible": False,
     "redox": "H: 0 → +1；Cl: 0 → -1", "conditions": "Light or ignition (H2/Cl2 mixture)",
     "kinetics": "Light can trigger a radical chain reaction, possibly explosive"},
    {"id": "formic_to_co", "reactants": {"HCOOH(g)": 1}, "products": {"CO(g)": 1, "H2O(g)": 1},
     "name": "Formic acid dehydration", "type": "Decomposition (dehydration)", "reversible": False,
     "redox": "Non-redox (C stays +2)", "conditions": "Concentrated sulfuric acid or specific acid catalysts",
     "kinetics": "Competes with the dehydrogenation pathway; catalyst-dependent"},
    {"id": "formic_to_co2", "reactants": {"HCOOH(g)": 1}, "products": {"CO2(g)": 1, "H2(g)": 1},
     "name": "Formic acid dehydrogenation", "type": "Decomposition (dehydrogenation) / redox", "reversible": False,
     "redox": "C: +2 → +4；H: +1 → 0", "conditions": "Metal catalysts (e.g. Pd, Ru)",
     "kinetics": "Competes with the dehydration pathway; one of the hydrogen-storage reactions"},
]

ALIASES_COMMON = {
    "C": "C(s)", "O": "O(g)", "O2": "O2(g)", "O3": "O3(g)", "H": "H(g)", "H2": "H2(g)", "N": "N(g)", "N2": "N2(g)", "S": "S(s)", "Cl2": "Cl2(g)", "HCl": "HCl(g)", "CO": "CO(g)", "CO2": "CO2(g)", "H2O": "H2O(g)", "H2O(l)": "H2O(l)", "H2O2": "H2O2(g)", "CH4": "CH4(g)", "CH3OH": "CH3OH(g)", "HCOOH": "HCOOH(g)", "NH3": "NH3(g)", "NO": "NO(g)", "NO2": "NO2(g)", "N2O": "N2O(g)", "N2O4": "N2O4(g)", "SO2": "SO2(g)", "SO3": "SO3(g)", "H2S": "H2S(g)", "SO": "SO(g)", "OH": "OH(g)",
    "Fe": "Fe(s)", "Fe2O3": "Fe2O3(s)", "Cu": "Cu(s)", "CuO": "CuO(s)", "CaO": "CaO(s)", "CaCO3": "CaCO3(s)", "Ca(OH)2": "Ca(OH)2(s)", }

ALIASES_BOND = dict(ALIASES_COMMON)
ALIASES_BOND.update({"C": "C(g)", "S": "S(g)", })

ATOMIC_SPECIES = {"C(g)", "O(g)", "H(g)", "N(g)", "S(g)"}


def resolve(token, mode="react"):
    table = ALIASES_BOND if mode == "bond" else ALIASES_COMMON
    key = table.get(token.strip()) or SPECIES.get(token.strip())
    if key is None or key not in SPECIES:
        raise ValueError(f"Species not in the built-in table: {token!r} (run 'table' to list built-in species)")
    return key


def formula_text(stoich, arrow="→"):
    def fmt(k):
        return k.replace("(g)", "").replace("(s)", "(s)").replace("(l)", "(l)")
    left = " + ".join(f"{n} {fmt(k)}" if n > 1 else fmt(k) for k, n in stoich.items())
    return left


def thermo(stoich, field):
    return sum(SPECIES[k][field] * n for k, n in stoich.items())


def parse_formula(formula):
    stack = [{}]
    i = 0
    while i < len(formula):
        c = formula[i]
        if c == "(":
            stack.append({})
            i += 1
        elif c == ")":
            grp = stack.pop()
            i += 1
            num = ""
            while i < len(formula) and formula[i].isdigit():
                num += formula[i]
                i += 1
            mult = int(num or 1)
            for k, v in grp.items():
                stack[-1][k] = stack[-1].get(k, 0) + v * mult
        elif c.isupper():
            sym = c
            i += 1
            while i < len(formula) and formula[i].islower():
                sym += formula[i]
                i += 1
            num = ""
            while i < len(formula) and formula[i].isdigit():
                num += formula[i]
                i += 1
            stack[-1][sym] = stack[-1].get(sym, 0) + int(num or 1)
        else:
            raise ValueError(f"Cannot parse formula: {formula}")
    return stack[0]


def check_balance(reactants, products):
    def elems(stoich):
        c = {}
        for sp, n in stoich.items():
            base = re.sub(r"\([a-z]+\)$", "", sp)
            for sym, cnt in parse_formula(base).items():
                c[sym] = c.get(sym, 0) + cnt * n
        return c
    return elems(reactants) == elems(products)


def calc_reaction(rule, reverse, T):
    lhs = rule["products"] if reverse else rule["reactants"]
    rhs = rule["reactants"] if reverse else rule["products"]
    if not check_balance(lhs, rhs):
        raise AssertionError(f"Rule {rule['id']} is not balanced")
    h298 = thermo(rhs, "hf") - thermo(lhs, "hf")
    g298 = thermo(rhs, "gf") - thermo(lhs, "gf")
    ds = (thermo(rhs, "s") - thermo(lhs, "s")) / 1000.0  # kJ/(mol*K)
    gT = h298 - T * ds
    try:
        K = math.exp(-gT / (R * T))
        k_str = f"{K:.3g}" if K < 1e6 else f"{K:.2e}"
    except OverflowError:
        k_str = ">1e100"
    arrow = "⇌" if rule["reversible"] else "→"
    eq = f"{formula_text(lhs)} {arrow} {formula_text(rhs)}"
    return {
        "equation": eq,
        "reaction_type": rule["type"],
        "name": rule["name"] + (" (reverse reaction)" if reverse else ""),
        "delta_H_298_kjmol": round(h298, 2),
        "delta_G_298_kjmol": round(g298, 2),
        "delta_G_at_T_kjmol": round(gT, 2),
        "equilibrium_K_at_T": k_str,
        "thermodynamically_favorable_at_T": gT < 0,
        "redox": rule["redox"],
        "conditions": rule["conditions"],
        "kinetics_note": rule["kinetics"],
        "temperature_K": round(T, 2),
    }


def cmd_bond(args):
    a = resolve(args.a, "bond")
    b = resolve(args.b, "bond")
    out = {"input": [args.a, args.b], "resolved": [a, b], "mode": "bonding"}
    pair = frozenset([a, b])
    if a in ATOMIC_SPECIES and b in ATOMIC_SPECIES:
        key = a[:-3] + b[:-3] + "(g)" if a != b else a[:-3] + "2(g)"
        # Normalize formula order for known diatomics (e.g. O+C -> CO(g)).
        candidates = [key]
        if a[:-3] + b[:-3] != b[:-3] + a[:-3]:
            candidates.append(b[:-3] + a[:-3] + "(g)")
        prod = next((c for c in candidates if c in DIATOMIC and c in SPECIES), None)
        if prod:
            d = DIATOMIC[prod]
            dh = SPECIES[prod]["hf"] - SPECIES[a]["hf"] - SPECIES[b]["hf"]
            dg = SPECIES[prod]["gf"] - SPECIES[a]["gf"] - SPECIES[b]["gf"]
            out.update({
                "can_bind": True, "binding_kind": "covalent_bond",
                "product": prod.replace("(g)", ""), "product_name": SPECIES[prod]["name"],
                "bond_order": d["order"], "bond_length_pm": d["length_pm"],
                "dissociation_energy_kjmol": d["d0_kjmol"],
                "delta_H_298_kjmol": round(dh, 2),
                "delta_G_298_kjmol": round(dg, 2),
                "note": d.get("note", "Two gas-phase atoms form a stable diatomic molecule"),
            })
            return out
    if pair in NONCOVALENT and len(pair) == 2:
        d = NONCOVALENT[pair]
        out.update({
            "can_bind": True, "binding_kind": "noncovalent_binding",
            "complex": d["name"], "interaction_type": d["type"],
            "interaction_energy_kjmol": d["interaction_kjmol"],
            "energy_range_kjmol": d["range"],
            "note": d["note"] + "； values are literature reference ranges, not computed from scratch",
        })
        return out
    out.update({
        "can_bind": None,
        "message": "This pair is not covered by the built-in thermodynamic/interaction data, so no quantitative verdict is available; use quantum chemistry (e.g. xTB/DFT) or a specialized database",
    })
    return out


def cmd_react(args):
    inputs = [resolve(x, "react") for x in args.species]
    target = {}
    for sp in inputs:
        target[sp] = target.get(sp, 0) + 1
    matches = []
    for rule in RULES:
        if target == rule["reactants"]:
            matches.append(calc_reaction(rule, False, args.T))
        elif rule["reversible"] and target == rule["products"]:
            matches.append(calc_reaction(rule, True, args.T))
    return {
        "input": args.species,
        "resolved": inputs,
        "temperature_K": round(args.T, 2),
        "found": len(matches) > 0,
        "count": len(matches),
        "reactions": matches,
        "message": "" if matches else "This reactant combination is not in the built-in reaction rule set; check the formulas or use quantum chemistry / a specialized reaction database",
        "method_note": "dG(T) approx. dH298 - T*dS298 (assuming dH and dS are temperature-independent); thermodynamically favorable does not mean kinetically feasible",
    }


def cmd_table(args):
    return {
        "species_count": len(SPECIES),
        "species": [f"{k}: {v['name']} ({v['state']})" for k, v in SPECIES.items()],
        "diatomic_bonds": len(DIATOMIC),
        "noncovalent_complexes": len(NONCOVALENT),
        "reaction_rules": len(RULES),
        "rule_names": [r["name"] for r in RULES],
        "note": "All thermodynamic values are standard-state data at 298.15 K (NIST/JANAF/CRC); every reaction rule is element-balanced",
    }


def main():
    p = argparse.ArgumentParser(prog="chemo-rxn",
        description="Small-molecule bonding and reaction CLI (offline, thermodynamic data + rules)")
    sub = p.add_subparsers(dest="cmd", required=True)

    pb = sub.add_parser("bond", help="Decide whether two atoms/molecules can bind (covalent bond or non-covalent interaction)")
    pb.add_argument("a", help="Species 1, e.g. C, O, CO, H2O")
    pb.add_argument("b", help="Species 2, e.g. C, O, CO, H2O")
    pb.set_defaults(func=cmd_bond)

    pr = sub.add_parser("react", help="Decide whether two or more species react; show reaction type and thermodynamic feasibility")
    pr.add_argument("species", nargs="+", help="Reactants, e.g. CO H2O")
    pr.add_argument("--T", type=float, default=298.15, help="Temperature (K), default 298.15")
    pr.set_defaults(func=cmd_react)

    pt = sub.add_parser("table", help="List built-in species and reaction rules")
    pt.set_defaults(func=cmd_table)

    args = p.parse_args()
    try:
        result = args.func(args)
    except ValueError as e:
        print(json.dumps({"error": str(e)}, ensure_ascii=False, indent=2), file=sys.stderr)
        return 2
    except Exception as e:
        print(json.dumps({"error": f"Internal error: {e}"}, ensure_ascii=False, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
