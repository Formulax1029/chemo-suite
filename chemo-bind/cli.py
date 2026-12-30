#!/usr/bin/env python3
"""chemo-bind: pairwise molecular binding classifier trained on rule/thermodynamic labels."""
import argparse
import json
import math
import random
import re
import sys
from collections import Counter

RANDOM_SEED = 20261228

# Element properties: valence electrons (outer shell), Pauling electronegativity, metal flag.
ELEMENTS = {
    "H":  (1, 2.20, False), "He": (2, 0.00, False),
    "Li": (1, 0.98, True),  "Be": (2, 1.57, True),  "B":  (3, 2.04, False),
    "C":  (4, 2.55, False), "N":  (5, 3.04, False), "O":  (6, 3.44, False),
    "F":  (7, 3.98, False), "Ne": (8, 0.00, False),
    "Na": (1, 0.93, True),  "Mg": (2, 1.31, True),  "Al": (3, 1.61, True),
    "Si": (4, 1.90, False), "P":  (5, 2.19, False), "S":  (6, 2.58, False),
    "Cl": (7, 3.16, False), "Ar": (8, 0.00, False),
    "K":  (1, 0.82, True),  "Ca": (2, 1.00, True),  "Fe": (8, 1.83, True),
    "Cu": (11, 1.90, True), "Zn": (12, 1.65, True), "Br": (7, 2.96, False),
    "I":  (7, 2.66, False), "Kr": (8, 3.00, False), "Xe": (8, 2.60, False),
}
NOBLE = {"He", "Ne", "Ar", "Kr", "Xe"}
HBOND_ACCEPTORS = {"O", "N", "F"}

# Curated covalent diatomic bonds (bond order, bond length pm, D0 kJ/mol).
COVALENT_PAIRS = {
    frozenset(["H(g)", "H(g)"]): ("H2", 1, 74.1, 436),
    frozenset(["O(g)", "O(g)"]): ("O2", 2, 120.7, 498),
    frozenset(["N(g)", "N(g)"]): ("N2", 3, 109.8, 945),
    frozenset(["C(g)", "O(g)"]): ("CO", 3, 112.8, 1072),
    frozenset(["N(g)", "O(g)"]): ("NO", 2.5, 115.1, 631),
    frozenset(["H(g)", "O(g)"]): ("OH", 1, 97.1, 428),
    frozenset(["O(g)", "S(g)"]): ("SO", 2, 148.1, 523),
    frozenset(["H(g)", "Cl(g)"]): ("HCl", 1, 127.5, 431),
    frozenset(["Cl(g)", "Cl(g)"]): ("Cl2", 1, 198.8, 243),
    frozenset(["C(g)", "H(g)"]): ("CH", 1, 111.8, 338),
    frozenset(["C(g)", "C(g)"]): ("C2", 2, 131.2, 600),
    frozenset(["H(g)", "S(g)"]): ("SH", 1, 134.1, 347),
    frozenset(["N(g)", "H(g)"]): ("NH", 1, 103.8, 339),
    frozenset(["Na(g)", "Cl(g)"]): ("NaCl", 1, 236.0, 412),
}

# Reaction pairs derived from balanced rules (reactant pair -> reaction info).
REACTION_PAIRS = {
    frozenset(["CO(g)", "H2O(g)"]): ("CO + H2O ⇌ CO2 + H2", "Redox (water-gas shift)", -28.62),
    frozenset(["C(s)", "H2O(g)"]): ("C + H2O → CO + H2", "Redox (water-gas reaction)", 91.40),
    frozenset(["CO2(g)", "C(s)"]): ("CO2 + C → 2 CO", "Redox (Boudouard reaction)", 120.02),
    frozenset(["CO(g)", "O2(g)"]): ("2 CO + O2 → 2 CO2", "Redox / combustion", -514.38),
    frozenset(["C(s)", "O2(g)"]): ("C + O2 → CO2", "Redox / combustion", -394.36),
    frozenset(["H2(g)", "O2(g)"]): ("2 H2 + O2 → 2 H2O", "Redox / combustion", -457.14),
    frozenset(["CH4(g)", "O2(g)"]): ("CH4 + 2 O2 → CO2 + 2 H2O", "Redox / combustion", -800.78),
    frozenset(["CH4(g)", "H2O(g)"]): ("CH4 + H2O → CO + 3 H2", "Redox / steam reforming", 142.12),
    frozenset(["CH4(g)", "CO2(g)"]): ("CH4 + CO2 → 2 CO + 2 H2", "Redox / dry reforming", 170.74),
    frozenset(["CO(g)", "H2(g)"]): ("CO + 2 H2 → CH3OH", "Redox / hydrogenation", -25.13),
    frozenset(["CO2(g)", "H2(g)"]): ("CO2 + 3 H2 → CH3OH + H2O", "Redox / hydrogenation", 3.49),
    frozenset(["N2(g)", "H2(g)"]): ("N2 + 3 H2 → 2 NH3", "Redox (ammonia synthesis)", -32.90),
    frozenset(["NH3(g)", "O2(g)"]): ("4 NH3 + 5 O2 → 4 NO + 6 H2O", "Redox (ammonia oxidation)", -959.22),
    frozenset(["NO(g)", "O2(g)"]): ("2 NO + O2 → 2 NO2", "Redox reaction", -70.58),
    frozenset(["SO2(g)", "O2(g)"]): ("2 SO2 + O2 → 2 SO3", "Redox reaction", -141.74),
    frozenset(["H2S(g)", "O2(g)"]): ("2 H2S + 3 O2 → 2 SO2 + 2 H2O", "Redox / combustion", -990.40),
    frozenset(["CaO(s)", "H2O(g)"]): ("CaO + H2O → Ca(OH)2", "Combination (hydration)", -65.89),
    frozenset(["Fe2O3(s)", "CO(g)"]): ("Fe2O3 + 3 CO → 2 Fe + 3 CO2", "Redox (smelting reduction)", -29.37),
    frozenset(["CuO(s)", "H2(g)"]): ("CuO + H2 → Cu + H2O", "Redox (reduction)", -96.34),
    frozenset(["NO2(g)", "NO2(g)"]): ("2 NO2 ⇌ N2O4", "Combination (dimerization)", -4.73),
    frozenset(["H2(g)", "Cl2(g)"]): ("H2 + Cl2 → 2 HCl", "Combination / redox", -190.60),
    frozenset(["NH3(g)", "HCl(g)"]): ("NH3 + HCl → NH4Cl", "Acid-base neutralization (salt formation)", -95.0),
    frozenset(["C2H4(g)", "H2(g)"]): ("C2H4 + H2 → C2H6", "Redox (catalytic hydrogenation)", None),
    frozenset(["C2H2(g)", "H2(g)"]): ("C2H2 + 2 H2 → C2H6", "Redox (catalytic hydrogenation)", None),
    frozenset(["C2H4(g)", "O2(g)"]): ("C2H4 + 3 O2 → 2 CO2 + 2 H2O", "Redox / combustion", None),
    frozenset(["C2H6(g)", "O2(g)"]): ("2 C2H6 + 7 O2 → 4 CO2 + 6 H2O", "Redox / combustion", None),
    frozenset(["C2H2(g)", "O2(g)"]): ("2 C2H2 + 5 O2 → 4 CO2 + 2 H2O", "Redox / combustion", None),
    frozenset(["CH3OH(g)", "O2(g)"]): ("2 CH3OH + 3 O2 → 2 CO2 + 4 H2O", "Redox / combustion", None),
    frozenset(["CO(g)", "NO(g)"]): ("2 CO + 2 NO → 2 CO2 + N2", "Redox (catalytic reduction)", None),
    frozenset(["CaO(s)", "CO2(g)"]): ("CaO + CO2 → CaCO3", "Combination (carbonation)", None),
    frozenset(["CuO(s)", "CO(g)"]): ("CuO + CO → Cu + CO2", "Redox (reduction)", None),
    frozenset(["Na(g)", "H2O(g)"]): ("2 Na + 2 H2O → 2 NaOH + H2", "Redox (active metal + water)", None),
    frozenset(["Na(g)", "HCl(g)"]): ("2 Na + 2 HCl → 2 NaCl + H2", "Redox (metal + acid)", None),
    frozenset(["Cl2(g)", "H2O(g)"]): ("Cl2 + H2O ⇌ HCl + HClO", "Disproportionation", None),
    frozenset(["SO2(g)", "H2O(g)"]): ("SO2 + H2O ⇌ H2SO3", "Combination (acidic oxide hydration)", None),
    frozenset(["CO2(g)", "H2O(g)"]): ("CO2 + H2O ⇌ H2CO3", "Combination (weak-acid hydration)", None),
    frozenset(["H2O2(g)", "H2(g)"]): ("H2O2 + H2 → 2 H2O", "Redox (reduction)", None),
}

NONCOVALENT_PAIRS = {
    frozenset(["CO(g)", "H2O(g)"]): ("CO...H2O weak complex", "weak electrostatic / van der Waals", -8.0, "approx. -4 to -11"),
    frozenset(["H2O(g)", "H2O(g)"]): ("Water dimer (H2O)2", "hydrogen bond", -20.0, "approx. -18 to -21"),
    frozenset(["NH3(g)", "H2O(g)"]): ("NH3...H2O complex", "hydrogen bond", -25.0, "approx. -20 to -28"),
    frozenset(["CO2(g)", "H2O(g)"]): ("CO2...H2O complex", "weak electrostatic / van der Waals", -12.0, "approx. -10 to -15"),
}

ALIASES = {
    "C": "C(g)", 
    "O": "O(g)", "O2": "O2(g)", "O3": "O3(g)", "H": "H(g)", "H2": "H2(g)", "N": "N(g)", "N2": "N2(g)", "S": "S(s)", "Cl": "Cl(g)", "Cl2": "Cl2(g)", "Na": "Na(g)", "He": "He(g)", "Ne": "Ne(g)", "Ar": "Ar(g)", "HCl": "HCl(g)", "CO": "CO(g)", "CO2": "CO2(g)", "H2O": "H2O(g)", "H2O(l)": "H2O(l)", "H2O2": "H2O2(g)", "CH4": "CH4(g)", "CH3OH": "CH3OH(g)", "NH3": "NH3(g)", "NO": "NO(g)", "NO2": "NO2(g)", "SO2": "SO2(g)", "H2S": "H2S(g)", "C2H4": "C2H4(g)", "C2H6": "C2H6(g)", "C2H2": "C2H2(g)", "CH": "CH(g)", "NH": "NH(g)",
    "OH": "OH(g)", "SH": "SH(g)", "SO": "SO(g)", "Fe2O3": "Fe2O3(s)", "CuO": "CuO(s)", "CaO": "CaO(s)", "CaCO3": "CaCO3(s)", }

# Training universe: covers atoms, noble gases, common inorganic/organic molecules and solids.
UNIVERSE = [
    "C(g)", "C(s)", "O(g)", "O2(g)", "O3(g)", "H(g)", "H2(g)", "N(g)", "N2(g)",
    "S(g)", "Cl(g)", "Cl2(g)", "Na(g)", "He(g)", "Ne(g)", "Ar(g)",
    "CO(g)", "CO2(g)", "H2O(g)", "H2O2(g)", "CH4(g)", "CH3OH(g)", "NH3(g)",
    "NO(g)", "NO2(g)", "SO2(g)", "H2S(g)", "HCl(g)", "C2H4(g)", "C2H6(g)", "C2H2(g)",
    "Fe2O3(s)", "CuO(s)", "CaO(s)", "CaCO3(s)",
]

FEATURES = [
    "both_atoms", "any_noble_gas", "octet_deficit_sum", "en_diff",
    "ionic_character", "unsaturation_sum", "any_radical",
    "hbond_donor_acceptor", "polarity_sum", "any_metal", "min_atom_count",
    "o_count_max", "h_count_sum", "n_atoms_sum",
]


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


def base_formula(species):
    return re.sub(r"\([a-z]+\)$", "", species)


def species_features(species):
    """Compute intrinsic electronic/structural descriptors from the formula alone."""
    counts = parse_formula(base_formula(species))
    for el in counts:
        if el not in ELEMENTS:
            raise ValueError(f"Unsupported element: {el}")
    n_atoms = sum(counts.values())
    v_total = sum(ELEMENTS[el][0] * n for el, n in counts.items())
    en = sum(ELEMENTS[el][1] * n for el, n in counts.items()) / n_atoms
    ens = [ELEMENTS[el][1] for el in counts if ELEMENTS[el][1] > 0]
    polarity = (max(ens) - min(ens)) if len(ens) > 1 else 0.0
    is_atom = n_atoms == 1
    only_el = next(iter(counts)) if is_atom else None
    noble = is_atom and only_el in NOBLE
    metal = any(ELEMENTS[el][2] for el in counts)
    if is_atom:
        target = 2 if only_el in ("H", "He") else 8
        deficit = max(0, target - ELEMENTS[only_el][0]) if only_el not in NOBLE else 0
    else:
        deficit = 1 if v_total % 2 == 1 else 0
    c = counts.get("C", 0) + counts.get("Si", 0) + counts.get("S", 0)
    h = counts.get("H", 0)
    n = counts.get("N", 0)
    x = counts.get("F", 0) + counts.get("Cl", 0) + counts.get("Br", 0) + counts.get("I", 0)
    dbe = max(0.0, (2 * c + 2 + n - h - x) / 2.0)
    if is_atom:
        dbe = 0.0
    donor = 1 if (h > 0 and any(el in HBOND_ACCEPTORS or el == "S" for el in counts)) else 0
    acceptor = 1 if any(el in HBOND_ACCEPTORS for el in counts) else 0
    return {
        "n_atoms": n_atoms, "valence_e": v_total, "en": en, "polarity": polarity,
        "is_atom": int(is_atom), "noble": int(noble), "metal": int(metal),
        "deficit": deficit, "dbe": dbe, "radical": int(v_total % 2 == 1 and not is_atom),
        "donor": donor, "acceptor": acceptor,
        "o_count": counts.get("O", 0), "h_count": counts.get("H", 0),
    }


def pair_features(a, b):
    fa, fb = species_features(a), species_features(b)
    en_diff = abs(fa["en"] - fb["en"])
    return {
        "both_atoms": fa["is_atom"] and fb["is_atom"],
        "any_noble_gas": fa["noble"] or fb["noble"],
        "octet_deficit_sum": fa["deficit"] + fb["deficit"],
        "en_diff": en_diff,
        "ionic_character": en_diff > 1.7,
        "unsaturation_sum": fa["dbe"] + fb["dbe"],
        "any_radical": fa["radical"] or fb["radical"],
        "hbond_donor_acceptor": (fa["donor"] and fb["acceptor"]) or (fb["donor"] and fa["acceptor"]),
        "polarity_sum": fa["polarity"] + fb["polarity"],
        "any_metal": fa["metal"] or fb["metal"],
        "min_atom_count": min(fa["n_atoms"], fb["n_atoms"]),
        "o_count_max": max(fa["o_count"], fb["o_count"]),
        "h_count_sum": fa["h_count"] + fb["h_count"],
        "n_atoms_sum": fa["n_atoms"] + fb["n_atoms"],
    }


def vectorize(feat):
    return [float(feat[k]) for k in FEATURES]


def labels_for_pair(a, b):
    key = frozenset([a, b])
    return {
        "covalent_bond": key in COVALENT_PAIRS,
        "chemical_reaction": key in REACTION_PAIRS,
        "noncovalent_binding": key in NONCOVALENT_PAIRS,
    }


def build_dataset():
    pairs = []
    for i, a in enumerate(UNIVERSE):
        for b in UNIVERSE[i:]:
            feats = pair_features(a, b)
            labels = labels_for_pair(a, b)
            pairs.append((a, b, vectorize(feats), labels))
    return pairs


class DecisionTree:
    def __init__(self, max_depth=6, min_samples_split=3):
        self.max_depth = max_depth
        self.min_samples_split = min_samples_split
        self.root = None
        self.importance = [0.0] * len(FEATURES)

    def _gini(self, ys):
        n = len(ys)
        if n == 0:
            return 0.0
        p = sum(ys) / n
        return 2.0 * p * (1.0 - p)

    def _build(self, X, y, depth):
        if depth >= self.max_depth or len(y) < self.min_samples_split or len(set(y)) == 1:
            return ("leaf", sum(y) / len(y))
        base_gini = self._gini(y)
        best = None
        for j in range(len(FEATURES)):
            vals = sorted(set(row[j] for row in X))
            if len(vals) == 1:
                continue
            thresholds = [(vals[k] + vals[k + 1]) / 2.0 for k in range(len(vals) - 1)]
            for t in thresholds:
                yl = [yy for row, yy in zip(X, y) if row[j] <= t]
                yr = [yy for row, yy in zip(X, y) if row[j] > t]
                if not yl or not yr:
                    continue
                gain = base_gini - (len(yl) * self._gini(yl) + len(yr) * self._gini(yr)) / len(y)
                if best is None or gain > best[0]:
                    best = (gain, j, t)
        if best is None or best[0] <= 1e-9:
            return ("leaf", sum(y) / len(y))
        gain, j, t = best
        self.importance[j] += gain * len(y)
        xl, yl, xr, yr = [], [], [], []
        for row, yy in zip(X, y):
            if row[j] <= t:
                xl.append(row); yl.append(yy)
            else:
                xr.append(row); yr.append(yy)
        return ("node", j, t, self._build(xl, yl, depth + 1), self._build(xr, yr, depth + 1))

    def fit(self, X, y):
        self.root = self._build(X, y, 0)
        total = sum(self.importance) or 1.0
        self.importance = [v / total for v in self.importance]
        return self

    def predict_proba(self, x):
        node = self.root
        while node[0] == "node":
            _, j, t, left, right = node
            node = left if x[j] <= t else right
        return node[1]


class RandomForest:
    def __init__(self, n_trees=40, max_depth=6, seed=RANDOM_SEED):
        self.n_trees = n_trees
        self.max_depth = max_depth
        self.seed = seed
        self.trees = []
        self.importance = [0.0] * len(FEATURES)
        self.range_lo = None
        self.range_hi = None

    def fit(self, X, y):
        rng = random.Random(self.seed)
        pos = [i for i, v in enumerate(y) if v == 1]
        neg = [i for i, v in enumerate(y) if v == 0]
        m = max(3, int(math.sqrt(len(FEATURES))) + 2)
        for _ in range(self.n_trees):
            # Balanced bootstrap: equal positives and negatives per tree.
            idx = [rng.choice(pos) for _ in pos] + [rng.choice(neg) for _ in pos]
            chosen = rng.sample(range(len(FEATURES)), m)
            Xs = [[row[j] if j in chosen else 0.0 for j in range(len(FEATURES))] for row in (X[k] for k in idx)]
            ys = [y[k] for k in idx]
            tree = DecisionTree(self.max_depth).fit(Xs, ys)
            self.importance = [a + b for a, b in zip(self.importance, tree.importance)]
            self.trees.append((tree, chosen))
        tot = sum(self.importance) or 1.0
        self.importance = [v / tot for v in self.importance]
        self.range_lo = [min(row[j] for row in X) for j in range(len(FEATURES))]
        self.range_hi = [max(row[j] for row in X) for j in range(len(FEATURES))]
        return self

    def predict_proba(self, x):
        vals = []
        for tree, chosen in self.trees:
            xs = [x[j] if j in chosen else 0.0 for j in range(len(FEATURES))]
            vals.append(tree.predict_proba(xs))
        return sum(vals) / len(vals)

    def in_domain(self, x):
        for j, v in enumerate(x):
            lo, hi = self.range_lo[j], self.range_hi[j]
            pad = max(0.5, (hi - lo) * 0.15)
            if v < lo - pad or v > hi + pad:
                return False
        return True


def stratified_split(records, ratio=0.75, seed=RANDOM_SEED):
    rng = random.Random(seed)
    train, test = [], []
    by_label = {}
    for rec in records:
        by_label.setdefault(rec[3], []).append(rec)
    for label, items in by_label.items():
        rng.shuffle(items)
        k = max(1, int(round(len(items) * ratio)))
        train.extend(items[:k])
        test.extend(items[k:])
    return train, test


def train_models():
    pairs = build_dataset()
    models = {}
    info = {}
    for cls in ["covalent_bond", "chemical_reaction", "noncovalent_binding"]:
        pos = [(a, b, x, 1) for a, b, x, labs in pairs if labs[cls]]
        neg = [(a, b, x, 0) for a, b, x, labs in pairs if not labs[cls]]
        recs = pos + neg
        tr, te = stratified_split(recs)
        rf = RandomForest().fit([r[2] for r in tr], [r[3] for r in tr])
        tp = sum(1 for r in te if r[3] == 1 and rf.predict_proba(r[2]) >= 0.5)
        tn = sum(1 for r in te if r[3] == 0 and rf.predict_proba(r[2]) < 0.5)
        npos = sum(1 for r in te if r[3] == 1)
        nneg = len(te) - npos
        rec_pos = tp / npos if npos else 0.0
        rec_neg = tn / nneg if nneg else 0.0
        models[cls] = rf
        info[cls] = {"positive_samples": len(pos), "negative_samples": len(neg),
                     "balanced_test_accuracy": round((rec_pos + rec_neg) / 2, 3),
                     "positive_recall": round(rec_pos, 3), "negative_recall": round(rec_neg, 3)}
    return models, info, len(pairs)


def resolve(token):
    key = ALIASES.get(token.strip()) or token.strip()
    try:
        parse_formula(base_formula(key))
    except ValueError:
        raise ValueError(f"Unrecognized species: {token!r}")
    return key


def evidence(a, b):
    key = frozenset([a, b])
    out = {}
    if key in COVALENT_PAIRS:
        prod, order, length, d0 = COVALENT_PAIRS[key]
        out["covalent_bond"] = {"product": prod, "bond_order": order, "bond_length_pm": length, "dissociation_energy_kjmol": d0}
    if key in REACTION_PAIRS:
        eq, typ, dg = REACTION_PAIRS[key]
        out["reaction"] = {"equation": eq, "reaction_type": typ, "delta_G_298_kjmol": dg}
    if key in NONCOVALENT_PAIRS:
        name, typ, energy, rng_ = NONCOVALENT_PAIRS[key]
        out["noncovalent"] = {"complex": name, "interaction_type": typ, "interaction_energy_kjmol": energy, "range": rng_}
    return out


def physical_priors(feat, probs):
    """Non-negotiable closed-shell valence constraints layered on top of the ML output."""
    p = dict(probs)
    if feat["any_noble_gas"]:
        p["covalent_bond"] = min(p["covalent_bond"], 0.02)
        p["chemical_reaction"] = min(p["chemical_reaction"], 0.05)
    if feat["both_atoms"] and feat["octet_deficit_sum"] == 0:
        p["covalent_bond"] = min(p["covalent_bond"], 0.02)
    return {k: round(v, 3) for k, v in p.items()}


def cmd_predict(args, models, info, npairs):
    a, b = resolve(args.a), resolve(args.b)
    feat = pair_features(a, b)
    vec = vectorize(feat)
    raw = {cls: m.predict_proba(vec) for cls, m in models.items()}
    probs = physical_priors(feat, raw)
    ev = evidence(a, b)
    ev_types = {"covalent_bond": "covalent_bond", "reaction": "chemical_reaction", "noncovalent": "noncovalent_binding"}
    from_evidence = [ev_types[k] for k in ev if k in ev_types]
    from_model = [c for c, p in probs.items() if p >= 0.5]
    types = list(dict.fromkeys(from_evidence + from_model))
    domains = {c: m.in_domain(vec) for c, m in models.items()}
    in_domain = all(domains.values())
    top = sorted(zip(FEATURES, feat.values()), key=lambda kv: -abs(float(kv[1])))[:4]
    return {
        "input": [args.a, args.b], "resolved": [a, b],
        "can_bind": len(types) > 0,
        "binding_types": types,
        "class_probabilities": probs,
        "evidence_types": from_evidence,
        "key_features": {k: (round(v, 3) if isinstance(v, float) else v) for k, v in top},
        "rule_evidence": ev,
        "applicability_domain": "in_domain" if in_domain else "out_of_domain",
        "applicability_warning": "" if in_domain else "Some features of this pair are outside the training range; low confidence, verify with quantum chemistry or experiment",
        "model": {"method": "Random Forest (40 trees, rule/thermodynamic synthetic labels + closed-shell valence constraint)",
                  "training_pairs": npairs, "per_class": info},
    }


def cmd_explain(args, models, info, npairs):
    # Compare feature means of positive vs negative pairs across all three tasks.
    pairs = build_dataset()
    pos_vecs, neg_vecs = [], []
    for a, b, x, labs in pairs:
        if any(labs.values()):
            pos_vecs.append(x)
        else:
            neg_vecs.append(x)
    def mean_col(vecs, j):
        return sum(v[j] for v in vecs) / len(vecs)
    direction = {}
    for j, name in enumerate(FEATURES):
        mp, mn = mean_col(pos_vecs, j), mean_col(neg_vecs, j)
        if abs(mp - mn) < 1e-9:
            direction[name] = "no significant difference"
        else:
            direction[name] = f"Binding samples {'higher' if mp > mn else 'lower'} (mean {mp:.2f} vs {mn:.2f}）"
    return {
        "method": "Random Forest feature importance and positive/negative sample statistics based on rule/thermodynamic synthetic labels",
        "total_pairs": npairs,
        "positive_pairs": len(pos_vecs), "negative_pairs": len(neg_vecs),
        "overall_feature_importance": [
            {"feature": name, "importance": round(sum(m.importance[j] for m in models.values()) / 3, 3),
             "positive_vs_negative": direction[name]}
            for j, name in enumerate(FEATURES)
        ],
        "per_type_importance": {
            cls: [{"feature": FEATURES[j], "importance": round(m.importance[j], 3)}
                  for j in sorted(range(len(FEATURES)), key=lambda k: -m.importance[k])[:5]]
            for cls, m in models.items()
        },
        "per_class": info,
        "interpretation": [
            "Closed-shell noble gases (He, Ne, Ar) have saturated valence shells: octet_deficit_sum=0 and any_noble_gas=1, so they rarely form stable covalent bonds",
            "Two atoms with incomplete valence shells (octet_deficit_sum>0) tend to form covalent bonds; a larger electronegativity difference increases ionic character",
            "Molecules with unsaturated bonds or radical centers (unsaturation_sum>0 / any_radical=1) are more likely to react",
            "Pairs with complementary hydrogen-bond donors and acceptors (hbond_donor_acceptor=1) favor non-covalent binding, without forming new substances",
        ],
        "caveat": "Labels are generated from built-in rules and thermodynamic data; the model learns a generalization of these rules in feature space and cannot discover new chemistry; use quantum chemistry for out-of-table elements or structures",
    }


def main():
    p = argparse.ArgumentParser(prog="chemo-bind",
        description="Pairwise molecular binding classifier (covalent / reaction / noncovalent / none)")
    sub = p.add_subparsers(dest="cmd", required=True)
    pp = sub.add_parser("predict", help="Predict whether two molecules bind and the binding type")
    pp.add_argument("a", help="Molecule 1, e.g. C, O, CO, H2O")
    pp.add_argument("b", help="Molecule 2, e.g. C, O, CO, H2O")
    pt = sub.add_parser("explain", help="Explain the feature patterns of binding vs. non-binding pairs")
    args = p.parse_args()
    try:
        models, info, npairs = train_models()
        if args.cmd == "predict":
            out = cmd_predict(args, models, info, npairs)
        else:
            out = cmd_explain(args, models, info, npairs)
    except ValueError as e:
        print(json.dumps({"error": str(e)}, ensure_ascii=False, indent=2), file=sys.stderr)
        return 2
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
