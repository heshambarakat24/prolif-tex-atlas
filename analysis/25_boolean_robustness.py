#!/usr/bin/env python3
"""
Structural and mechanistic robustness analysis of the reduced Boolean model.

Reimplements the 45-node rule set of Table 1 independently of GINsim, reproduces
the eight published stable states, and reports:
  1. attractor count and behavioural redundancy over the complete 2^11 input space
  2. groups of components that are indistinguishable in every stable state
  3. stable states under alternative wirings of the cMYC node
  4. stable states under loss of function of p53, p21 and p27Kip1
  5. the minimal set of regulatory routes whose simultaneous removal restores
     proliferative output under isolated cytokine pressure

Usage:  python3 25_boolean_robustness.py            # writes boolean_robustness_results.txt
"""
import itertools, collections, re, sys

INPUTS = ["IFNg","TGFb","JAKSTAT3_Pressure","TNFa","CTLA4","PD1","TCR","CD28",
          "TNFRSF9","Low_Energy","Replication_Stress_Input"]

RULES = {
 "IFN_Response":         "IFNg",
 "TGFb_SMAD":            "TGFb",
 "STAT3":                "JAKSTAT3_Pressure",
 "Inflammatory_Pressure":"STAT3 or IFN_Response or TGFb_SMAD or (TNFa and NFkB)",
 "p21":                  "p53 or TGFb_SMAD",
 "p53":                  "Inflammatory_Pressure",
 "NFkB":                 "(TCR_Module and CD28 and not CTLA4) or TNFa or TNFRSF9",
 "TCR_Module":           "TCR",
 "AKT":                  "((TCR_Module and CD28 and not CTLA4) or TNFRSF9) and not AMPK and not (PD1 and not TNFRSF9)",
 "NFAT":                 "TCR_Module",
 "E2F1":                 "(not RB) and (CyclinD1 or CyclinE)",
 "CyclinD1":             "cMYC and not p21",
 "RB":                   "not (CyclinD1 or CyclinE)",
 "MAPK_Module":          "(TCR_Module or TNFRSF9) and not (PD1 and not TNFRSF9)",
 "CyclinE":              "cMYC and E2F1 and not p21 and not p27Kip1",
 "cMYC":                 "(TORC1 or MAPK_Module) and not Inflammatory_Pressure",
 "FOXO":                 "AMPK or ((PD1 or CTLA4) and not AKT) or TGFb_SMAD",
 "Metabolic_Competence": "TORC1 and cMYC and not AMPK",
 "p27Kip1":              "FOXO or TGFb_SMAD",
 "G1S_Entry":            "E2F1 and Metabolic_Competence and not p21 and not p27Kip1",
 "Exhaustion":           "PD1 and NFAT",
 "AMPK":                 "Low_Energy",
 "TORC1":                "AKT and not AMPK",
 "Cdc25C":               "G1S_Entry and not CHK1",
 "CyclinB":              "G1S_Entry",
 "CDK1":                 "G1S_Entry and CyclinB and Cdc25C and not Wee1",
 "FoxM1":                "CDK1",
 "Mitotic_Commitment":   "G1S_Entry and CDK1 and Plk1 and not CHK1",
 "Proliferation":        "Mitotic_Commitment",
 "Plk1":                 "FoxM1",
 "Wee1":                 "CHK1 and not Plk1",
 "CHK1":                 "ATR",
 "ATR":                  "Replication_Stress",
 "Replication_Stress":   "G1S_Entry and (Replication_Stress_Input or Inflammatory_Pressure)",
}
READOUTS = ["Exhaustion","Metabolic_Competence","G1S_Entry","Mitotic_Commitment","Proliferation"]
TOKEN, KW = re.compile(r"[A-Za-z_][A-Za-z0-9_]*"), {"and","or","not"}
deps = lambda e: {t for t in TOKEN.findall(e) if t not in KW}

def feedback_vertex_set(rules):
    g = {n: deps(e) & set(rules) for n, e in rules.items()}
    fvs = []
    def cyclic(graph):
        st = {}
        def dfs(u):
            st[u] = 1
            for v in graph.get(u, ()):
                if st.get(v) == 1 or (st.get(v) is None and dfs(v)): return True
            st[u] = 2; return False
        return any(st.get(n) is None and dfs(n) for n in graph)
    while cyclic(g):
        sc = {n: len(g[n]) + sum(n in v for v in g.values()) for n in g}
        p = max(sc, key=lambda n: (sc[n], n)); fvs.append(p); g.pop(p)
        for v in g.values(): v.discard(p)
    return fvs

def stable_states(rules, inputs, fixed=None):
    """Every fixed point of `rules` for one input assignment; `fixed` pins nodes."""
    fixed = dict(fixed or {})
    free = [n for n in feedback_vertex_set(rules) if n not in fixed]
    known, rest, order = set(INPUTS) | set(free) | set(fixed), \
                         [n for n in rules if n not in free and n not in fixed], []
    while rest:
        for n in list(rest):
            if deps(rules[n]) <= known | {n}:
                order.append(n); known.add(n); rest.remove(n); break
        else:
            raise RuntimeError("unresolved cycle: %s" % rest)
    out = []
    for combo in itertools.product([False, True], repeat=len(free)):
        st = dict(inputs); st.update(fixed); st.update(dict(zip(free, combo)))
        for n in order: st[n] = bool(eval(rules[n], {}, st))
        if all(bool(eval(rules[n], {}, st)) == st[n] for n in rules if n not in fixed):
            if st not in out: out.append(st)
    return out

SCENARIOS = {
 0: ("Resting baseline", []),
 1: ("Activated non-exhausted", ["TCR","CD28"]),
 2: ("Prolif-Tex-like", ["TCR","CD28","PD1","TNFRSF9"]),
 3: ("NonProlif-Tex-like", ["TCR","CD28","PD1","CTLA4","TNFa","IFNg","TGFb","JAKSTAT3_Pressure"]),
 4: ("Replication stress in the Prolif-Tex-like background",
     ["TCR","CD28","PD1","TNFRSF9","Replication_Stress_Input"]),
 5: ("JAK-STAT3 pressure in the Prolif-Tex-like background",
     ["TCR","CD28","PD1","TNFRSF9","JAKSTAT3_Pressure"]),
 6: ("TNFRSF9 withdrawal", ["TCR","CD28","PD1"]),
 7: ("CHK1 inactive in the Scenario 4 background",
     ["TCR","CD28","PD1","TNFRSF9","Replication_Stress_Input"]),
}
SCEN_FIXED = {7: {"CHK1": False}}
inp_of = lambda s: {k: k in SCENARIOS[s][1] for k in INPUTS}

def readout(rules, scen, extra_fixed=None):
    fx = dict(SCEN_FIXED.get(scen) or {}); fx.update(extra_fixed or {})
    ss = stable_states(rules, inp_of(scen), fx or None)
    assert len(ss) == 1, "scenario %d gave %d stable states" % (scen, len(ss))
    return [int(ss[0][k]) for k in READOUTS]

def main(out=sys.stdout):
    p = lambda *a: print(*a, file=out)
    p("1. REPRODUCTION OF THE PUBLISHED STABLE STATES\n")
    p("   Sc  " + "  ".join(k[:20].rjust(20) for k in READOUTS))
    base = {s: readout(RULES, s) for s in SCENARIOS}
    for s in SCENARIOS:
        p(f"   {s}   " + "  ".join(str(v).rjust(20) for v in base[s]))

    p("\n2. ATTRACTORS AND BEHAVIOURAL REDUNDANCY OVER THE COMPLETE INPUT SPACE\n")
    states, per = [], collections.Counter()
    for c in itertools.product([False, True], repeat=len(INPUTS)):
        ss = stable_states(RULES, dict(zip(INPUTS, c)))
        per[len(ss)] += 1; states.extend(ss)
    p(f"   input combinations: {sum(per.values())}")
    p(f"   stable states per input combination: {dict(per)}")
    sig = collections.defaultdict(list)
    for n in RULES: sig[tuple(s[n] for s in states)].append(n)
    p(f"   distinct behaviours among the 34 regulated components: {len(sig)}")
    p(f"   distinct behaviours among all 45 components: {len(sig) + len(INPUTS)}")
    p("\n   components indistinguishable in every stable state:")
    for g in sorted((v for v in sig.values() if len(v) > 1), key=len, reverse=True):
        p(f"     ({len(g)}) " + ", ".join(sorted(g)))
    cnt = collections.Counter((int(s["Metabolic_Competence"]), int(s["G1S_Entry"]),
                               int(s["Proliferation"])) for s in states)
    p("\n   partition of the input space by output:")
    for k, v in sorted(cnt.items()):
        p(f"     Metabolic_Competence={k[0]} G1S_Entry={k[1]} Proliferation={k[2]}: {v}")

    p("\n3. ALTERNATIVE WIRINGS OF cMYC\n")
    rw = lambda **o: {**RULES, **o}
    variants = {
      "inflammatory inhibition of cMYC deleted": rw(cMYC="TORC1 or MAPK_Module"),
      "STAT3 moved out of Inflammatory_Pressure and made a cMYC activator":
          rw(Inflammatory_Pressure="IFN_Response or TGFb_SMAD or (TNFa and NFkB)",
             cMYC="(TORC1 or MAPK_Module or STAT3) and not Inflammatory_Pressure"),
      "STAT3 retained in Inflammatory_Pressure and added as a cMYC activator":
          rw(cMYC="(TORC1 or MAPK_Module or STAT3) and not Inflammatory_Pressure"),
      "both changes combined": rw(Inflammatory_Pressure="IFN_Response or TGFb_SMAD or (TNFa and NFkB)",
                                  cMYC="TORC1 or MAPK_Module or STAT3"),
    }
    for name, r in variants.items():
        ch = [s for s in SCENARIOS if readout(r, s) != base[s]]
        p(f"   {name}")
        p(f"     scenarios altered: {ch if ch else 'none'}")
        for s in ch:
            p(f"       Scenario {s}: {dict(zip(READOUTS, base[s]))}")
            p(f"              ->   {dict(zip(READOUTS, readout(r, s)))}")

    p("\n4. LOSS OF FUNCTION IN THE p53/p21/p27 BRANCH\n")
    for lab, fx in [("p21", {"p21": False}), ("p27Kip1", {"p27Kip1": False}),
                    ("p53", {"p53": False}),
                    ("p21 and p27Kip1", {"p21": False, "p27Kip1": False})]:
        ch = [s for s in SCENARIOS if readout(RULES, s, fx) != base[s]]
        n = sum(1 for c in itertools.product([False, True], repeat=len(INPUTS))
                if stable_states(RULES, dict(zip(INPUTS, c)))[0]["Proliferation"]
                != stable_states(RULES, dict(zip(INPUTS, c)), fx)[0]["Proliferation"])
        p(f"   {lab} fixed inactive: scenarios altered {ch if ch else 'none'}; "
          f"Proliferation altered in {n} of 2048 input combinations")

    p("\n5. MINIMAL REMOVALS RESTORING PROLIFERATION UNDER ISOLATED CYTOKINE PRESSURE\n")
    d = {k: k in ["TCR","CD28","PD1","TNFRSF9","TNFa","IFNg","TGFb","JAKSTAT3_Pressure"]
         for k in INPUTS}
    routes = {
      "A inflammatory inhibition of cMYC": ("rule", "cMYC", "TORC1 or MAPK_Module"),
      "B p21": ("fix", "p21", False),
      "C p27Kip1": ("fix", "p27Kip1", False),
      "D Inflammatory_Pressure to Replication_Stress":
          ("rule", "Replication_Stress", "G1S_Entry and Replication_Stress_Input"),
    }
    names, minimal = list(routes), []
    for r in range(len(names) + 1):
        for sub in itertools.combinations(names, r):
            rules, fx = dict(RULES), {}
            for n in sub:
                kind, node, val = routes[n]
                (rules if kind == "rule" else fx).__setitem__(node, val)
            s = stable_states(rules, d, fx or None)[0]
            if s["Proliferation"] and not any(set(x) < set(sub) for x in minimal):
                minimal.append(sub)
            if r <= 1 or s["Proliferation"]:
                p(f"   removed: {', '.join(x[0] for x in sub) or 'nothing':12s} "
                  f"G1S_Entry={int(s['G1S_Entry'])} Proliferation={int(s['Proliferation'])}")
    p(f"\n   minimal sufficient removal sets: "
      f"{[tuple(x[0] for x in s) for s in minimal]}")
    p("\n   Each route is individually sufficient to maintain the arrest.")

if __name__ == "__main__":
    with open("boolean_robustness_results.txt", "w") as fh:
        main(fh)
    main()
