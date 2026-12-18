import json, sys, base64
def F(d, preset, np, after=None, jid=None):
    return {"id": jid or f"{d}_{preset}", "cores": np, "after": after or [],
            "cmd": f"cd /workspace/dentiflow/cfd && ../.venv/bin/python run.py --preset {preset} --mode pulsatile "
                   f"--only {d} --np {np} --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume"}
def S(d, seed, w, out, case=None, extra="", jid=None, after=None, threads_ok=True):
    c = f" --case {case}" if case else ""
    return {"id": jid or f"seed_{out.replace('/','_')}_{d}_{seed}", "cores": 1, "after": after or [], "threads_ok": threads_ok,
            "cmd": f"cd /workspace/dentiflow/cfd && PYTHONUNBUFFERED=1 ../.venv/bin/python seeds.py --design {d} --seeds {seed} --jobs 1 "
                   f"--weight {w} --no-media --out-root {out}{c}{extra}"}
def P(d, n=8, case=None, jid=None, after=None):
    c = f" --case {case}" if case else ""
    return {"id": jid or f"prep_{d}" + (f"_{case.split('/')[-2]}" if case else ""), "cores": n, "after": after or [],
            "cmd": f"cd /workspace/dentiflow/cfd && PYTHONUNBUFFERED=1 ../.venv/bin/python seeds.py --design {d} --prepare {n}{c}"}


init = {
 "m1": [F("bare","medium",8), F("R2_big_round","medium",8), F("H2_round_bigfillet","medium",8), F("F1_rounded","medium",8)]
       + [S("bare",1,w,f"/workspace/timing/W{w}", jid=f"timing_W{w}", after=["bare_medium"], threads_ok=False) for w in (5,6,8)],
 "m2": [F("F2_faired","medium",7), F("H1_hybrid","medium",7), F("T2_long_taper","medium",7), F("O1_17","medium",7),
        F("bare","coarse",2), F("R2_big_round","coarse",2)],
 "s1": [F("bare_hyp3","medium",12), F("R2_big_round_hyp3","medium",12), F("bare_newt","medium",4), F("R2_big_round_newt","medium",4)],
 "s2": [F("bare_emb25","medium",8), F("bare_emb50","medium",8), F("R2_big_round_emb25","medium",8), F("R2_big_round_emb50","medium",8)],
 "f1": [F("bare","fine",32)],
 "f2": [F("R2_big_round","fine",32)],
}


# Run A (16 Dec 2026): third grid "fine5" (5.0 um at the stent) for a three-grid GCI of bare, R2 and O3b_02.
# One 32-vCPU worker per design. No medium t = 1.8 s fields survived step 1, so each worker solves one
# medium cycle (config/c1map.json, runs/medium-pulsatile-c1map/) while it meshes fine5, maps the medium
# t = 0.9 s solution onto fine5 (tools/map_to_fine.py --src-time 0.9) and solves only cycle 2 on fine5.
# The 4 spare cores re-solve the coarse case (O3b_02 had none; bare and R2 get seeds 4 and 5 beside the
# 3 from step 1C).
MC = "/workspace/dentiflow/cfd/results/3_lad_waveform/mesh_convergence/platelets"


def gci_queue(d, coarse_seeds):
    cfd = "cd /workspace/dentiflow/cfd && "
    c1 = f"runs/medium-pulsatile-c1map/{d}"
    src = f"/workspace/src_c1_{d}"
    jobs = [
        F(d, "coarse", 4),
        {"id": f"{d}_fine5_mesh", "cores": 10, "after": [],
         "cmd": cfd + f"../.venv/bin/python run.py --preset fine5 --mode pulsatile --only {d} --np 10 --cycles 2 "
                      f"--snapshots 20 --mesh-only"},
        {"id": f"{d}_medium_c1", "cores": 18, "after": [],
         "cmd": cfd + f"../.venv/bin/python run.py --config config/c1map.json --preset medium --mode pulsatile "
                      f"--only {d} --np 18 --cycles 1 --snapshots 2"},
        {"id": f"{d}_map", "cores": 4, "after": [f"{d}_fine5_mesh", f"{d}_medium_c1"],
         "cmd": cfd + f"rm -rf {src} && mkdir -p {src}/constant {src}/0.9 && cp -r {c1}/constant/polyMesh "
                      f"{c1}/constant/boundaryData {src}/constant/ && cp -r {c1}/system {src}/ && "
                      f"cp {c1}/0.9/U {c1}/0.9/p {src}/0.9/ && "
                      f"../.venv/bin/python tools/map_to_fine.py --fine runs/fine5-pulsatile/{d} --src {src} "
                      f"--src-time 0.9 --np 28"},
        F(d, "fine5", 28, after=[f"{d}_map"]),
    ]
    jobs.append(P(d, 4, case=f"runs/coarse-pulsatile/{d}", jid=f"prep_{d}_coarse",
                  after=[f"{d}_coarse", f"{d}_map"]))   # after the map, so fine5 gets its 28 cores first
    jobs += [S(d, k, 8, f"{MC}/coarse", case=f"runs/coarse-pulsatile/{d}", after=[f"prep_{d}_coarse"],
               jid=f"seed_coarse_{d}_{k}") for k in coarse_seeds]
    case5 = f"runs/fine5-pulsatile/{d}"
    jobs.append(P(d, 20, case=case5, jid=f"prep_{d}_fine5", after=[f"{d}_fine5"]))   # 20 readers for 20 snapshots
    jobs += [S(d, k, 8, f"{MC}/fine5", case=case5, after=[f"prep_{d}_fine5"], jid=f"seed_fine5_{d}_{k}")
             for k in range(1, 6)]
    return jobs


init["g1"] = gci_queue("bare", (4, 5))
init["g2"] = gci_queue("R2_big_round", (4, 5))
init["g3"] = gci_queue("O3b_02", (1, 2, 3, 4, 5))

if __name__ == "__main__":
    n = sys.argv[1]
    print(base64.b64encode(json.dumps(init[n], indent=1).encode()).decode())
