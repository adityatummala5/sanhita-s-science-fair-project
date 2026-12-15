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
if __name__ == "__main__":
    n = sys.argv[1]
    print(base64.b64encode(json.dumps(init[n], indent=1).encode()).decode())
def P(d, n=8, case=None, jid=None, after=None):
    c = f" --case {case}" if case else ""
    return {"id": jid or f"prep_{d}" + (f"_{case.split('/')[-2]}" if case else ""), "cores": n, "after": after or [],
            "cmd": f"cd /workspace/dentiflow/cfd && PYTHONUNBUFFERED=1 ../.venv/bin/python seeds.py --design {d} --prepare {n}{c}"}
