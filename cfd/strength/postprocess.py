#!/usr/bin/env python3
"""Strain and stress statistics for one finished crown_fea.py run, plus a map of the plastic
strain on the crown after expansion.

The single highest nodal value of plastic strain sits at the crown apex and depends on the
mesh, so the summary also gives the 99th percentile and the share of metal volume strained
past the fracture strain, which are steadier measures.

Run from cfd/:  python3 strength/postprocess.py <run folder> [<run folder> ...]
Writes <run folder>/strain.json and <run folder>/peeq_crown.png.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import crown_fea as cf


def read_inp(path):
    X, E, mode = {}, [], None
    for line in open(path):
        if line.startswith("*"):
            u = line.upper()
            mode = "N" if u.startswith("*NODE") and not (u.startswith("*NODE PRINT") or u.startswith("*NODE FILE")) else ("E" if u.startswith("*ELEMENT") else None)
            continue
        p = line.split(",")
        if mode == "N":
            X[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
        elif mode == "E":
            E.append([int(v) for v in p[1:11]])
    return X, np.array(E)


def read_frd_timed(path):
    """Like crown_fea.read_frd, with the analysis time of each block."""
    out, cur, name, tm = [], None, None, None
    for line in open(path):
        if line.startswith("  100C"):
            tm = float(line[12:25])
        elif line.startswith(" -4"):
            name = line[5:13].strip(); cur = {}
        elif line.startswith(" -1") and cur is not None:
            nid = int(line[3:13]); n = (len(line.rstrip()) - 13) // 12
            cur[nid] = [float(line[13 + 12 * i:25 + 12 * i]) for i in range(n)]
        elif line.startswith(" -3") and cur is not None:
            out.append((name, tm, cur)); cur = None
    return out


def main(wd):
    X, E = read_inp(os.path.join(wd, "full.inp"))
    ids = np.array(sorted(X)); pos = {n: i for i, n in enumerate(ids)}; P = np.array([X[n] for n in ids])
    # volume share of every node: each tetrahedron's volume split evenly over its 10 nodes
    c = np.vectorize(pos.get)(E)
    v6 = np.abs(np.einsum("ij,ij->i", np.cross(P[c[:, 1]] - P[c[:, 0]], P[c[:, 2]] - P[c[:, 0]]), P[c[:, 3]] - P[c[:, 0]]))
    w = np.zeros(len(ids)); np.add.at(w, c.ravel(), np.repeat(v6 / 6 / 10, 10))
    blocks = read_frd_timed(os.path.join(wd, "full.frd"))
    res = {}
    for label, t_end in (("crimp", 1.0), ("expand", 2.0), ("release", 3.0), ("crush", None)):
        pe = [b for b in blocks if b[0].startswith("PE") and (t_end is None or abs(b[1] - t_end) < 1e-6)]
        st = [b for b in blocks if b[0].startswith("STRESS") and (t_end is None or abs(b[1] - t_end) < 1e-6)]
        if not pe:
            continue
        pe, st = pe[-1][2], st[-1][2]
        e = np.array([pe.get(n, [0.0])[0] for n in ids]); vm = np.array([cf.vonmises(st[n]) if n in st else 0.0 for n in ids])
        order = np.argsort(e); cw = np.cumsum(w[order]) / w.sum()
        res[label] = dict(time=float(t_end if t_end is not None else blocks[-1][1]), peeq_max=float(e.max()),
                          peeq_p99_volume=float(e[order][np.searchsorted(cw, 0.99)]),
                          peeq_p999_volume=float(e[order][np.searchsorted(cw, 0.999)]),
                          volume_pct_over_fracture_strain=float(100 * w[e > cf.FRACTURE_TRUE_STRAIN].sum() / w.sum()),
                          volume_pct_yielded=float(100 * w[e > 1e-4].sum() / w.sum()),
                          vm_max_MPa=float(vm.max()), vm_p99_volume_MPa=float(vm[np.argsort(vm)][np.searchsorted(np.cumsum(w[np.argsort(vm)]) / w.sum(), 0.99)]),
                          peak_at_mm=[float(v) for v in P[e.argmax()]])
        if label == "expand":
            import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
            sel = (P[:, 0] < 0.16) & (P[:, 1] < 0.22)
            # keep the largest strain over the thickness at each (x, s) point
            key = np.round(P[sel, :2], 5); ee = e[sel]
            d = {}
            for k_, v_ in zip(map(tuple, key), ee):
                if v_ > d.get(k_, -1): d[k_] = v_
            xy = np.array(list(d)); val = np.array(list(d.values()))
            fig, ax = plt.subplots(figsize=(3.2, 3.6))
            sc = ax.scatter(xy[:, 1] * 1000, xy[:, 0] * 1000, c=val, s=3, cmap="magma_r", vmin=0, vmax=0.6, linewidths=0)
            ax.set_aspect("equal"); ax.axis("off")
            np.savez_compressed(os.path.join(wd, "peeq_crown.npz"), xy=xy, peeq=val)
            plt.savefig(os.path.join(wd, "peeq_crown.png"), dpi=220, bbox_inches="tight", transparent=True); plt.close(fig)
    json.dump(res, open(os.path.join(wd, "strain.json"), "w"), indent=1)
    print(wd, json.dumps({k: {kk: round(vv, 3) if isinstance(vv, float) else vv for kk, vv in v.items()} for k, v in res.items()}, indent=0))


if __name__ == "__main__":
    for wd in sys.argv[1:]:
        main(wd)
