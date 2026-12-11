r"""PHY-169 Stage B: quasi-static loop-pair hysteresis sweep (addendum stageB-addendum-2026-12-10.md).

Reuses fege_overnight.Model unchanged; only adds the static loop-pair drive to evaluate()
and starts relax() from the previous step's state. Resumable: completed solves are replayed
from <run>/steps.jsonl and <run>/states/NNNN.npy.

Usage (from C:\workspace\fege-overnight):
  python phy169_stageB_sweep.py stageB --worker A --runs 48_ring,64_ring,48_ring_slow
  python phy169_stageB_sweep.py stageB\smoke --worker smoke --runs 48_ring --max-solves 3
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np

from fege_overnight import Model, atomic_json, dot, loop_fields, unit

RUN_DIR = Path(__file__).resolve().parent/"run"
I_MAX = 900.0          # mA
MAXITER = 3000
RADIUS_JUMP_NM = 10.0
SECTOR_JUMP = 3
SECTOR_MATCH = 2
RUNS = {
    "48_ring": (48, 27, "48_ring", 30.0),
    "48_string": (48, 27, "48_string", 30.0),
    "64_ring": (64, 36, "64_ring", 30.0),
    "64_string": (64, 36, "64_string", 30.0),
    "48_ring_slow": (48, 27, "48_ring", 15.0),
    "64_ring_slow": (64, 36, "64_ring", 15.0),
}
T0 = time.monotonic()


class DrivenModel(Model):
    """Model with a static loop-pair (odd_radial) drive of current I (mA)."""

    def __init__(self, nx, nz, workers=2):
        super().__init__(nx, nz, workers)
        self.unit_drive = np.array(loop_fields(self)["odd_radial"])   # field per 1 mA
        centre = (self.rho < self.h) & (np.abs(self.xyz[2]) < self.h)
        self.centre_mT_per_mA = float(self.unit_drive[2][centre].mean()*1e3)
        self.drive = np.zeros_like(self.unit_drive)
        self.start = None

    def set_drive(self, current_mA):
        self.drive = current_mA*self.unit_drive

    def evaluate(self, m):
        energy, b = super().evaluate(m)
        energy -= np.sum(dot(m, self.drive))
        return energy, b+self.drive

    def seed(self, include_ring):
        return self.start.copy()


def event(prev, cur):
    reasons = []
    if prev["closed_ring"] != cur["closed_ring"]:
        reasons.append("closed_ring")
    if prev["through_string"] != cur["through_string"]:
        reasons.append("through_string")
    if abs(prev["reversed_sectors"]-cur["reversed_sectors"]) >= SECTOR_JUMP:
        reasons.append("sectors")
    if (prev["radius_nm"] is None) != (cur["radius_nm"] is None):
        reasons.append("radius_defined")
    elif prev["radius_nm"] is not None and abs(prev["radius_nm"]-cur["radius_nm"]) >= RADIUS_JUMP_NM:
        reasons.append("radius_jump")
    return reasons


def matches(a, b):
    if a["closed_ring"] != b["closed_ring"] or a["through_string"] != b["through_string"]:
        return False
    if abs(a["reversed_sectors"]-b["reversed_sectors"]) > SECTOR_MATCH:
        return False
    if (a["radius_nm"] is None) != (b["radius_nm"] is None):
        return False
    return a["radius_nm"] is None or abs(a["radius_nm"]-b["radius_nm"]) < RADIUS_JUMP_NM


class SmokeStop(Exception):
    pass


class Sweep:
    def __init__(self, out, name, progress, max_solves=None):
        nx, nz, state, self.dI = RUNS[name]
        self.name, self.dir, self.progress, self.max_solves = name, out/name, progress, max_solves
        (self.dir/"states").mkdir(parents=True, exist_ok=True)
        self.model = DrivenModel(nx, nz)
        self.m0 = unit(np.load(RUN_DIR/f"{state}.npy").astype(np.float32).astype(np.float64))
        self.steps_path = self.dir/"steps.jsonl"
        self.cache = []
        if self.steps_path.exists():
            for line in self.steps_path.read_text(encoding="utf-8").splitlines():
                try:
                    rec = json.loads(line)
                except ValueError:
                    break   # truncated last line from an interrupted write
                if rec.get("seq") != len(self.cache):
                    break
                self.cache.append(rec)
            # rewrite the log to the validated prefix so appends stay aligned with seq
            self.steps_path.write_text("".join(json.dumps(r)+"\n" for r in self.cache), encoding="utf-8")
        self.seq = 0
        self.events = []
        self.info = dict(run=name, status="running", nx=nx, nz=nz, start_state=f"{state}.npy",
                         coarse_mA=self.dI, fine_mA=self.dI/5, I_max_mA=I_MAX, maxiter=MAXITER,
                         centre_mT_per_mA=self.model.centre_mT_per_mA)

    def log(self, entry):
        self.progress.write(json.dumps(dict(run=self.name, wall_s=time.monotonic()-T0, **entry))+"\n")

    def solve(self, current, m_prev, branch, phase):
        seq = self.seq
        state_file = self.dir/"states"/f"{seq:04d}.npy"
        if seq < len(self.cache) and state_file.exists():
            rec = self.cache[seq]
            assert abs(rec["I_mA"]-current) < 1e-9 and rec["branch"] == branch and rec["phase"] == phase, (rec, current)
            m = unit(np.load(state_file).astype(np.float64))
        else:
            if self.max_solves is not None and seq >= self.max_solves:
                raise SmokeStop()
            self.model.set_drive(current)
            self.model.start = m_prev
            t = time.monotonic()
            m, entry = self.model.relax(True, MAXITER, lambda e: None)
            m32 = m.astype(np.float32)
            np.save(state_file, m32)
            m = unit(m32.astype(np.float64))
            rec = dict(seq=seq, branch=branch, phase=phase, I_mA=current,
                       B_c_mT=current*self.model.centre_mT_per_mA,
                       iterations=entry["iteration"], converged=entry["converged"],
                       rms_mT=entry["rms_mT"], peak_mT=entry["peak_mT"], energy_J=entry["energy_J"],
                       mean_mz=float(m[2].mean()), geometry=entry["geometry"],
                       solve_s=time.monotonic()-t)
            with self.steps_path.open("a", encoding="utf-8") as f:
                f.write(json.dumps(rec)+"\n")
            self.log(dict(kind="solve", **{k: rec[k] for k in ("seq", "branch", "phase", "I_mA", "iterations", "converged", "solve_s")},
                          closed_ring=rec["geometry"]["closed_ring"], through_string=rec["geometry"]["through_string"],
                          radius_nm=rec["geometry"]["radius_nm"]))
        self.seq += 1
        return m, rec

    def branch(self, name, grid, m, prev):
        desc = {}
        for current in grid:
            m_new, rec = self.solve(current, m, name, "coarse")
            reasons = event(prev["geometry"], rec["geometry"])
            if reasons:
                mf, gprev, found = m, prev, False
                step = (current-prev["I_mA"])/5
                for j in range(1, 6):
                    fine_current = current if j == 5 else prev["I_mA"]+j*step
                    mf, rf = self.solve(fine_current, mf, name, "fine")
                    rs = event(gprev["geometry"], rf["geometry"])
                    if rs:
                        found = True
                        self.events.append(dict(branch=name, I_mA=fine_current, B_c_mT=rf["B_c_mT"], reasons=rs,
                                                coarse_reasons=reasons, interval=[prev["I_mA"], current]))
                    gprev = rf
                if not found:
                    self.events.append(dict(branch=name, I_mA=current, B_c_mT=rec["B_c_mT"], reasons=reasons,
                                            interval=[prev["I_mA"], current], event_not_reproduced_at_fine_step=True))
                m, prev = mf, gprev
            else:
                m, prev = m_new, rec
            desc[current] = prev["geometry"]
        return m, prev, desc

    def run(self):
        m, rec0 = self.solve(0.0, self.m0, "up", "coarse")
        n = int(round(I_MAX/self.dI))
        up_grid = [k*self.dI for k in range(1, n+1)]
        down_grid = [k*self.dI for k in range(n-1, -1, -1)]
        m, top, up = self.branch("up", up_grid, m, rec0)
        up[0.0] = rec0["geometry"]
        m, _, down = self.branch("down", down_grid, m, top)
        self.extract(up, down)
        self.info["status"] = "complete"
        atomic_json(self.dir/"run.json", self.info)

    def extract(self, up, down):
        c = self.model.centre_mT_per_mA
        real = [e for e in self.events if not e.get("event_not_reproduced_at_fine_step")]
        ups = [e for e in real if e["branch"] == "up"]
        self.info.update(events=self.events, n_solves=self.seq,
                         unconverged=sum(not r["converged"] for r in self._records()))
        if not ups:
            self.info.update(B_up_mA=None, B_down_mA=None, loop="no_switch_up_to_I_max")
            return
        b_up = ups[0]["I_mA"]
        rejoin = None
        for current in sorted(down, reverse=True):
            if current < b_up and matches(down[current], up[current]):
                rejoin = current
                break
        if rejoin is None:
            self.info.update(B_up_mA=b_up, B_up_mT=b_up*c, B_down_mA=None, loop="irreversible_in_range")
            return
        inside = [e for e in real if e["branch"] == "down" and rejoin <= e["I_mA"] < rejoin+self.dI]
        flag = None
        if inside:
            b_down = min(inside, key=lambda e: e["I_mA"])["I_mA"]
        else:
            b_down, flag = rejoin, "continuous_rejoin"
        self.info.update(B_up_mA=b_up, B_up_mT=b_up*c, B_down_mA=b_down, B_down_mT=b_down*c,
                         width_mT=(b_up-b_down)*c, rejoin_point_mA=rejoin, flag=flag, loop="closed")

    def _records(self):
        return [json.loads(x) for x in self.steps_path.read_text(encoding="utf-8").splitlines() if x.strip()]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--worker", required=True)
    p.add_argument("--runs", required=True)
    p.add_argument("--max-solves", type=int)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    status_path = a.out/f"worker_{a.worker}.json"
    runs = a.runs.split(",")
    status = dict(status="running", worker=a.worker, queue=runs, done=[], pid=None)
    import os
    status["pid"] = os.getpid()
    atomic_json(status_path, status)
    with (a.out/f"progress_{a.worker}.jsonl").open("a", encoding="utf-8", buffering=1) as progress:
        for name in runs:
            run_json = a.out/name/"run.json"
            if run_json.exists() and json.loads(run_json.read_text(encoding="utf-8")).get("status") == "complete":
                status["done"].append(name)
                continue
            status["current"] = name
            atomic_json(status_path, status)
            progress.write(json.dumps(dict(run=name, kind="run_start", wall_s=time.monotonic()-T0))+"\n")
            sweep = Sweep(a.out, name, progress, a.max_solves)
            try:
                sweep.run()
            except SmokeStop:
                sweep.info["status"] = "smoke_stopped"
                atomic_json(sweep.dir/"run.json", sweep.info)
                progress.write(json.dumps(dict(run=name, kind="smoke_stop", solves=sweep.seq))+"\n")
                break
            except ArithmeticError as err:
                sweep.info.update(status="error", error=str(err), failed_seq=sweep.seq)
                atomic_json(sweep.dir/"run.json", sweep.info)
            progress.write(json.dumps(dict(run=name, kind="run_end", status=sweep.info["status"],
                                           wall_s=time.monotonic()-T0))+"\n")
            status["done"].append(name)
            del sweep
        status["current"] = None
        status["status"] = "complete" if a.max_solves is None else "smoke_done"
        atomic_json(status_path, status)
        progress.write(json.dumps(dict(kind="worker_complete", worker=a.worker, wall_s=time.monotonic()-T0))+"\n")
    print(f"WORKER {a.worker} COMPLETE", flush=True)


if __name__ == "__main__":
    main()
