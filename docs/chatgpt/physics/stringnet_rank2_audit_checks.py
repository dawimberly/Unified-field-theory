#!/usr/bin/env python3
"""Reproduce the targeted Stage 1-4 and collapse audit on a local CPU."""
import json
import os
import runpy
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def main():
    with TemporaryDirectory(prefix="rank2-audit-") as scratch:
        for key in ("EM_OUT", "EM2_OUT", "EM3_OUT", "EM4_OUT"):
            os.environ[key] = str(Path(scratch) / key)

        import collapse_gravity_estimates as collapse
        import combined_medium_test as combined
        import emergent_em_test as gp
        import fluid_vortex_photon_test as fluid
        import string_net_photon_test as compact
        import stringnet_gravity_test as tensor

        # ASSUMED separations, pair signs, and disk/grid refinement controls.
        cases = [(0.5, 64, a, b) for a, b in ((1, -1), (1, 1), (2, -1), (2, 1))]
        cases += [(0.25, 64, 1, -1), (0.5, 96, 1, 1)]
        for h, radius, a, b in cases:
            e1, e2 = [
                gp.pair_energy(h, radius, [(a, -d / 2, 0), (b, d / 2, 0)])
                for d in (16, 24)
            ]
            slope = (e2 - e1) / np.log(1.5)
            print("GP: h, R, pair, FITTED slope:", h, radius, (a, b), float(slope), flush=True)
        for eps in (0.001, 0.01):
            gp.stage_spec3d(eps, h=1, T=100)
            summary = json.loads((Path(os.environ["EM_OUT"]) / f"spec3d_eps{eps}.json").read_text())
            error = np.max(abs(np.array(summary["w_meas"]) - summary["w_bog"]))
            transverse = np.mean(summary["PT"]) / np.mean(summary["PL"])
            print("GP spectrum: epsilon, FITTED peak error, DERIVED current ratio:",
                  eps, error, transverse, flush=True)
        compact.linear_spectrum()
        rng = np.random.default_rng(33)
        parity = np.indices((4,) * 4).sum(0) % 2
        a = rng.uniform(-np.pi, np.pi, (4,) + (4,) * 4)
        b = a.copy()
        for field, n_or in ((a, 0), (b, 2)):
            compact.sweep(field, 1.3, np.random.default_rng(41), [parity == 0, parity == 1], n_or=n_or)
        difference = np.max(np.abs(compact.wrap(a - b)))
        print("DERIVED zero versus two reflections:", difference, flush=True)
        assert difference < 1e-12
        for beta in (0.8, 1.3):
            compact.run_mc(4, beta, 50, 150, 1, 7, "cold")
        for amp in (0.05, 2.0):
            compact.realtime(16, amp, T=100)

        for kappa, flow, tag in ((1, 0, "reference"), (0.5, 0, "slow"),
                                 (2, 0, "fast"), (1, 1, "flow")):
            combined.stage_cones(12, 1, kappa, 1, 1, 0, flow, T=100, tag=tag)
        for p in (0, 1):
            combined.stage_slab(128, 1, 1, 1, p, 0.5, wd=12)
        combined.stage_cones(12, 1, 1, 1, 1, 0.6, 0, T=30, tag="charged")
        for size in (16, 24):
            fluid.stage_stueckelberg(size)
            tensor.stage_rank2(size)

        for report in ("string_net_photon_report", "combined_medium_report", "fluid_vs_stringnet_report"):
            runpy.run_module(report, run_name="__main__")
        print(collapse.main())


if __name__ == "__main__":
    main()
