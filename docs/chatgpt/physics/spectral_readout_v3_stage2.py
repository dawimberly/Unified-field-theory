"""PHY-128 stage 2: v3 readout on regenerated PHY-127 3D blocks and PHY-126 2D sheets. Usage: python spectral_readout_v3_stage2.py 3d|2d OUT.json"""
import sys, json
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd, spectral_readout_v3 as v3
sd.analyse = v3.analyse_v3          # forked workers inherit the patch
from multiprocessing import Pool
if __name__ == '__main__':
    which, out = sys.argv[1], sys.argv[2]; res = []
    if which == '3d':
        import origami3d_flatfold as of
        jobs = [(tgt, s) for tgt in (10000, 20000) for s in range(3)]
        with Pool(6) as p:
            for rl in p.imap_unordered(of.job, jobs):
                for r in rl: res.append(r); of.show(r)
                json.dump(res, open(out, 'w'), default=float)
    else:
        import origami_flatfold as of
        jobs = []
        for tgt in (10000, 30000):
            for s in range(5): jobs += [('fold', tgt, s), ('nullA', tgt, s), ('nullB', tgt, s)]
            jobs += [('crease', tgt, s) for s in range(2)]
        with Pool(3) as p:
            for r in p.imap_unordered(of.job, jobs):
                res.append(r); of.show(r); json.dump(res, open(out, 'w'), default=float)
