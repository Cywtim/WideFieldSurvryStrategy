"""Seeded bounded pattern search retaining an explicit baseline."""
import numpy as np
from .dither_model import pattern_array, coverage, metrics


def optimize(mask, baseline, *, target_depth=1, iterations=200, seed=0, max_offset=.5):
    """Random-search / local-search mixture on a fixed raster, first visit anchored.

    Lexicographic objective: fewer pixels below target depth, fewer uncovered
    pixels, then smaller variance. Returns a heuristic candidate, not an optimum
    certificate. All candidates have the same exposure count as the baseline.
    """
    base=pattern_array(baseline).copy()
    if not isinstance(iterations,int) or isinstance(iterations,bool) or iterations<0:
        raise ValueError('Iterations must be a nonnegative integer')
    if not np.isfinite(max_offset) or max_offset<=0 or (np.abs(base[1:])>max_offset).any():
        raise ValueError('Baseline offsets must lie inside the positive search bound')
    def evaluate(p):
        m=metrics(coverage(mask,p),target_depth)
        return (1-m['at_least_target_fraction'],m['uncovered_fraction'],m['std']),m
    score, before=evaluate(base); best=base.copy(); after=before
    rng=np.random.default_rng(seed)
    for i in range(iterations if len(base)>1 else 0):
        candidate=best.copy()
        if i%5==0:candidate[1:]=rng.uniform(-max_offset,max_offset,candidate[1:].shape)
        else:
            j=rng.integers(1,len(base));candidate[j]=np.clip(candidate[j]+rng.normal(0,max_offset*.15,2),-max_offset,max_offset)
        value,m=evaluate(candidate)
        if value<score:best,score,after=candidate,value,m
    return best,dict(baseline=before,candidate=after,iterations=iterations,seed=seed,max_offset=max_offset,
                     objective=['fraction_below_target_depth','uncovered_fraction','standard_deviation'],
                     global_optimum_proven=False)
