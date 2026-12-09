"""Detector coverage on a periodic survey tile, with explicit focal-plane units.

WFST dimensions originate in WFST_Dither/position_unit_gen.py. This geometric
rasterization replaces its mutable padded arrays; it is not pixel-identical.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Camera:
    rectangles_mm: tuple  # (left, bottom, width, height)
    period_mm: tuple
    radius_mm: float
    mm_per_arcsec: float

    def __post_init__(self):
        rect = np.asarray(self.rectangles_mm, dtype=float)
        if rect.ndim != 2 or rect.shape[1] != 4 or not len(rect) or not np.isfinite(rect).all() or (rect[:, 2:] <= 0).any():
            raise ValueError('Camera rectangles require finite x, y, positive width and height')
        scale = np.asarray((*self.period_mm, self.radius_mm, self.mm_per_arcsec), dtype=float)
        if len(self.period_mm) != 2 or not np.isfinite(scale).all() or (scale <= 0).any():
            raise ValueError('Camera periods, radius and plate scale must be positive finite values')

    @classmethod
    def wfst(cls):
        x, y = 92.16, 92.32
        abc, de, ghi = 2*x+y+2*4.86, 2*y+x+2*4.86, 3*x+2*2.04
        adg, beh = 2*y+x+4.86+4.97, 2*y+x+4.86+7.90
        xs = [-abc/2, -y/2, y/2+4.86, -de/2, -x/2, x/2+4.86, -ghi/2, -x/2, x/2+2.04]
        ys = [-(adg-y-7.90-43.075), -(beh-43.075-7.90-y), -(adg-y-7.90-43.075),
              -(x+4.97-43.075-7.90), -(y-43.075), -(x+4.97-43.075-7.90),
              43.075+7.90, 43.075+7.90, 43.075+7.90]
        rotated = {1, 3, 5}
        rectangles = tuple((xs[i], ys[i], y if i in rotated else x, x if i in rotated else y) for i in range(9))
        return cls(rectangles, (280.56, 286.63), 162., .03)

    def raster(self, shape=(256, 256)):
        """Count detectors across neighboring tiles at fixed cell centers.

        Real overlap contributes more than one visit. Radius clips active CCDs.
        This is an interior, periodic survey model, not a finite sky-area model.
        """
        if len(shape) != 2 or any(isinstance(n, bool) or int(n) != n or n < 2 for n in shape):
            raise ValueError('Raster shape must contain two integers >= 2')
        ny, nx = map(int, shape)
        if nx*ny > 16_000_000:
            raise ValueError('Raster exceeds 16 million cells')
        px, py = self.period_mm
        x = ((np.arange(nx)+.5)/nx-.5)*px
        y = ((np.arange(ny)+.5)/ny-.5)*py
        counts = np.zeros((ny,nx), dtype=np.int32)
        rx, ry = int(np.ceil(self.radius_mm/px))+1, int(np.ceil(self.radius_mm/py))+1
        for ix in range(-rx, rx+1):
            for iy in range(-ry, ry+1):
                xx, yy = x[None,:]-ix*px, y[:,None]-iy*py
                circle = xx*xx+yy*yy <= self.radius_mm**2
                for left,bottom,width,height in self.rectangles_mm:
                    counts += circle & (xx>=left) & (xx<left+width) & (yy>=bottom) & (yy<bottom+height)
        return counts


def pattern_array(offsets):
    p = np.asarray(offsets, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or not len(p) or not np.isfinite(p).all():
        raise ValueError('Offsets must be a nonempty finite N x 2 array')
    return p


def coverage(mask, offsets):
    """Sum translated numeric tile masks; offsets are x/y tile fractions.

    Positive x translates detector coverage right; positive y translates up.
    Shifts round to the nearest raster cell. Input arrays are never modified.
    """
    m = np.asarray(mask)
    if m.ndim != 2 or min(m.shape) < 2 or not np.isfinite(m).all() or (m<0).any() or not np.equal(m,np.floor(m)).all():
        raise ValueError('Mask must be a nonnegative integer 2-D count array')
    p = pattern_array(offsets)
    if float(m.max())*len(p) > np.iinfo(np.int64).max:
        raise ValueError('Exposure count overflow')
    m = m.astype(np.int64, copy=False)
    total = np.zeros(m.shape, dtype=np.int64)
    for x,y in p:
        sx,sy = np.rint(np.remainder([x,y],1)*[m.shape[1],m.shape[0]]).astype(int)
        total += np.roll(m, (sy,sx), axis=(0,1))
    return total


def metrics(counts, target_depth=1):
    if isinstance(target_depth,bool) or int(target_depth)!=target_depth or target_depth<1:
        raise ValueError('Target depth must be a positive integer')
    c=np.asarray(counts)
    if c.ndim!=2 or not c.size or not np.isfinite(c).all() or (c<0).any():
        raise ValueError('Invalid coverage raster')
    levels,n=np.unique(c,return_counts=True)
    return dict(mean=float(c.mean()),std=float(c.std()),minimum=int(c.min()),maximum=int(c.max()),
                uncovered_fraction=float(np.mean(c==0)),target_depth=int(target_depth),
                at_least_target_fraction=float(np.mean(c>=target_depth)),
                histogram={str(int(k)):int(v) for k,v in zip(levels,n)},cells=int(c.size))


def focal_offsets_arcsec(offsets, camera, position_angle_deg=0):
    """Convert tile fractions to local east/north offsets; PA rotates +x to north."""
    p=pattern_array(offsets)*np.asarray(camera.period_mm)/camera.mm_per_arcsec
    if not np.isfinite(position_angle_deg):raise ValueError('Position angle must be finite')
    a=np.deg2rad(position_angle_deg)
    return p @ np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
