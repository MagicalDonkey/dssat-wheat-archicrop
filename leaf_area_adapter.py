"""Experimental geometry-only adapter; not an upstream ArchiCrop fix.

Preserves the upstream visible midrib length, curvature and organ attachment.
Normalizes ribbon width to the organ's visible area and partitions that SAME
ribbon by cumulative area. Green and senescent pieces therefore meet exactly.
This changes width and senescence-boundary placement, not organ growth dynamics.
"""
import numpy as np
import openalea.plantgl.all as pgl
from openalea.archicrop.leaf import arrange_leaf
from openalea.archicrop.fitting import leaf_element
from openalea.archicrop.geometry import compute_growing_organ_geometry as original_geometry

stats = []


# 把叶片分成若干段，每段面积等于这段中脉长度乘以两端的平均宽度。
def ribbon_area(x, z, w):
    ds = np.hypot(np.diff(x), np.diff(z))
    return ds * (w[:-1] + w[1:]) / 2


def ribbon_mesh(x, z, w):
    if len(x) < 2:
        return None
    p = np.column_stack([np.repeat(x, 2), np.column_stack([-w/2, w/2]).ravel(), np.repeat(z, 2)])
    faces = []
    for i in range(len(x)-1):
        faces.extend([(2*i, 2*i+1, 2*i+3), (2*i, 2*i+3, 2*i+2)])
    f = np.asarray(faces, dtype=int)
    q = p[f]
    keep = np.linalg.norm(np.cross(q[:,1]-q[:,0], q[:,2]-q[:,0]), axis=1) > 1e-16
    f = f[keep]
    return pgl.TriangleSet(p.tolist(), f.tolist()) if len(f) else None


# 从叶基向叶尖累加面积，达到绿色面积的位置就是绿叶和枯叶的分界。
def split_ribbon(x, z, w, green_area):
    segment_area = ribbon_area(x, z, w)
    total = float(segment_area.sum())
    if green_area <= 1e-12:
        return None, ribbon_mesh(x, z, w)
    if green_area >= total-1e-12:
        return ribbon_mesh(x, z, w), None
    cumulative = np.r_[0., np.cumsum(segment_area)]
    k = min(len(segment_area)-1, int(np.searchsorted(cumulative, green_area, side='right')-1))
    target = green_area-cumulative[k]
    distance = float(np.hypot(x[k+1]-x[k], z[k+1]-z[k]))
    # 叶尖比叶片中部窄，面积占一半时长度未必占一半。这里用二分法找切点。
    lo, hi = 0., 1.
    for _ in range(50):
        t = (lo+hi)/2
        a = distance*(w[k]*t + .5*(w[k+1]-w[k])*t*t)
        if a < target:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    cut = [v[k]+t*(v[k+1]-v[k]) for v in (x,z,w)]
    left = [np.r_[v[:k+1], c] for v,c in zip((x,z,w),cut)]
    right = [np.r_[c,v[k+1:]] for v,c in zip((x,z,w),cut)]
    return ribbon_mesh(*left), ribbon_mesh(*right)


def area_consistent_geometry(n, classic=False):
    if not n.label.startswith('Leaf'):
        return original_geometry(n, classic)
    n.geometry_senescent = None  # 先清除前一天的枯叶网格。
    total = float(n.visible_leaf_area)
    sen = float(n.senescent_area)
    if total <= 1e-12:
        return None
    if not -1e-8 <= sen <= total+1e-8:
        raise ValueError(f'Invalid leaf areas: total={total}, sen={sen}')
    if n.lrolled != 0:
        raise NotImplementedError('Rolled leaf tubes need their own area convention')
    if n.visible_length <= 0:
        raise ValueError('Positive area without positive visible midrib length')
    shape = arrange_leaf(tuple(np.array(a,copy=True) for a in n.shape),
                         stem_diameter=n.stem_diameter/n.mature_length,
                         inclination=n.inclination)
    shape = (-shape[0], *shape[1:])
    x,z,_,w = leaf_element(shape, n.mature_length, n.visible_length, 0., 1., n.shape_max_width)
    x,z,w = [np.array(v,dtype=float,copy=True) for v in (x,z,w)]
    raw = float(ribbon_area(x,z,w).sum())
    if raw <= 0 or not np.isfinite(raw):
        raise ValueError('Degenerate leaf cannot be area-normalized')
    # 保持叶长和弯曲形状不变，调整叶宽，让画出的面积等于 ArchiCrop 算出的面积。
    scale = total/raw
    w *= scale
    green, brown = split_ribbon(x,z,w,total-min(total,max(0.,sen)))
    n.geometry_senescent = brown
    stats.append({'visible_cm2':total,'senescent_cm2':sen,'raw_mesh_cm2':raw,'width_factor':scale})
    return green


# 只在本次运行中替换画叶片的函数，不改 ArchiCrop 的生长规则。
def install():
    import openalea.archicrop.growth as growth
    growth.compute_growing_organ_geometry = area_consistent_geometry


def triangle_area(mesh):
    if mesh is None:
        return 0.
    tess = pgl.Tesselator()
    mesh.apply(tess)
    p = np.array(tess.triangulation.pointList)
    f = np.array(tess.triangulation.indexList,dtype=int)
    q = p[f]
    return float(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2)
