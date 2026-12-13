"""Experimental geometry-only adapter; not an upstream ArchiCrop fix.

Preserves the upstream visible midrib length, curvature and organ attachment.
Normalizes ribbon width to the organ's visible area and partitions that SAME
ribbon by cumulative area. Green and senescent pieces therefore meet exactly.
This changes width and senescence-boundary placement, not organ growth dynamics.
"""
# 这个模块只负责把 ArchiCrop 已经长出的叶片画成等面积网格。
# 叶长、弯曲和着生位置沿用原模型。未分配到器官的生长量不会在这里补齐。
import numpy as np
import openalea.plantgl.all as pgl
from openalea.archicrop.leaf import arrange_leaf
from openalea.archicrop.fitting import leaf_element
from openalea.archicrop.geometry import compute_growing_organ_geometry as original_geometry

stats = []


# x、z 是叶片中脉的采样坐标，w 是各点的全宽，单位均为 cm。
# 用每段中脉长度乘以两端平均宽度，得到各段单面梯形面积（cm²）。
def ribbon_area(x, z, w):
    ds = np.hypot(np.diff(x), np.diff(z))
    return ds * (w[:-1] + w[1:]) / 2


def ribbon_mesh(x, z, w):
    if len(x) < 2:
        return None
    # 每个中脉点向两侧各偏移半个叶宽，相邻的两对顶点构成两个三角形。
    p = np.column_stack([np.repeat(x, 2), np.column_stack([-w/2, w/2]).ravel(), np.repeat(z, 2)])
    faces = []
    for i in range(len(x)-1):
        faces.extend([(2*i, 2*i+1, 2*i+3), (2*i, 2*i+3, 2*i+2)])
    f = np.asarray(faces, dtype=int)
    q = p[f]
    # 叶尖宽度可能为零。剔除近乎零面积的三角形，避免导出退化面。
    keep = np.linalg.norm(np.cross(q[:,1]-q[:,0], q[:,2]-q[:,0]), axis=1) > 1e-16
    f = f[keep]
    return pgl.TriangleSet(p.tolist(), f.tolist()) if len(f) else None


# 按绿色面积切分同一条叶片，依次返回基部的绿色网格和尖端的衰老网格。
# 全绿或全衰老时，缺少的那一部分用 None 表示。
def split_ribbon(x, z, w, green_area):
    segment_area = ribbon_area(x, z, w)
    total = float(segment_area.sum())
    if green_area <= 1e-12:
        return None, ribbon_mesh(x, z, w)
    if green_area >= total-1e-12:
        return ribbon_mesh(x, z, w), None
    # 先累加各段面积，找到绿叶与衰老叶的分界所在段 k。target 是该段还需保留的绿色面积。
    cumulative = np.r_[0., np.cumsum(segment_area)]
    k = min(len(segment_area)-1, int(np.searchsorted(cumulative, green_area, side='right')-1))
    target = green_area-cumulative[k]
    distance = float(np.hypot(x[k+1]-x[k], z[k+1]-z[k]))
    # t 是分界点在该段内的相对位置。宽度沿段线性变化，所以面积随 t 呈二次变化。
    # 用二分法求满足目标面积的位置，不能直接用绿叶面积占比当作长度占比。
    lo, hi = 0., 1.
    for _ in range(50):
        t = (lo+hi)/2
        a = distance*(w[k]*t + .5*(w[k+1]-w[k])*t*t)
        if a < target:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    # 两段共用同一个切点和切点宽度，防止分界处出现缝隙或重叠。
    cut = [v[k]+t*(v[k+1]-v[k]) for v in (x,z,w)]
    left = [np.r_[v[:k+1], c] for v,c in zip((x,z,w),cut)]
    right = [np.r_[c,v[k+1:]] for v,c in zip((x,z,w),cut)]
    return ribbon_mesh(*left), ribbon_mesh(*right)


# ArchiCrop 为每个器官调用此函数。茎继续走原几何函数，只有叶片需要面积校正。
def area_consistent_geometry(n, classic=False):
    if not n.label.startswith('Leaf'):
        return original_geometry(n, classic)
    # 每次更新先清除旧的衰老网格，避免上一天的棕色叶段残留。
    n.geometry_senescent = None  # Prevent yesterday's brown mesh surviving.
    # total 包括已经衰老的部分。绿色面积为 total − sen，单位为 cm²。
    total = float(n.visible_leaf_area)
    sen = float(n.senescent_area)
    if total <= 1e-12:
        return None
    if not -1e-8 <= sen <= total+1e-8:
        raise ValueError(f'Invalid leaf areas: total={total}, sen={sen}')
    # 当前方法假设叶片是展开的带状曲面，卷叶需要另外定义面积和网格。
    if n.lrolled != 0:
        raise NotImplementedError('Rolled leaf tubes need their own area convention')
    if n.visible_length <= 0:
        raise ValueError('Positive area without positive visible midrib length')
    # 从原始叶形的副本提取今天已展开的部分，保留中脉形状和叶片倾角。
    shape = arrange_leaf(tuple(np.array(a,copy=True) for a in n.shape),
                         stem_diameter=n.stem_diameter/n.mature_length,
                         inclination=n.inclination)
    shape = (-shape[0], *shape[1:])
    x,z,_,w = leaf_element(shape, n.mature_length, n.visible_length, 0., 1., n.shape_max_width)
    x,z,w = [np.array(v,dtype=float,copy=True) for v in (x,z,w)]
    raw = float(ribbon_area(x,z,w).sum())
    if raw <= 0 or not np.isfinite(raw):
        raise ValueError('Degenerate leaf cannot be area-normalized')
    # 中脉固定时面积与宽度成正比。按目标面积与原始网格面积的比值统一缩放各处叶宽。
    scale = total/raw
    w *= scale
    green, brown = split_ribbon(x,z,w,total-min(total,max(0.,sen)))
    n.geometry_senescent = brown
    # 记录宽度修正倍数。若远离 1，应检查原始叶形和器官面积是否协调。
    stats.append({'visible_cm2':total,'senescent_cm2':sen,'raw_mesh_cm2':raw,'width_factor':scale})
    return green


# 在当前 Python 进程内替换生长模块引用的几何函数，不写入 ArchiCrop 安装目录。
def install():
    import openalea.archicrop.growth as growth
    growth.compute_growing_organ_geometry = area_consistent_geometry


# 独立核算网格面积，结果单位为顶点坐标单位的平方。可用于检查切分前后的面积守恒。
def triangle_area(mesh):
    if mesh is None:
        return 0.
    tess = pgl.Tesselator()
    mesh.apply(tess)
    p = np.array(tess.triangulation.pointList)
    f = np.array(tess.triangulation.indexList,dtype=int)
    q = p[f]
    return float(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2)
