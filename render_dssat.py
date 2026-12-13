"""Daily Blender animation of the DSSAT-driven wheat meshes."""
from pathlib import Path
import bpy,datetime as dt,json,csv
import numpy as np
from mathutils import Vector
import os
# 本脚本由 Blender 的 Python 执行。上一步已经算好逐日几何，这里负责显示和渲染。
B=Path(os.environ["DSSAT_RUN_DIR"]).resolve();OUT=B/'renders';OUT.mkdir(exist_ok=True)
# 日期范围固定为本次试验期。换数据时也要检查下方默认打开的日期和三张静帧日期。
START=dt.date(1994,10,17);END=dt.date(1995,7,7)
# 首日是第 1 帧，按公历日期差定位。即使出苗前没有网格，时间轴也不会提前。
def frame(d):return (dt.date.fromisoformat(d)-START).days+1
# 显式创建着色器并连接到材质输出，避免依赖不同语言界面下的默认节点名称。
def material(name,c):
    m=bpy.data.materials.new(name);m.diffuse_color=(*c,1)
    if m.node_tree is None:m.use_nodes=True
    t=m.node_tree;t.nodes.clear();p=t.nodes.new('ShaderNodeBsdfPrincipled');p.inputs['Base Color'].default_value=(*c,1);p.inputs['Roughness'].default_value=.75
    o=t.nodes.new('ShaderNodeOutputMaterial');t.links.new(p.outputs['BSDF'],o.inputs['Surface']);return m
# 在闭区间 [a, b] 显示指定对象。视口和最终渲染分别设置关键帧，避免多个日期的植株重叠。
def show(obj,a,b):
    for f,h in [(1,True),(a,False),(b+1,True)]:
        obj.hide_viewport=h;obj.hide_render=h;obj.keyframe_insert('hide_viewport',frame=f);obj.keyframe_insert('hide_render',frame=f)
# 重置当前场景，建议通过 run_all.ps1 在独立后台进程中运行。
bpy.ops.wm.read_factory_settings(use_empty=True)
# 每帧对应一天，12 fps 代表播放一秒经过 12 天。帧率不参与作物生长计算。
s=bpy.context.scene;s.frame_start=1;s.frame_end=(END-START).days+1;s.render.fps=12
s.render.engine='CYCLES';s.cycles.samples=24;s.cycles.use_denoising=True;s.render.resolution_x=1600;s.render.resolution_y=1200
s.world=bpy.data.worlds.new('World')
if s.world.node_tree is None:s.world.use_nodes=True
s.world.node_tree.nodes.get('Background').inputs[0].default_value=(.8,.8,.8,1);s.world.node_tree.nodes.get('Background').inputs[1].default_value=.65
s.view_settings.view_transform='AgX'
# 材质顺序对应导出文件中的编号 0、1、2。颜色仅用于区分器官，不能当作实测反射率。
mats=[material('Green leaf',(.055,.22,.02)),material('Stem',(.08,.20,.025)),material('Senescent leaf',(.45,.27,.065))]
ink=material('Ink',(.02,.03,.04));floor=material('Floor',(.72,.74,.7))
# 固定正交相机和灯光，便于对照不同日期的外观。这里不按每日株高重新缩放植株。
bpy.ops.object.camera_add(location=(0,-4.5,1.2));cam=bpy.context.object;s.camera=cam
cam.rotation_euler=(Vector((0,0,.43))-cam.location).to_track_quat('-Z','Y').to_euler();cam.data.type='ORTHO';cam.data.ortho_scale=1.55
bpy.ops.object.light_add(type='AREA',location=(-1,-2,3));bpy.context.object.data.energy=350;bpy.context.object.data.size=3
bpy.ops.mesh.primitive_plane_add(size=100);bpy.context.object.location.z=-.004;bpy.context.object.data.materials.append(floor)
def text(body,x,z,size=.022,y=-.10):
    c=bpy.data.curves.new('Label','FONT');c.body=body;c.align_x='CENTER';c.size=size
    o=bpy.data.objects.new(body,c);s.collection.objects.link(o);o.location=(x,y,z);o.rotation_euler=cam.rotation_euler;c.materials.append(ink);return o
date_label=text('1995-05-14',0,.96,.027)
text('DSSAT / NEWTON proxy | fixed wheat architecture',0,.91,.024)
name="DSSAT_matched"
# 读取 constraints.csv 中的逐日指标以及 daily_meshes 下的模型文件，日期是两者的关联键。
def import_meshes():
    x=0
    folder=B/name
    with (folder/"constraints.csv").open() as f:
        metrics={r["Date"]:r for r in csv.DictReader(f)}
    # 文件名采用 YYYY-MM-DD 格式，按名称排序即为日期顺序。
    files=sorted((folder/'daily_meshes').glob('*.npz'))
    for n,file in enumerate(files):
        # 顶点已在导出时换算为米。三角形和材质号逐面对应，此处不再调整单位或叶面积。
        d=np.load(file);me=bpy.data.meshes.new(name+'_'+file.stem);me.from_pydata(d['vertices'].tolist(),[],d['triangles'].tolist());me.update()
        for m in mats:me.materials.append(m)
        me.polygons.foreach_set('material_index',d['materials'].astype(np.int32))
        ob=bpy.data.objects.new(me.name,me);s.collection.objects.link(ob);ob.location.x=x
        # 每天使用一份独立网格，靠可见性切换实现动画。最后一天的网格保留到场景结束。
        show(ob,frame(file.stem),s.frame_end if n==len(files)-1 else frame(file.stem))
    for z in [.2,.4,.6,.8]:text(f'{int(z*100)} cm',x-.27,z,.016)
    return metrics
metrics=import_meshes()
# 时间轴每七天标记一次日期。frame_dates 是完整日期列表，第 f 帧对应列表下标 f-1。
for i in range(0,s.frame_end,7):s.timeline_markers.new(str(START+dt.timedelta(days=i)),frame=i+1)
s["README"]="DSSAT / NEWTON proxy. One frame per day from 1994-10-17. See timeline markers. No measured field validation."
s['frame_dates']=json.dumps([str(START+dt.timedelta(days=i)) for i in range(s.frame_end)])
date_label.data.body='Dates on timeline | 1 frame = 1 day'
s.frame_set(frame('1995-05-14'))
# 先保存可以拖动时间轴的 .blend，再给三个指定日期临时加上标签并分别渲染。
bpy.ops.wm.save_as_mainfile(filepath=str(OUT/'DSSAT_wheat_daily.blend'))
for day in ['1995-04-01','1995-05-14','1995-06-15']:
    date_label.data.body=day;s.frame_set(frame(day));labels=[]
    r=metrics[day]
    # 标签同时给出模型目标和三维网格的绿色 LAI，便于检查实际生成的叶面积。
    labels.append(text(f"LAI target {float(r['target_LAI']):.2f} | mesh {float(r['mesh_LAI']):.2f}",0,.84,.022))
    s.render.filepath=str(OUT/f'DSSAT_{day}.png');bpy.ops.render.render(write_still=True)
    for o in labels:bpy.data.objects.remove(o,do_unlink=True)
print('DSSAT ANIMATION AND RENDERS COMPLETE',flush=True)
