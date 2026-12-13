"""Daily Blender animation of the DSSAT-driven wheat meshes."""
from pathlib import Path
import bpy,datetime as dt,json,csv
import numpy as np
from mathutils import Vector
import os
B=Path(os.environ["DSSAT_RUN_DIR"]).resolve();OUT=B/'renders';OUT.mkdir(exist_ok=True)
START=dt.date(1994,10,17);END=dt.date(1995,7,7)
# 一天一帧，从模拟第一天开始计数。出苗前没有植株的日期也保留。
def frame(d):return (dt.date.fromisoformat(d)-START).days+1
def material(name,c):
    m=bpy.data.materials.new(name);m.diffuse_color=(*c,1)
    if m.node_tree is None:m.use_nodes=True
    t=m.node_tree;t.nodes.clear();p=t.nodes.new('ShaderNodeBsdfPrincipled');p.inputs['Base Color'].default_value=(*c,1);p.inputs['Roughness'].default_value=.75
    o=t.nodes.new('ShaderNodeOutputMaterial');t.links.new(p.outputs['BSDF'],o.inputs['Surface']);return m
# 每一天都有独立的三维模型。播放时只显示当天那一株。
def show(obj,a,b):
    for f,h in [(1,True),(a,False),(b+1,True)]:
        obj.hide_viewport=h;obj.hide_render=h;obj.keyframe_insert('hide_viewport',frame=f);obj.keyframe_insert('hide_render',frame=f)
bpy.ops.wm.read_factory_settings(use_empty=True)
s=bpy.context.scene;s.frame_start=1;s.frame_end=(END-START).days+1;s.render.fps=12
s.render.engine='CYCLES';s.cycles.samples=24;s.cycles.use_denoising=True;s.render.resolution_x=1600;s.render.resolution_y=1200
s.world=bpy.data.worlds.new('World')
if s.world.node_tree is None:s.world.use_nodes=True
s.world.node_tree.nodes.get('Background').inputs[0].default_value=(.8,.8,.8,1);s.world.node_tree.nodes.get('Background').inputs[1].default_value=.65
s.view_settings.view_transform='AgX'
# 三种颜色依次代表绿叶、茎和衰老叶，仅用于显示。
mats=[material('Green leaf',(.055,.22,.02)),material('Stem',(.08,.20,.025)),material('Senescent leaf',(.45,.27,.065))]
ink=material('Ink',(.02,.03,.04));floor=material('Floor',(.72,.74,.7))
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
def import_meshes():
    x=0
    folder=B/name
    with (folder/"constraints.csv").open() as f:
        metrics={r["Date"]:r for r in csv.DictReader(f)}
    files=sorted((folder/'daily_meshes').glob('*.npz'))
    for n,file in enumerate(files):
        # 按日期读取 ArchiCrop 已经生成的网格，Blender 不再计算株高或叶面积。
        d=np.load(file);me=bpy.data.meshes.new(name+'_'+file.stem);me.from_pydata(d['vertices'].tolist(),[],d['triangles'].tolist());me.update()
        for m in mats:me.materials.append(m)
        me.polygons.foreach_set('material_index',d['materials'].astype(np.int32))
        ob=bpy.data.objects.new(me.name,me);s.collection.objects.link(ob);ob.location.x=x
        show(ob,frame(file.stem),s.frame_end if n==len(files)-1 else frame(file.stem))
    for z in [.2,.4,.6,.8]:text(f'{int(z*100)} cm',x-.27,z,.016)
    return metrics
metrics=import_meshes()
for i in range(0,s.frame_end,7):s.timeline_markers.new(str(START+dt.timedelta(days=i)),frame=i+1)
s["README"]="DSSAT / NEWTON proxy. One frame per day from 1994-10-17. See timeline markers. No measured field validation."
s['frame_dates']=json.dumps([str(START+dt.timedelta(days=i)) for i in range(s.frame_end)])
date_label.data.body='Dates on timeline | 1 frame = 1 day'
s.frame_set(frame('1995-05-14'))
# 先保存可播放的动画，再选三天渲染图片，标出目标 LAI 和网格 LAI。
bpy.ops.wm.save_as_mainfile(filepath=str(OUT/'DSSAT_wheat_daily.blend'))
for day in ['1995-04-01','1995-05-14','1995-06-15']:
    date_label.data.body=day;s.frame_set(frame(day));labels=[]
    r=metrics[day]
    labels.append(text(f"LAI target {float(r['target_LAI']):.2f} | mesh {float(r['mesh_LAI']):.2f}",0,.84,.022))
    s.render.filepath=str(OUT/f'DSSAT_{day}.png');bpy.ops.render.render(write_still=True)
    for o in labels:bpy.data.objects.remove(o,do_unlink=True)
print('DSSAT ANIMATION AND RENDERS COMPLETE',flush=True)
